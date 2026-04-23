mod blast;
mod snps;
mod pileup;
mod plot;

use std::fs::File;
use std::io::Write;
use std::error::Error;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnpHit {
    pub gene_id: String,
    pub subject_contig: String,
    pub query_pos: u64,
    pub subject_pos: u64,
    pub alleles: snps::Alleles,
}

fn base_complement(base: char) -> char {
    match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        _ => unreachable!(),
    }
}

pub fn find_snps_in_alignment(hit: &blast::BlastHit, snp_map: &snps::SnpMap) -> Vec<SnpHit> {

    // Return early if the queried gene has no SNPs
    let gene_snps = match snp_map.get(&hit.qseqid) {
        Some(m) => m,
        None => return Vec::new(),
    };
    if gene_snps.is_empty() {
        return Vec::new();
    }

    let qbases: Vec<char> = hit.qseq.chars().collect();
    let sbases: Vec<char> = hit.sseq.chars().collect();
    assert_eq!(qbases.len(), sbases.len(), "qseq and sseq have different lengths, probably invalid BLAST output");

    let forward = hit.sstart <= hit.send;

    let mut q_pos: u64 = hit.qstart.saturating_sub(1);
    let mut s_pos: u64 = if forward {
        hit.sstart.saturating_sub(1)
    } else {
        hit.sstart.saturating_add(1)
    };

    let mut results = Vec::new();

    for (qc, sc) in qbases.iter().zip(sbases.iter()) {

        if *qc != '-' { q_pos += 1 }

        if *sc != '-' {
            if forward { s_pos += 1 } else { s_pos -= 1 }
        }

        if *qc == '-' { continue }

        // Check whether this query position is a known SNP.
        if let Some(alleles) = gene_snps.get(&q_pos) {
            if *sc == '-' { continue }

            let mut alleles_copy = alleles.clone();

            if hit.is_reverse() {
                alleles_copy.0 = base_complement(alleles_copy.0);
                alleles_copy.1 = base_complement(alleles_copy.1);
            }

            results.push(SnpHit {
                gene_id: hit.qseqid.clone(),
                query_pos: q_pos,
                subject_contig: hit.sseqid.clone(),
                subject_pos: s_pos,
                alleles: alleles_copy,
            });
        }
    }

    results
}

fn main() -> Result<(), Box<dyn Error>> {

    let args: Vec<String> = std::env::args().collect();

    // Parse arguments
    let (bam_path, assembly_path, snp_db_prefix, out_prefix) = match args.as_slice() {
        [_, bam, asm, db, out] => (bam.clone(), asm.clone(), db.clone(), out.clone()),
        _ => panic!()
    };

    // Read SNPs
    let snps = match snps::parse_snp_file(snp_db_prefix.clone() + ".snps") {
        Ok(snps) => snps,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    };

    eprint!("Finding SNP positions in assembly: ");

    let mut positions: Vec<SnpHit> = Vec::new();
    let query_path = snp_db_prefix + ".fna";
    let config = blast::BlastConfig::new(&query_path, &assembly_path).arg("-evalue").arg("1e-10");
    match blast::run_blastn(&config) {
        Ok(hits) => {

            let good: Vec<&blast::BlastHit> = hits.iter()
                .filter(|h| h.pident >= 95.0 && h.query_coverage() >= 90.0).collect();
            let mut prev_qseqid = "";
            eprint!("found {} usable genes", good.len());
            for hit in good {
                if hit.qseqid == prev_qseqid { continue }
                let snp_hits = find_snps_in_alignment(hit, &snps);
                for snp_hit in snp_hits {
                    positions.push(snp_hit);
                }
                prev_qseqid = &hit.qseqid
            }
            eprintln!(", with {} putative SNPs", positions.len());
        }
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    }

    // Debug printing
    // for p in &positions {
    //      println!("POS\t{}\t{}\t{}\t{}\t{}/{}", p.gene_id, p.subject_contig, p.query_pos, p.subject_pos, p.alleles.0, p.alleles.1)
    // }


    let filter = pileup::PileupFilter {
        min_mapq: 30,
        min_baseq: 30,
        ..Default::default()
    };

    eprint!("Calling single SNPs: ");

    let pileups = match pileup::pileup_positions(&bam_path, &positions, &filter) {
        Ok(pu) => pu,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    };

    // Phase 1: collect SNPs that pass quality filters.
    struct PassingSNP {
        contig: String,
        pos: u64,
        minority_base: u8,
        majority_base: u8,
        minority_count: usize,
        majority_count: usize,
        depth: u32,
        pass_depth: u32,
        minority_mean_qual: f64,
        majority_mean_qual: f64,
        qual_ratio: f64,
        raw_af: f64,
    }

    let mut passing: Vec<PassingSNP> = Vec::new();
    for pu in &pileups {
        let counts = pu.base_counts();
        let mut minority_base: u8 = 0;
        let mut majority_base: u8 = 0;
        let mut minority_count = 0;
        let mut majority_count = 0;
        for base in b"ACGTN" {
            let n = counts.get(base).copied().unwrap_or(0);
            if n < 1 { continue }
            if (n as f64) / (pu.pass_depth as f64) > 0.5 {
                majority_base = *base;
                majority_count = n;
            } else if n > minority_count {
                minority_base = *base;
                minority_count = n;
            }
        }
        if minority_base == 0 || majority_base == 0 { continue; }
        let minority_mean_qual = pu.qual_sum_for_base(minority_base) as f64 / minority_count as f64;
        let majority_mean_qual = pu.qual_sum_for_base(majority_base) as f64 / majority_count as f64;
        let qual_ratio = minority_mean_qual / majority_mean_qual;
        if qual_ratio >= 0.85 {
            passing.push(PassingSNP {
                contig: pu.contig.clone(),
                pos: pu.pos,
                minority_base,
                majority_base,
                minority_count,
                majority_count,
                depth: pu.depth,
                pass_depth: pu.pass_depth,
                minority_mean_qual,
                majority_mean_qual,
                qual_ratio,
                raw_af: pu.allele_frequency(minority_base),
            });
        }
    }

    eprintln!("Found {} single passing SNPs", passing.len());

    // Debug printing
    // for s in &passing {
    //     println!("SNP\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
    //              s.contig, s.pos, s.minority_base, s.majority_base,
    //              s.minority_count, s.majority_count, s.depth, s.pass_depth,
    //              s.minority_mean_qual, s.majority_mean_qual, s.qual_ratio,
    //              s.raw_af);
    // }


    // Phase 2: find adjacent SNP pairs for co-occurrence analysis.
    const MAX_PAIR_DIST: u64 = 50;
    const MIN_PAIR_DEPTH: u32 = 5;

    passing.sort_by(|a, b| a.contig.cmp(&b.contig).then(a.pos.cmp(&b.pos)));

    eprint!("Finding adjacent SNP pairs (max dist={} bp): ", MAX_PAIR_DIST);
    let mut pairs: Vec<pileup::PairQuery> = Vec::new();
    for window in passing.windows(2) {
        let (a, b) = (&window[0], &window[1]);
        if a.contig == b.contig && b.pos.saturating_sub(a.pos) <= MAX_PAIR_DIST {
            pairs.push(pileup::PairQuery {
                contig: a.contig.clone(),
                pos1: a.pos,
                ref1: a.majority_base,
                alt1: a.minority_base,
                pos2: b.pos,
                ref2: b.majority_base,
                alt2: b.minority_base,
            });
        }
    }
    eprintln!("Found {} pairs", pairs.len());

    eprint!("Co-calling SNP pairs:");
    let cooccur_results = match pileup::cooccurrence_for_pairs(&bam_path, &pairs, &filter) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("Warning: co-occurrence analysis failed: {e}");
            Vec::new()
        }
    };
    eprintln!("Done");

    let mut single_afs: Vec<f64> = Vec::new();
    for s in &passing {
        single_afs.push(s.raw_af)
    //     println!("SNP\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
    //         s.contig, s.pos, s.minority_base, s.majority_base,
    //         s.minority_count, s.majority_count, s.depth, s.pass_depth,
    //         s.minority_mean_qual, s.majority_mean_qual, s.qual_ratio,
    //         s.raw_af, corrected_af);
    }

    let mut pair_afs: Vec<f64> = Vec::new();
    for r in &cooccur_results {
        let Some(cooccur_freq) = r.frequency() else { continue };
        if cooccur_freq > 0.0 {
            pair_afs.push(cooccur_freq);
            //println!("PAIR\t{}\t{},{}\t{}/{}", r.contig, r.pos1, r.pos2, r.cooccurrence_count, r.reads_covering_both)
        }
    }
    let mut file = File::create(out_prefix.clone() + ".minrep.tsv")?;
    writeln!(&mut file, "snp_type\tcount\tmean_af")?;
    writeln!(&mut file, "sSNPs\t{}\t{}", single_afs.len(), average(&single_afs))?;
    writeln!(&mut file, "pSNPs\t{}\t{}", pair_afs.len(), average(&pair_afs))?;
    plot::plot(single_afs, out_prefix.clone() + ".sSNP.png");
    plot::plot(pair_afs, out_prefix.clone() + ".pSNP.png");
    Ok(())
}

fn average(numbers: &[f64]) -> f64 {
    let sum: f64 = numbers.iter().sum();
    let count = numbers.len() as f64;
    sum / count
}
