mod blast;
mod snps;
mod pileup;
mod plot;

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

fn main() {
    let args: Vec<String> = std::env::args().collect();

    // Parse arguments
    let (query, subject, snp_file_path, bam_file_path) = match args.as_slice() {
        [_, q, s, snp_file, bam_file] => (q.clone(), s.clone(), snp_file.clone(), bam_file.clone()),
        _ => {
            (
                "cg/snps_ext.dna_seqs.fna".to_string(),
                "subject.fasta".to_string(),
                "snps.tsv".to_string(),
                "subject.bam".to_string()
            )
        }
    };

    // Read SNPs
    let snps = match snps::parse_snp_file(snp_file_path) {
        Ok(snps) => snps,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    };

    eprintln!("Finding SNP positions in reference genome.");

    let mut positions: Vec<SnpHit> = Vec::new();
    let config = blast::BlastConfig::new(&query, &subject).arg("-evalue").arg("1e-10");
    match blast::run_blastn(&config) {
        Ok(hits) => {

            let good: Vec<&blast::BlastHit> = hits.iter()
                .filter(|h| h.pident >= 95.0 && h.query_coverage() >= 90.0).collect();
            eprint!("Found {} usable genes in genome assembly", good.len());
            let mut prev_qseqid = "";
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



    let filter = pileup::PileupFilter {
        min_mapq: 30,
        min_baseq: 10,
        ..Default::default()
    };

    let pileups = match pileup::pileup_positions(bam_file_path, &positions, &filter) {
        Ok(pu) => pu,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    };

    let mut afs: Vec<f64> = Vec::new();
    for pu in &pileups {
        let counts = pu.base_counts();
        let mut minority_base: u8 = 0;
        let mut majority_base: u8 = 0;
        let mut minority_count = 0;
        let mut majority_count = 0;
        for base in b"ACGTN" {
            let n = counts.get(base).copied().unwrap_or(0);
            if n < 1 { continue }
            if (n as f64)/(pu.pass_depth as f64) > 0.5 {
                majority_base = *base;
                majority_count = n;
            }
            else if n > minority_count {
                minority_base = *base;
                minority_count = n;
            }
        }

        if minority_base != 0 {
            let minority_mean_qual = pu.qual_sum_for_base(minority_base) as f64 / minority_count as f64;
            let majority_mean_qual = pu.qual_sum_for_base(majority_base) as f64 / majority_count as f64;
            let qual_ratio = minority_mean_qual / majority_mean_qual;
            if qual_ratio >= 0.85 { // FIXME: magic number..
                afs.push(pu.allele_frequency(minority_base))
            }
        }
    }
    println!("{}", afs.len());
    plot::plot(afs, "out.png");
}
