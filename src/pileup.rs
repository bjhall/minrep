use std::collections::HashMap;
use std::path::Path;

use rust_htslib::bam::{self, Read};

use crate::SnpHit;
use crate::snps::Alleles;

/// A single read's contribution at a pileup position.
#[derive(Debug, Clone)]
pub struct ReadPileup {
    pub base: u8,
    pub base_qual: u8,
}

/// Pileup summary at one genomic position.
#[derive(Debug, Clone)]
#[allow(unused)]
pub struct PositionPileup {
    pub contig: String,
    pub pos: u64,
    pub depth: u32,
    pub pass_depth: u32,
    pub reads: Vec<ReadPileup>,
}

impl PositionPileup {

    /// Count the number of occurrences of each base
    pub fn base_counts(&self) -> HashMap<u8, usize> {
        let mut counts = HashMap::new();
        for r in &self.reads {
            *counts.entry(r.base).or_insert(0) += 1;
        }
        counts
    }

    /// Sum up the quality scores for a given base
    pub fn qual_sum_for_base(&self, base: u8) -> usize {
        let mut sum = 0;
        for r in &self.reads {
            if r.base == base {
                sum += r.base_qual as usize;
            }
        }
        sum
    }

    /// Fraction of reads supporting a given base (0.0–1.0).
    pub fn allele_frequency(&self, base: u8) -> f64 {
        if self.pass_depth == 0 {
            return 0.0;
        }
        let count = self.reads.iter().filter(|r| r.base == base).count();
        count as f64 / self.pass_depth as f64
    }
}




pub struct PileupFilter {
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub skip_secondary: bool,
    pub skip_supplementary: bool,
    pub skip_duplicates: bool,
    pub skip_qcfail: bool,
    pub max_depth: u32,
}

impl Default for PileupFilter {
    fn default() -> Self {
        PileupFilter {
            min_mapq: 0,
            min_baseq: 0,
            skip_secondary: true,
            skip_supplementary: true,
            skip_duplicates: true,
            skip_qcfail: true,
            max_depth: 100_000,
        }
    }
}


pub fn pileup_positions(bam_path: impl AsRef<Path>, positions: &Vec<SnpHit>, filter: &PileupFilter) -> Result<Vec<PositionPileup>, Box<dyn std::error::Error>> {
    let mut bam = bam::IndexedReader::from_path(bam_path)?;
    bam.set_threads(1)?;

    let mut results = Vec::with_capacity(positions.len());

    let mut positions_to_query: HashMap<u64, Alleles> = HashMap::new();
    let mut prev_contig = "";

    for pos in positions {
        let pos1 = pos.subject_pos;
        if !positions_to_query.is_empty() && pos.subject_contig != prev_contig {
            let mut contig_results = pileup_some_positions(&mut bam, prev_contig, &positions_to_query, filter)?;
            results.append(&mut contig_results);
            positions_to_query.clear()
        }
        positions_to_query.insert(pos1-1, pos.alleles.clone());
        prev_contig = &pos.subject_contig;
    }

    // Leftovers
    if !positions_to_query.is_empty() {
        let mut contig_results = pileup_some_positions(&mut bam, prev_contig, &positions_to_query, filter)?;
        results.append(&mut contig_results);
    }

    Ok(results)
}


fn pileup_some_positions(bam: &mut bam::IndexedReader, contig: &str, positions_to_query: &HashMap<u64, Alleles>, filter: &PileupFilter) -> Result<Vec<PositionPileup>, Box<dyn std::error::Error>> {

    let first_pos = *positions_to_query.keys().min().unwrap();
    let last_pos  = *positions_to_query.keys().max().unwrap();

    bam.fetch((contig, first_pos, last_pos + 1))?; // FIXME: Handle errors here

    let mut pileups = bam.pileup();
    pileups.set_max_depth(filter.max_depth);

    let mut results: Vec<PositionPileup> = Vec::new();

    for p in &mut pileups {
        let p = p?;

        let Some(alleles) = positions_to_query.get(&(p.pos() as u64)) else {
            continue;
        };

        let mut result = PositionPileup {
            contig: contig.to_string(),
            pos: p.pos() as u64 + 1,
            depth: 0,
            pass_depth: 0,
            reads: Vec::new(),
        };
        result.depth = p.depth();

        for aln in p.alignments() {
            let rec = aln.record();
            // Read-level filters
            if filter.skip_secondary     && rec.is_secondary()     { continue; }
            if filter.skip_supplementary && rec.is_supplementary() { continue; }
            if filter.skip_duplicates    && rec.is_duplicate()     { continue; }
            if filter.skip_qcfail        && rec.is_quality_check_failed() { continue; }
            if rec.mapq() < filter.min_mapq { continue; }

            if aln.is_del() || aln.is_refskip() {
                continue; // skip insertions and deletions
            }

            // qpos() is Some when the read has a real base here.
            if let Some(qpos) = aln.qpos() {
                let base = rec.seq()[qpos];
                let base_qual = rec.qual()[qpos];

                if base != alleles.0 as u8 && base != alleles.1 as u8 {
                    continue; // only use the pre-defined alleles
                }

                if base_qual < filter.min_baseq {
                    continue; // use only bases with
                }
                result.pass_depth += 1;

                result.reads.push(ReadPileup {base, base_qual});
            }
        }
        results.push(result)
    }

    Ok(results)
}
