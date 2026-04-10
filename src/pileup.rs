use std::collections::HashMap;
use std::io::{Read, Seek};
use std::path::Path;

use bam::pileup::AlnType;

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
    let mut reader = bam::bam_reader::IndexedReaderBuilder::new()
        .additional_threads(2)
        .from_path(bam_path)?;

    // Build contig name to ref_id map from the BAM header.
    let ref_id_map: HashMap<String, u32> = {
        let header = reader.header().clone();
        (0..header.n_references() as u32)
            .filter_map(|i| {
                header.reference_name(i).map(|name: &str| (name.to_string(), i))
            })
            .collect()
    };

    let mut results = Vec::with_capacity(positions.len());

    let mut positions_to_query: HashMap<u64, Alleles> = HashMap::new();
    let mut prev_contig = "";

    for pos in positions {
        let pos1 = pos.subject_pos;
        if !positions_to_query.is_empty() && pos.subject_contig != prev_contig {
            let mut contig_results = pileup_some_positions(&mut reader, prev_contig, &ref_id_map, &positions_to_query, filter)?;
            results.append(&mut contig_results);
            positions_to_query.clear()
        }
        positions_to_query.insert(pos1-1, pos.alleles.clone());
        prev_contig = &pos.subject_contig;
    }

    // Leftovers
    if !positions_to_query.is_empty() {
        let mut contig_results = pileup_some_positions(&mut reader, prev_contig, &ref_id_map, &positions_to_query, filter)?;
        results.append(&mut contig_results);
    }

    Ok(results)
}


fn pileup_some_positions<R: Read + Seek>(
    reader: &mut bam::IndexedReader<R>,
    contig: &str,
    ref_id_map: &HashMap<String, u32>,
    positions_to_query: &HashMap<u64, Alleles>,
    filter: &PileupFilter,
) -> Result<Vec<PositionPileup>, Box<dyn std::error::Error>> {

    let ref_id = *ref_id_map.get(contig)
        .ok_or_else(|| format!("Contig '{}' not found in BAM header", contig))?;

    let first_pos = *positions_to_query.keys().min().unwrap() as u32;
    let last_pos  = *positions_to_query.keys().max().unwrap() as u32;

    let region = bam::Region::new(ref_id, first_pos, last_pos + 1);

    let skip_secondary     = filter.skip_secondary;
    let skip_supplementary = filter.skip_supplementary;
    let skip_duplicates    = filter.skip_duplicates;
    let skip_qcfail        = filter.skip_qcfail;
    let min_mapq           = filter.min_mapq;

    let mut viewer = reader.fetch_by(&region, move |rec| {
        let flag = rec.flag();
        if skip_secondary     && flag.is_secondary()           { return false; }
        if skip_supplementary && flag.is_supplementary()       { return false; }
        if skip_duplicates    && flag.is_duplicate()           { return false; }
        if skip_qcfail        && flag.fails_quality_controls() { return false; }
        if rec.mapq() < min_mapq                               { return false; }
        true
    })?;

    let pileup = bam::pileup::Pileup::new(&mut viewer);

    let mut results: Vec<PositionPileup> = Vec::new();

    for column in pileup {
        let column = column?;
        let ref_pos = column.ref_pos() as u64;

        let Some(alleles) = positions_to_query.get(&ref_pos) else {
            continue;
        };

        let mut result = PositionPileup {
            contig: contig.to_string(),
            pos: ref_pos + 1,
            depth: column.entries().len() as u32,
            pass_depth: 0,
            reads: Vec::new(),
        };

        for entry in column.entries().iter().take(filter.max_depth as usize) {
            // Skip deletions (no base present in the read at this position)
            if entry.aln_type() == AlnType::Deletion {
                continue;
            }

            let Some(mut seq_iter) = entry.sequence() else { continue };
            let Some(quals) = entry.qualities() else { continue };

            let base = match seq_iter.next() {
                Some(b) => b,
                None => continue,
            };
            let base_qual = quals[0];

            if base != alleles.0 as u8 && base != alleles.1 as u8 {
                continue;
            }
            if base_qual < filter.min_baseq {
                continue;
            }

            result.pass_depth += 1;
            result.reads.push(ReadPileup { base, base_qual });
        }
        results.push(result);
    }

    Ok(results)
}
