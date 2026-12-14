//! Annotation feature indexing and alignment classification.

use crate::sam::SamAlignment;
use alignmark::ReferenceTranscriptome;
use annotate_lib::types::Strand;
use std::collections::{BTreeSet, HashMap};

#[derive(Debug, Clone)]
pub(super) struct Feature {
    chrom: String,
    strand: Strand,
    start1: u64,
    end1: u64,
    tid: String,
    ftype: FeatureType,
    fid: String,
}

#[derive(Debug)]
pub(super) struct FeatureIndex {
    features: Vec<Feature>,
    by_tid: HashMap<String, Vec<usize>>,
    by_chrom_bin: HashMap<String, HashMap<u64, Vec<usize>>>,
    introns_by_chrom_endpoint_bin: HashMap<String, HashMap<u64, Vec<usize>>>,
    bin_size: u64,
}

impl FeatureIndex {
    pub(super) fn build(features: Vec<Feature>) -> Self {
        let bin_size = 1_000_000_u64;
        let mut by_tid: HashMap<String, Vec<usize>> = HashMap::new();
        let mut by_chrom_bin: HashMap<String, HashMap<u64, Vec<usize>>> = HashMap::new();
        let mut introns_by_chrom_endpoint_bin: HashMap<String, HashMap<u64, Vec<usize>>> =
            HashMap::new();
        for (idx, feature) in features.iter().enumerate() {
            by_tid.entry(feature.tid.clone()).or_default().push(idx);
            let start_bin = feature.start1 / bin_size;
            let end_bin = feature.end1 / bin_size;
            let chrom_bins = by_chrom_bin.entry(feature.chrom.clone()).or_default();
            for bin in start_bin..=end_bin {
                chrom_bins.entry(bin).or_default().push(idx);
            }
            if matches!(feature.ftype, FeatureType::Intron) {
                for endpoint in [feature.start1, feature.end1] {
                    introns_by_chrom_endpoint_bin
                        .entry(feature.chrom.clone())
                        .or_default()
                        .entry(endpoint / bin_size)
                        .or_default()
                        .push(idx);
                }
            }
        }
        Self {
            features,
            by_tid,
            by_chrom_bin,
            introns_by_chrom_endpoint_bin,
            bin_size,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FeatureType {
    Exon,
    Intron,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct FeatureClass {
    pub(super) tx: BTreeSet<String>,
    fx: BTreeSet<String>,
    don: BTreeSet<String>,
    acc: BTreeSet<String>,
    spl: BTreeSet<String>,
}

impl FeatureClass {
    pub(super) fn get(&self, class_type: &str) -> &BTreeSet<String> {
        match class_type {
            "tx" => &self.tx,
            "fx" => &self.fx,
            "don" => &self.don,
            "acc" => &self.acc,
            "spl" => &self.spl,
            _ => unreachable!("unknown class_type"),
        }
    }

    pub(super) fn extend_from(&mut self, other: FeatureClass) {
        self.tx.extend(other.tx);
        self.fx.extend(other.fx);
        self.don.extend(other.don);
        self.acc.extend(other.acc);
        self.spl.extend(other.spl);
    }
}

pub(super) fn build_features(transcriptome: &ReferenceTranscriptome) -> Vec<Feature> {
    let mut out = Vec::new();
    for tx in &transcriptome.transcripts {
        for exon in &tx.exons {
            out.push(Feature {
                chrom: exon.chrom.clone(),
                strand: exon.strand,
                start1: exon.genome_start1,
                end1: exon.genome_end1,
                tid: tx.transcript_id.clone(),
                ftype: FeatureType::Exon,
                fid: format!("{}_ex{}", tx.transcript_id, exon.exon_index),
            });
        }
        let mut exons = tx.exons.clone();
        exons.sort_by_key(|e| e.genome_start1);
        for (idx, pair) in exons.windows(2).enumerate() {
            let start1 = pair[0].genome_end1 + 1;
            let end1 = pair[1].genome_start1.saturating_sub(1);
            if start1 <= end1 {
                out.push(Feature {
                    chrom: tx.chrom.clone(),
                    strand: tx.strand,
                    start1,
                    end1,
                    tid: tx.transcript_id.clone(),
                    ftype: FeatureType::Intron,
                    fid: format!("{}_in{}", tx.transcript_id, idx),
                });
            }
        }
    }
    out
}

pub(super) fn feature_indices_for_tid<'a>(index: &'a FeatureIndex, tid: &str) -> &'a [usize] {
    index.by_tid.get(tid).map(Vec::as_slice).unwrap_or(&[])
}

pub(super) fn overlapping_feature_indices(
    index: &FeatureIndex,
    aln: &SamAlignment,
    fuzz: u64,
) -> Vec<usize> {
    if aln.unmapped {
        return Vec::new();
    }
    let mut seen = BTreeSet::new();
    if let Some(chrom_bins) = index.by_chrom_bin.get(&aln.rname) {
        for &(start, end) in &aln.blocks {
            let start_bin = start / index.bin_size;
            let end_bin = end / index.bin_size;
            for bin in start_bin..=end_bin {
                if let Some(indices) = chrom_bins.get(&bin) {
                    for &idx in indices {
                        let feature = &index.features[idx];
                        if start <= feature.end1 && feature.start1 <= end {
                            seen.insert(idx);
                        }
                    }
                }
            }
        }
    }
    if let Some(chrom_bins) = index.introns_by_chrom_endpoint_bin.get(&aln.rname) {
        for &(start, end) in &aln.junctions {
            for endpoint in [start, end] {
                let min_bin = endpoint.saturating_sub(fuzz) / index.bin_size;
                let max_bin = endpoint.saturating_add(fuzz) / index.bin_size;
                for bin in min_bin..=max_bin {
                    if let Some(indices) = chrom_bins.get(&bin) {
                        for &idx in indices {
                            let feature = &index.features[idx];
                            if coord_diff(start, feature.start1) <= fuzz
                                || coord_diff(end, feature.end1) <= fuzz
                            {
                                seen.insert(idx);
                            }
                        }
                    }
                }
            }
        }
    }
    seen.into_iter().collect()
}

pub(super) fn classify_alignment_indices(
    aln: &SamAlignment,
    index: &FeatureIndex,
    feature_indices: &[usize],
    fuzz: u64,
) -> FeatureClass {
    let mut class = FeatureClass::default();
    if aln.unmapped {
        return class;
    }
    for &feature_idx in feature_indices {
        let feature = &index.features[feature_idx];
        if feature.chrom != aln.rname || feature.strand != aln.feature_strand() {
            continue;
        }
        let overlaps_block = aln
            .blocks
            .iter()
            .any(|&(start, end)| start <= feature.end1 && feature.start1 <= end);
        if overlaps_block {
            class.tx.insert(feature.tid.clone());
            class.fx.insert(feature.fid.clone());
        }
        if matches!(feature.ftype, FeatureType::Intron) {
            let start_matches = aln
                .junctions
                .iter()
                .any(|&(start, _)| coord_diff(start, feature.start1) <= fuzz);
            let end_matches = aln
                .junctions
                .iter()
                .any(|&(_, end)| coord_diff(end, feature.end1) <= fuzz);
            if start_matches {
                if matches!(feature.strand, Strand::Plus) {
                    class.don.insert(feature.fid.clone());
                } else {
                    class.acc.insert(feature.fid.clone());
                }
            }
            if end_matches {
                if matches!(feature.strand, Strand::Plus) {
                    class.acc.insert(feature.fid.clone());
                } else {
                    class.don.insert(feature.fid.clone());
                }
            }
            if aln.junctions.iter().any(|&(start, end)| {
                coord_diff(start, feature.start1) + coord_diff(end, feature.end1) <= fuzz
            }) {
                class.spl.insert(feature.fid.clone());
            }
        }
    }
    class
}

fn coord_diff(a: u64, b: u64) -> u64 {
    a.max(b) - a.min(b)
}
