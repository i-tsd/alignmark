use annotate_lib::types::Strand;
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CoordinateSpace {
    Transcript,
    Genome,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct GenomicBlock {
    pub chrom: String,
    pub start1: u64,
    pub end1: u64,
    pub strand: Strand,
}
