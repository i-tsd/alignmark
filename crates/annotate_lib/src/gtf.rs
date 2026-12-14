//! Annotation records, ingestion, indexes, and derived transcript regions.

mod finalize;
mod gff_load;
mod gff_parse;
mod gtf_input;
mod load;
mod query;
mod regions;
mod selection;

use finalize::*;
use gff_load::*;
use gff_parse::*;
use gtf_input::*;
pub use load::sniff_annotation_format;
use load::*;
use regions::*;
use selection::*;

use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use anyhow::{anyhow, bail, Result};
use coitrees::{BasicCOITree, Interval};
use flate2::read::MultiGzDecoder;
use noodles_gff as gff;
use serde::Serialize;

use crate::chrom_alias::ChromAliasResolver;
use crate::types::{AnnotationHit, Locus, RegionKind, RegionSource, Strand, TranscriptMode};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenomicInterval {
    pub start: u64,
    pub end: u64,
}

impl GenomicInterval {
    pub fn len(self) -> u64 {
        self.end.saturating_sub(self.start) + 1
    }

    pub fn is_empty(self) -> bool {
        self.start > self.end
    }

    pub fn contains(self, pos: u64) -> bool {
        self.start <= pos && pos <= self.end
    }
}

#[derive(Debug, Clone)]
pub struct RegionSegment {
    pub interval: GenomicInterval,
    pub kind: RegionKind,
    pub source: RegionSource,
}

#[derive(Debug, Clone)]
pub struct TranscriptDerived {
    pub region_segments: Vec<RegionSegment>,
}

#[derive(Debug, Clone)]
pub struct GeneRecord {
    pub gene_id: String,
    pub gene_name: Option<String>,
    pub biotype: Option<String>,
    pub chrom: String,
    pub strand: Strand,
    pub start: u64,
    pub end: u64,
    pub transcript_indices: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct TranscriptRecord {
    pub transcript_id: String,
    pub transcript_name: Option<String>,
    pub feature_class: String,
    pub biotype: Option<String>,
    pub source_order: usize,
    pub gene_index: usize,
    pub chrom: String,
    pub strand: Strand,
    pub tx_start: u64,
    pub tx_end: u64,
    pub exons: Vec<GenomicInterval>,
    pub cds_parts: Vec<GenomicInterval>,
    pub utr5_annotated: Vec<GenomicInterval>,
    pub utr3_annotated: Vec<GenomicInterval>,
    pub utr_unspecified: Vec<GenomicInterval>,
    pub spliced_len: u64,
    pub genomic_span: u64,
    pub exon_count: u32,
    pub is_predicted_like: bool,
    pub is_protein_coding_like: bool,
    pub canonical_priority: u8,
    pub canonical_reason: Option<String>,
}

#[derive(Debug, Clone, Copy)]
pub struct ExonHit {
    pub transcript_index: usize,
    pub exon_index: u32,
}

#[derive(Debug, Clone, Copy)]
pub struct TranscriptSpanHit {
    pub transcript_index: usize,
}

type ChromExonIndex = BasicCOITree<ExonHit, u32>;
type ChromSpanIndex = BasicCOITree<TranscriptSpanHit, u32>;

#[derive(Debug, Default)]
pub struct DerivedCache {
    pub transcript_regions: Vec<OnceLock<Arc<TranscriptDerived>>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TranscriptShellReason {
    NoExon,
    UnresolvedTranscriptLike,
}

#[derive(Debug, Clone)]
pub struct TranscriptShellRecord {
    pub transcript_id: String,
    pub transcript_name: Option<String>,
    pub feature_class: String,
    pub biotype: Option<String>,
    pub source_order: usize,
    pub gene_index: usize,
    pub chrom: String,
    pub strand: Strand,
    pub tx_start: u64,
    pub tx_end: u64,
    pub shell_reason: TranscriptShellReason,
}

pub struct AnnotationDb {
    pub genes: Vec<GeneRecord>,
    pub transcripts: Vec<TranscriptRecord>,
    pub transcript_shells: Vec<TranscriptShellRecord>,
    pub gene_id_to_index: HashMap<String, usize>,
    pub transcript_id_to_index: HashMap<String, usize>,
    pub chrom_alias: ChromAliasResolver,
    pub exon_index_by_chrom: HashMap<String, ChromExonIndex>,
    pub transcript_span_index_by_chrom: HashMap<String, ChromSpanIndex>,
    pub derived: DerivedCache,
}

impl std::fmt::Debug for AnnotationDb {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let exon_index_chroms: Vec<&String> = self.exon_index_by_chrom.keys().collect();
        let span_index_chroms: Vec<&String> = self.transcript_span_index_by_chrom.keys().collect();
        f.debug_struct("AnnotationDb")
            .field("genes", &self.genes)
            .field("transcripts", &self.transcripts)
            .field("transcript_shells", &self.transcript_shells)
            .field("gene_id_to_index", &self.gene_id_to_index)
            .field("transcript_id_to_index", &self.transcript_id_to_index)
            .field("chrom_alias", &self.chrom_alias)
            .field("exon_index_by_chrom_keys", &exon_index_chroms)
            .field("transcript_span_index_by_chrom_keys", &span_index_chroms)
            .finish_non_exhaustive()
    }
}

#[derive(Debug, Default)]
struct PartialGene {
    internal_id: String,
    gene_id: String,
    gene_name: Option<String>,
    biotype: Option<String>,
    chrom: Option<String>,
    strand: Option<Strand>,
    start: Option<u64>,
    end: Option<u64>,
    transcript_ids: Vec<String>,
}

#[derive(Debug, Default)]
struct PartialTranscript {
    internal_id: String,
    transcript_id: String,
    transcript_name: Option<String>,
    feature_class: Option<String>,
    biotype: Option<String>,
    source_order: Option<usize>,
    tags: Vec<String>,
    transcript_support_level: Option<String>,
    gene_id: String,
    chrom: Option<String>,
    strand: Option<Strand>,
    tx_start: Option<u64>,
    tx_end: Option<u64>,
    exons: Vec<GenomicInterval>,
    cds_parts: Vec<GenomicInterval>,
    utr5_annotated: Vec<GenomicInterval>,
    utr3_annotated: Vec<GenomicInterval>,
    utr_unspecified: Vec<GenomicInterval>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AnnotationFormat {
    Gtf,
    Gff3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum AnnotationFormatKind {
    Gtf,
    Gff3,
}

#[derive(Debug, Clone, Serialize)]
pub struct AnnotationLoadReport {
    pub format_kind: AnnotationFormatKind,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gff3: Option<Gff3IngestSummary>,
}

#[derive(Debug, Default, Clone, Serialize)]
pub struct Gff3IngestSummary {
    pub gene_like_count: usize,
    pub transcript_like_count: usize,
    pub feature_with_parent_count: usize,
    pub gene_alias_count: usize,
    pub transcript_alias_count: usize,
    pub parent_edge_count: usize,
    pub resolved_direct_transcript_count: usize,
    pub resolved_via_transcript_alias_count: usize,
    pub resolved_direct_gene_count: usize,
    pub resolved_via_gene_alias_count: usize,
    pub inferred_transcript_count: usize,
    pub unresolved_parent_count: usize,
    pub alias_conflict_count: usize,
    pub final_gene_count: usize,
    pub final_transcript_count: usize,
    pub zero_exon_shell_count: usize,
}

impl From<AnnotationFormat> for AnnotationFormatKind {
    fn from(value: AnnotationFormat) -> Self {
        match value {
            AnnotationFormat::Gtf => AnnotationFormatKind::Gtf,
            AnnotationFormat::Gff3 => AnnotationFormatKind::Gff3,
        }
    }
}

#[derive(Debug, Default, Clone)]
struct ParsedGffAttrs {
    id: Option<String>,
    name: Option<String>,
    parent_ids: Vec<String>,
    derives_from: Option<String>,
    gene_id: Option<String>,
    gene: Option<String>,
    gene_name: Option<String>,
    gene_biotype: Option<String>,
    gene_type: Option<String>,
    transcript_id: Option<String>,
    transcript_name: Option<String>,
    transcript_biotype: Option<String>,
    transcript_type: Option<String>,
    biotype: Option<String>,
    locus_type: Option<String>,
    tags: Vec<String>,
    transcript_support_level: Option<String>,
}

#[derive(Debug, Clone)]
struct GffRecord {
    source_order: usize,
    chrom: String,
    ty: String,
    start: u64,
    end: u64,
    strand: Strand,
    attrs: ParsedGffAttrs,
}

#[derive(Debug, Default)]
struct GffAliasRegistry {
    gene_alias_to_internal: HashMap<String, String>,
    transcript_alias_to_internal: HashMap<String, String>,
}

#[derive(Debug, Clone)]
enum ResolvedParent {
    TranscriptDirect(String),
    TranscriptAlias(String),
    GeneDirect(String),
    GeneAlias(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FeatureClass {
    Exon,
    Cds,
    Utr5,
    Utr3,
    UtrUnspecified,
    Other,
}

fn is_gene_like(ty: &str) -> bool {
    matches!(
        ty,
        "gene" | "pseudogene" | "transposable_element_gene" | "transposable_element"
    )
}

fn is_transcript_like(ty: &str) -> bool {
    matches!(
        ty,
        "transcript"
            | "mRNA"
            | "lnc_RNA"
            | "antisense_lncRNA"
            | "antisense_RNA"
            | "pseudogenic_transcript"
            | "miRNA_primary_transcript"
            | "ncRNA"
            | "tRNA"
            | "rRNA"
            | "snRNA"
            | "snoRNA"
            | "transcript_region"
    )
}

fn classify_feature(ty: &str) -> FeatureClass {
    match ty {
        "exon" | "tRNAscan" | "pseudogenic_exon" | "transposon_fragment" => FeatureClass::Exon,
        "CDS" => FeatureClass::Cds,
        "five_prime_utr" | "5UTR" | "five_prime_UTR" => FeatureClass::Utr5,
        "three_prime_utr" | "3UTR" | "three_prime_UTR" => FeatureClass::Utr3,
        "UTR" => FeatureClass::UtrUnspecified,
        _ => FeatureClass::Other,
    }
}

fn is_feature_with_transcript(ty: &str) -> bool {
    !matches!(classify_feature(ty), FeatureClass::Other)
}

fn gene_like_feature_biotype(ty: &str) -> Option<String> {
    match ty {
        "transposable_element" | "transposable_element_gene" | "pseudogene" => Some(ty.to_string()),
        _ => None,
    }
}

fn claim_id_source(
    sources: &mut HashMap<String, String>,
    id: &str,
    source_name: &str,
    id_kind: &str,
) -> Result<()> {
    match sources.get(id) {
        Some(existing) if existing != source_name => bail!(
            "conflicting {} '{}' appears in multiple annotation inputs: '{}' and '{}'",
            id_kind,
            id,
            existing,
            source_name
        ),
        Some(_) => Ok(()),
        None => {
            sources.insert(id.to_string(), source_name.to_string());
            Ok(())
        }
    }
}

fn nonempty(s: String) -> Option<String> {
    if s.is_empty() {
        None
    } else {
        Some(s)
    }
}

fn extend_normalized_tags(dst: &mut Vec<String>, raw: &str) {
    for token in raw.split(',') {
        let token = token.trim();
        if token.is_empty() {
            continue;
        }
        let normalized = token.to_ascii_lowercase();
        if !dst.iter().any(|existing| existing == &normalized) {
            dst.push(normalized);
        }
    }
}

fn extend_tags_from_slice(dst: &mut Vec<String>, src: &[String]) {
    for tag in src {
        if !dst.iter().any(|existing| existing == tag) {
            dst.push(tag.clone());
        }
    }
}
