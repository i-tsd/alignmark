use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    pub fn as_char(self) -> char {
        match self {
            Strand::Plus => '+',
            Strand::Minus => '-',
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Alphabet {
    Dna,
    Rna,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryMode {
    Strict,
    PadN,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum TranscriptMode {
    All,
    LongestSpliced,
    LongestSplicedNonPredicted,
    LongestSpan,
    Representative,
    CanonicalOrRepresentative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum AnnotationSeqMode {
    None,
    GenomeWindow,
    TranscriptWindow,
    Both,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RegionKind {
    Utr5,
    Cds,
    Utr3,
    ExonOther,
    Intron,
    Intergenic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RegionSource {
    Annotated,
    InferredFromCds,
    InferredFromTranscriptSpan,
    Fallback,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Locus {
    pub chrom: String,
    pub pos1: u64,
    pub strand: Strand,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct WindowSpec {
    pub upstream: usize,
    pub downstream: usize,
}

impl WindowSpec {
    pub fn symmetric(n: usize) -> Self {
        Self {
            upstream: n,
            downstream: n,
        }
    }

    pub fn seq_len(self) -> usize {
        self.upstream + 1 + self.downstream
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MotifSpec {
    pub pattern: String,
    pub center: usize,
    #[serde(skip_serializing)]
    pub classes: Vec<BaseClass>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BaseClass(pub u8);

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct AnnotationHit {
    pub gene_id: Option<String>,
    pub gene_name: Option<String>,
    pub transcript_id: Option<String>,
    #[serde(skip_serializing)]
    pub transcript_index: Option<usize>,
    pub region: RegionKind,
    pub region_source: RegionSource,
    pub tx_pos: Option<u64>,
    pub distance_to_start: Option<i64>,
    pub distance_to_stop: Option<i64>,
    pub transcript_window: Option<SequenceResult>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub selection_reason: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MotifMatchResult {
    pub pattern: String,
    pub kmer: String,
    pub is_full_match: bool,
    pub match_count: usize,
    pub total_count: usize,
    pub match_fraction: f64,
    pub mismatch_positions: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SequenceResult {
    pub seq: String,
    pub center_offset: usize,
    pub ref_base: char,
    pub oriented_ref_base: char,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SiteQueryResult {
    pub locus: Locus,
    pub genome_window: Option<SequenceResult>,
    pub motif: Option<MotifMatchResult>,
    pub annotation_hits: Vec<AnnotationHit>,
}

#[derive(Debug, Clone)]
pub struct QueryOptions {
    pub window: WindowSpec,
    pub motif: Option<MotifSpec>,
    pub alphabet: Alphabet,
    pub boundary_mode: BoundaryMode,
    pub transcript_mode: TranscriptMode,
    pub annotation_seq_mode: AnnotationSeqMode,
}

impl Default for QueryOptions {
    fn default() -> Self {
        Self {
            window: WindowSpec {
                upstream: 0,
                downstream: 0,
            },
            motif: None,
            alphabet: Alphabet::Dna,
            boundary_mode: BoundaryMode::Strict,
            transcript_mode: TranscriptMode::LongestSpliced,
            annotation_seq_mode: AnnotationSeqMode::GenomeWindow,
        }
    }
}

#[derive(Debug, Clone)]
pub struct BatchRecord {
    pub fields: Vec<String>,
    pub locus: Locus,
}
