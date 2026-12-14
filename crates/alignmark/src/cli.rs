use crate::splice_audit;
use alignmark::{ArtIlluminaPreset, ConversionDirection, LibraryLayout};
use clap::{Args, Parser, Subcommand, ValueEnum};
use serde::Serialize;
use std::path::PathBuf;

#[derive(Debug, Clone, Copy, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum LabelingChannel {
    Primary,
    Secondary,
}

#[derive(Debug, Parser)]
#[command(author, version, about, propagate_version = true)]
pub(crate) struct Cli {
    #[command(subcommand)]
    pub(crate) command: Command,
}

#[derive(Debug, Subcommand)]
pub(crate) enum Command {
    /// Build genomic site truth for one conversion direction.
    BuildPanel(BuildPanelArgs),
    /// Generate converted reads and coordinate truth.
    Simulate(Box<SimulateArgs>),
    /// Evaluate SAM/BAM from any workflow against known truth.
    Evaluate(Box<EvaluateArgs>),
    /// Compare site calls with an alignmark site-truth catalog.
    EvaluateSite(EvaluateSiteArgs),
    /// Classify observed splice junctions.
    AuditSplice(splice_audit::AuditSpliceArgs),
}

#[derive(Debug, Args)]
pub(crate) struct BuildPanelArgs {
    #[arg(long)]
    pub(crate) genome: PathBuf,
    #[arg(long)]
    pub(crate) annotation: PathBuf,
    #[arg(long)]
    pub(crate) output: PathBuf,
    #[arg(long)]
    pub(crate) conversion: ConversionDirection,
    #[arg(long, default_value_t = 200)]
    pub(crate) num_sites: usize,
    #[arg(long, default_value_t = 1.0)]
    pub(crate) p_modified: f64,
    #[arg(long, default_value_t = 20260711)]
    pub(crate) seed: u64,
    #[arg(long, default_value_t = 100)]
    pub(crate) read_len: usize,
    #[arg(long)]
    pub(crate) target_insert_len: Option<u64>,
    #[arg(long, default_value_t = 100)]
    pub(crate) min_len: u64,
    #[arg(long)]
    pub(crate) max_transcripts: Option<usize>,
}

#[derive(Debug, Args)]
pub(crate) struct EvaluateArgs {
    #[arg(long)]
    pub(crate) genome: PathBuf,
    #[arg(long)]
    pub(crate) annotation: PathBuf,
    #[arg(long)]
    /// Per-read truth TSV defining the reads to score.
    pub(crate) truth_reads: PathBuf,
    #[arg(long)]
    /// Ground-truth SAM/BAM in genomic coordinates.
    pub(crate) truth_alignments: PathBuf,
    #[arg(long)]
    /// SAM/BAM to evaluate. Use - for SAM on standard input.
    pub(crate) alignments: PathBuf,
    #[arg(long, default_value = "alignmark_eval_out")]
    pub(crate) out_dir: PathBuf,
    #[arg(long, default_value = "eval")]
    pub(crate) prefix: String,
    #[arg(long, default_value_t = 1)]
    pub(crate) min_len: u64,
    #[arg(long)]
    pub(crate) max_transcripts: Option<usize>,
    #[arg(long, default_value_t = 20)]
    pub(crate) min_mapq: u8,
    #[arg(long, default_value_t = 5)]
    pub(crate) junction_fuzz: u64,
    #[arg(long)]
    /// Restrict truth to R1 or R2.
    pub(crate) truth_mate: Option<String>,
    #[arg(long)]
    /// Override the mate of every input alignment (R1 or R2).
    pub(crate) alignment_mate: Option<String>,
    #[arg(long)]
    /// Remove this suffix from input reference names before matching.
    pub(crate) strip_rname_suffix: Option<String>,
    #[arg(long, default_value_t = 1)]
    pub(crate) threads: usize,
    #[arg(long, default_value_t = 100_000)]
    pub(crate) alignment_chunk_size: usize,
    #[arg(long, default_value_t = 1_000_000)]
    pub(crate) progress_interval: u64,
    #[arg(long, default_value_t = false)]
    pub(crate) write_counts: bool,
    #[arg(long, default_value_t = false)]
    pub(crate) write_read_diagnostics: bool,
}

#[derive(Debug, Args)]
pub(crate) struct EvaluateSiteArgs {
    #[arg(long)]
    pub(crate) catalog: PathBuf,
    #[arg(long)]
    pub(crate) calls: PathBuf,
    #[arg(long, num_args = 1..)]
    pub(crate) truth_counts: Vec<PathBuf>,
    #[arg(long)]
    pub(crate) negative_sites_total: u64,
    #[arg(long, default_value_t = 0.1)]
    pub(crate) call_min_ratio: f64,
    #[arg(long, default_value = "alignmark_site_eval_out")]
    pub(crate) out_dir: PathBuf,
    #[arg(long, default_value = "site_eval")]
    pub(crate) prefix: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum TruthFormat {
    Sam,
    Bam,
}

#[derive(Debug, Args)]
pub(crate) struct SimulateArgs {
    #[arg(long)]
    pub(crate) genome: PathBuf,
    #[arg(long)]
    pub(crate) annotation: PathBuf,
    #[arg(long, default_value = "alignmark_out")]
    pub(crate) out_dir: PathBuf,
    #[arg(long, default_value = "sim")]
    pub(crate) prefix: String,
    #[arg(long, default_value_t = 1000)]
    pub(crate) num_molecules: u64,
    #[arg(
        long,
        value_parser = clap::value_parser!(u64).range(1..),
        help = "Write independent consecutive blocks of this many molecules"
    )]
    pub(crate) block_molecules: Option<u64>,
    #[arg(long, default_value_t = 1)]
    pub(crate) seed: u64,
    #[arg(long, default_value_t = 1)]
    pub(crate) min_len: u64,
    #[arg(long)]
    pub(crate) max_transcripts: Option<usize>,
    #[arg(long)]
    pub(crate) splice_state_table: Option<PathBuf>,
    #[arg(
        long,
        conflicts_with = "splice_state_table",
        help = "Independent probability that each intron is retained in a sampled RNA molecule"
    )]
    pub(crate) intron_retention_rate: Option<f64>,
    #[arg(long, value_enum, default_value_t = LayoutArg::R2Only)]
    pub(crate) layout: LayoutArg,
    #[arg(long, default_value_t = 150)]
    pub(crate) read_len: usize,

    #[arg(
        long,
        help = "Primary direction: A2G, G2A, T2C, C2T, A2C, C2A, T2G, G2T, A2T, T2A, C2G, or G2C"
    )]
    pub(crate) conversion: Option<ConversionDirection>,
    #[arg(long, default_value_t = 0.98, help = "Primary conversion rate")]
    pub(crate) conversion_rate: f64,
    #[arg(long, default_value_t = 0.0)]
    pub(crate) modified_leak_rate: f64,
    #[arg(long, default_value_t = 0.0, requires = "conversion")]
    pub(crate) uniform_modified_fraction: f64,
    #[arg(long, help = "Optional secondary conversion direction")]
    pub(crate) secondary_conversion: Option<ConversionDirection>,
    #[arg(long, default_value_t = 0.0, help = "Secondary conversion rate")]
    pub(crate) secondary_conversion_rate: f64,
    /// TSV: transcript_id, isoform_id, labeled_fraction.
    #[arg(long, requires = "conversion")]
    pub(crate) labeling_table: Option<PathBuf>,
    /// Conversion channel restricted to labeled molecules.
    #[arg(long, value_enum, default_value = "primary")]
    pub(crate) labeling_channel: LabelingChannel,
    #[arg(long)]
    pub(crate) sites: Option<PathBuf>,
    #[arg(long, value_enum, conflicts_with = "sites", requires = "conversion")]
    pub(crate) modification_prior: Option<alignmark::modification_prior::ModificationPrior>,
    #[arg(
        long,
        help = "Generate this many R2 observations per projected truth site"
    )]
    pub(crate) site_coverage: Option<u32>,
    #[arg(long, default_value_t = false)]
    pub(crate) include_unconverted: bool,

    #[arg(long, value_enum, default_value_t = ExpressionArg::Uniform)]
    pub(crate) expression_model: ExpressionArg,
    #[arg(long, default_value_t = 0.0)]
    pub(crate) expression_lognormal_mu: f64,
    #[arg(long, default_value_t = 1.0)]
    pub(crate) expression_lognormal_sigma: f64,
    #[arg(long)]
    pub(crate) expression_table: Option<PathBuf>,

    #[arg(long, value_enum, default_value_t = InsertLengthArg::Fixed)]
    pub(crate) insert_model: InsertLengthArg,
    #[arg(long, default_value_t = 250)]
    pub(crate) insert_len: u64,
    #[arg(long)]
    pub(crate) insert_lognormal_mu: Option<f64>,
    #[arg(long, default_value_t = 0.25)]
    pub(crate) insert_lognormal_sigma: f64,
    #[arg(long, default_value_t = 24.0)]
    pub(crate) insert_gamma_offset: f64,
    #[arg(long, default_value_t = 2.0)]
    pub(crate) insert_gamma_shape: f64,
    #[arg(long, default_value_t = 12.0)]
    pub(crate) insert_gamma_scale: f64,
    #[arg(long, default_value_t = 25)]
    pub(crate) insert_min_len: u64,
    #[arg(long)]
    pub(crate) insert_max_len: Option<u64>,
    #[arg(long)]
    pub(crate) insert_length_table: Option<PathBuf>,

    #[arg(long, value_enum, default_value_t = ArtPresetArg::Pe150Hs25)]
    pub(crate) art_preset: ArtPresetArg,
    #[arg(long)]
    pub(crate) art_profile_dir: Option<PathBuf>,
    #[arg(long)]
    pub(crate) art_r1_profile: Option<PathBuf>,
    #[arg(long)]
    pub(crate) art_r2_profile: Option<PathBuf>,
    #[arg(long, value_delimiter = ',')]
    pub(crate) substitution_rates: Vec<f64>,
    #[arg(long)]
    pub(crate) ins_rate: Option<f64>,
    #[arg(long)]
    pub(crate) del_rate: Option<f64>,
    #[arg(long)]
    pub(crate) ins_rate2: Option<f64>,
    #[arg(long)]
    pub(crate) del_rate2: Option<f64>,
    #[arg(long, default_value_t = false)]
    pub(crate) pretty_summary: bool,
    #[arg(long, default_value_t = false)]
    /// Write the per-read truth table required by evaluate.
    pub(crate) write_read_truth: bool,
    #[arg(long, help = "Write per-read truth through this molecule count")]
    pub(crate) write_read_truth_through: Option<u64>,
    #[arg(long, value_enum, default_value_t = TruthFormat::Bam)]
    pub(crate) truth_format: TruthFormat,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum LayoutArg {
    R2Only,
    Pe,
}

impl LayoutArg {
    pub(crate) fn to_layout(self) -> LibraryLayout {
        match self {
            Self::R2Only => LibraryLayout::R2Only,
            Self::Pe => LibraryLayout::PairedEnd,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum ExpressionArg {
    Uniform,
    Lognormal,
    Table,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum InsertLengthArg {
    Fixed,
    Lognormal,
    ShiftedGamma,
    Table,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum ArtPresetArg {
    Pe100Hs20,
    Pe150Hs25,
    Pe150HsXn,
    Pe150HsXt,
}

impl ArtPresetArg {
    pub(crate) fn to_profile_preset(self) -> ArtIlluminaPreset {
        match self {
            Self::Pe100Hs20 => ArtIlluminaPreset::Pe100Hs20,
            Self::Pe150Hs25 => ArtIlluminaPreset::Pe150Hs25,
            Self::Pe150HsXn => ArtIlluminaPreset::Pe150HsXn,
            Self::Pe150HsXt => ArtIlluminaPreset::Pe150HsXt,
        }
    }
}
