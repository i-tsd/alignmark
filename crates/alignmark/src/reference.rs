use std::path::{Path, PathBuf};

use annotate_lib::fasta::GenomeReader;
use annotate_lib::gtf::AnnotationDb;
use anyhow::{Context, Result};
use serde::Serialize;

use crate::transcript::{build_transcript_model, TranscriptBuildStats, TranscriptModel};

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct LoadOptions {
    pub precompute_regions: bool,
    pub min_len: u64,
    pub max_transcripts: Option<usize>,
}

impl Default for LoadOptions {
    fn default() -> Self {
        Self {
            precompute_regions: true,
            min_len: 1,
            max_transcripts: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ReferenceTranscriptomeSummary {
    pub genome_path: String,
    pub annotation_path: String,
    pub transcript_count: usize,
    pub total_transcript_bases: u64,
    pub min_transcript_len: Option<u64>,
    pub max_transcript_len: Option<u64>,
    pub build_stats: TranscriptBuildStats,
}

#[derive(Debug, Clone)]
pub struct ReferenceTranscriptome {
    pub genome_path: PathBuf,
    pub annotation_path: PathBuf,
    pub transcripts: Vec<TranscriptModel>,
    pub build_stats: TranscriptBuildStats,
}

impl ReferenceTranscriptome {
    pub fn load(
        genome_path: impl AsRef<Path>,
        annotation_path: impl AsRef<Path>,
        options: LoadOptions,
    ) -> Result<Self> {
        let genome_path = genome_path.as_ref().to_path_buf();
        let annotation_path = annotation_path.as_ref().to_path_buf();
        let genome = GenomeReader::from_path(&genome_path)
            .with_context(|| format!("failed to open genome FASTA: {}", genome_path.display()))?;
        let db = AnnotationDb::from_annotation_path(&annotation_path, options.precompute_regions)
            .with_context(|| {
            format!(
                "failed to load transcript annotation: {}",
                annotation_path.display()
            )
        })?;

        let mut build_stats = TranscriptBuildStats::default();
        let mut transcripts = Vec::new();
        for (tx_idx, tx) in db.transcripts.iter().enumerate() {
            build_stats.transcripts_seen += 1;
            if tx.exons.is_empty() || tx.spliced_len == 0 {
                build_stats.transcripts_skipped_empty += 1;
                continue;
            }
            if tx.spliced_len < options.min_len {
                build_stats.transcripts_skipped_short += 1;
                continue;
            }
            let model = build_transcript_model(&genome, &db, tx_idx).with_context(|| {
                format!("failed to materialize transcript {}", tx.transcript_id)
            })?;
            build_stats.bases_emitted += model.spliced_len;
            build_stats.transcripts_emitted += 1;
            transcripts.push(model);
            if options
                .max_transcripts
                .is_some_and(|limit| transcripts.len() >= limit)
            {
                break;
            }
        }

        Ok(Self {
            genome_path,
            annotation_path,
            transcripts,
            build_stats,
        })
    }

    pub fn summary(&self) -> ReferenceTranscriptomeSummary {
        let min_transcript_len = self.transcripts.iter().map(|tx| tx.spliced_len).min();
        let max_transcript_len = self.transcripts.iter().map(|tx| tx.spliced_len).max();
        ReferenceTranscriptomeSummary {
            genome_path: self.genome_path.display().to_string(),
            annotation_path: self.annotation_path.display().to_string(),
            transcript_count: self.transcripts.len(),
            total_transcript_bases: self.build_stats.bases_emitted,
            min_transcript_len,
            max_transcript_len,
            build_stats: self.build_stats.clone(),
        }
    }
}
