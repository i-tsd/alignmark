//! Write RNA-state abundance and retention summaries.

use alignmark::SimulationTranscriptome;
use anyhow::Result;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub(super) fn write_state_summary(
    path: &Path,
    transcriptome: &SimulationTranscriptome,
    state_abundance: &[f64],
    counts: &[u64],
    total: u64,
) -> Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    writeln!(output, "transcript_id\tisoform_id\tstate_fraction\trna_fraction\tstate_length\tretained_introns\temitted_molecules\tread_fraction")?;
    for ((transcript, abundance), count) in transcriptome
        .transcripts
        .iter()
        .zip(state_abundance)
        .zip(counts)
    {
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            transcript.source_transcript_id,
            transcript.isoform_id,
            transcript.state_fraction,
            abundance,
            transcript.model.spliced_len,
            transcript.retained_intron_count,
            count,
            *count as f64 / total as f64,
        )?;
    }
    output.flush()?;
    Ok(())
}

pub(super) fn write_retention_summary(
    path: &Path,
    rate: f64,
    counts: &BTreeMap<u32, u64>,
    total: u64,
) -> Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    writeln!(
        output,
        "intron_retention_rate\tretained_introns\temitted_molecules\tread_fraction"
    )?;
    for (retained_introns, count) in counts {
        writeln!(
            output,
            "{rate}\t{retained_introns}\t{count}\t{}",
            *count as f64 / total as f64
        )?;
    }
    output.flush()?;
    Ok(())
}
