//! Read explicit RNA-state mixtures and splice masks.

use super::SpliceStateDefinition;
use anyhow::{bail, Context, Result};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

pub fn load_splice_state_table(path: &Path) -> Result<HashMap<String, Vec<SpliceStateDefinition>>> {
    let reader = BufReader::new(
        File::open(path)
            .with_context(|| format!("failed to open splice-state table {}", path.display()))?,
    );
    let mut states_by_transcript: HashMap<String, Vec<SpliceStateDefinition>> = HashMap::new();
    let mut seen = HashSet::new();
    let mut first_data_line = true;
    for (line_idx, line) in reader.lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if first_data_line
            && fields
                == [
                    "transcript_id",
                    "isoform_id",
                    "fraction",
                    "intron_spliced_bits",
                    "transcribed_end1",
                ]
        {
            first_data_line = false;
            continue;
        }
        first_data_line = false;
        if fields.len() != 5 {
            bail!(
                "{}:{} expected transcript_id, isoform_id, fraction, intron_spliced_bits, transcribed_end1",
                path.display(),
                line_idx + 1
            );
        }
        let transcript_id = fields[0].trim();
        let isoform_id = fields[1].trim();
        if transcript_id.is_empty() || isoform_id.is_empty() {
            bail!(
                "{}:{} transcript_id and isoform_id must be non-empty",
                path.display(),
                line_idx + 1
            );
        }
        if !seen.insert((transcript_id.to_string(), isoform_id.to_string())) {
            bail!(
                "{}:{} duplicates splice state '{}:{}'",
                path.display(),
                line_idx + 1,
                transcript_id,
                isoform_id
            );
        }
        let fraction: f64 = fields[2].parse().with_context(|| {
            format!(
                "{}:{} has invalid fraction '{}'",
                path.display(),
                line_idx + 1,
                fields[2]
            )
        })?;
        if !fraction.is_finite() || !(0.0..=1.0).contains(&fraction) {
            bail!(
                "{}:{} fraction for '{}:{}' must be in [0,1]",
                path.display(),
                line_idx + 1,
                transcript_id,
                isoform_id
            );
        }
        let intron_spliced = parse_splice_bits(fields[3], path, line_idx + 1)?;
        let transcribed_end1 = match fields[4].trim() {
            "." => None,
            value => Some(value.parse().with_context(|| {
                format!(
                    "{}:{} has invalid transcribed_end1 '{}'",
                    path.display(),
                    line_idx + 1,
                    value
                )
            })?),
        };
        states_by_transcript
            .entry(transcript_id.to_string())
            .or_default()
            .push(SpliceStateDefinition {
                transcript_id: transcript_id.to_string(),
                isoform_id: isoform_id.to_string(),
                fraction,
                intron_spliced,
                transcribed_end1,
            });
    }
    if states_by_transcript.is_empty() {
        bail!(
            "splice-state table {} contains no data rows",
            path.display()
        );
    }
    Ok(states_by_transcript)
}

fn parse_splice_bits(value: &str, path: &Path, line_no: usize) -> Result<Vec<bool>> {
    let value = value.trim();
    if value == "." || value == "-" {
        return Ok(Vec::new());
    }
    value
        .split(',')
        .map(|bit| match bit.trim() {
            "0" => Ok(false),
            "1" => Ok(true),
            other => bail!(
                "{}:{} intron_spliced_bits accepts only comma-separated 0/1 values, got '{}'",
                path.display(),
                line_no,
                other
            ),
        })
        .collect()
}
