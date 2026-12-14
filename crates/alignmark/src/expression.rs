use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, Context, Result};
use serde::Serialize;

use crate::rng::AlignmarkRng;
use crate::transcript::TranscriptModel;

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case", tag = "mode")]
pub enum ExpressionMode {
    Uniform,
    ParametricLogNormal { mu: f64, sigma: f64 },
    Table { source: String },
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ExpressionProfile {
    pub mode: ExpressionMode,
    pub weights: Vec<f64>,
    cdf: Vec<f64>,
}

impl ExpressionProfile {
    pub fn build(
        transcripts: &[TranscriptModel],
        mode: ExpressionMode,
        rng: &mut AlignmarkRng,
    ) -> Result<Self> {
        if transcripts.is_empty() {
            bail!("cannot build expression profile for zero transcripts");
        }
        let raw_weights = match &mode {
            ExpressionMode::Uniform => vec![1.0; transcripts.len()],
            ExpressionMode::ParametricLogNormal { mu, sigma } => {
                if !mu.is_finite() || !sigma.is_finite() || *sigma < 0.0 {
                    bail!("invalid lognormal expression parameters: mu={mu}, sigma={sigma}");
                }
                transcripts
                    .iter()
                    .map(|_| (*mu + *sigma * rng.normal01()).exp())
                    .collect()
            }
            ExpressionMode::Table { source } => {
                let weights = load_expression_weights(Path::new(source))?;
                weights_from_table(transcripts, &weights)?
            }
        };
        Self::from_raw_weights(mode, raw_weights)
    }

    pub fn from_raw_weights(mode: ExpressionMode, raw_weights: Vec<f64>) -> Result<Self> {
        let (weights, cdf) = normalize_weights(raw_weights)?;
        Ok(Self { mode, weights, cdf })
    }

    pub fn sample_transcript_index(&self, rng: &mut AlignmarkRng) -> usize {
        let x = rng.uniform_f64();
        match self
            .cdf
            .binary_search_by(|probe| probe.partial_cmp(&x).unwrap())
        {
            Ok(idx) => idx,
            Err(idx) => idx.min(self.cdf.len().saturating_sub(1)),
        }
    }
}

pub fn load_expression_weights(path: &Path) -> Result<Vec<(String, f64)>> {
    let reader = BufReader::new(
        File::open(path)
            .with_context(|| format!("failed to open expression table {}", path.display()))?,
    );
    let mut weights = Vec::new();
    let mut seen = HashSet::new();
    let mut first_data_line = true;
    for (line_idx, line) in reader.lines().enumerate() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if first_data_line
            && fields.len() >= 2
            && fields[0] == "transcript_id"
            && fields[1] == "weight"
        {
            first_data_line = false;
            continue;
        }
        first_data_line = false;
        if fields.len() != 2 {
            bail!(
                "{}:{} expected transcript_id and weight",
                path.display(),
                line_idx + 1
            );
        }
        let transcript_id = fields[0].trim();
        if transcript_id.is_empty() {
            bail!(
                "{}:{} has an empty transcript_id",
                path.display(),
                line_idx + 1
            );
        }
        if !seen.insert(transcript_id.to_string()) {
            bail!(
                "{}:{} duplicates transcript_id '{}'",
                path.display(),
                line_idx + 1,
                transcript_id
            );
        }
        let weight: f64 = fields[1].parse().with_context(|| {
            format!(
                "{}:{} has invalid weight '{}'",
                path.display(),
                line_idx + 1,
                fields[1]
            )
        })?;
        if !weight.is_finite() || weight < 0.0 {
            bail!(
                "{}:{} weight for '{}' must be finite and non-negative",
                path.display(),
                line_idx + 1,
                transcript_id
            );
        }
        weights.push((transcript_id.to_string(), weight));
    }
    if weights.is_empty() {
        bail!("expression table {} contains no data rows", path.display());
    }
    Ok(weights)
}

fn weights_from_table(
    transcripts: &[TranscriptModel],
    weights: &[(String, f64)],
) -> Result<Vec<f64>> {
    let by_id: HashMap<&str, f64> = weights
        .iter()
        .map(|(id, weight)| (id.as_str(), *weight))
        .collect();
    let mut out = Vec::with_capacity(transcripts.len());
    for tx in transcripts {
        out.push(*by_id.get(tx.transcript_id.as_str()).unwrap_or(&0.0));
    }
    Ok(out)
}

fn normalize_weights(raw: Vec<f64>) -> Result<(Vec<f64>, Vec<f64>)> {
    if raw.iter().any(|w| !w.is_finite() || *w < 0.0) {
        bail!("expression weights must be finite and non-negative");
    }
    let total: f64 = raw.iter().sum();
    if total <= 0.0 {
        bail!("expression weights sum to zero");
    }
    let mut weights = Vec::with_capacity(raw.len());
    let mut cdf = Vec::with_capacity(raw.len());
    let mut acc = 0.0;
    for w in raw {
        let p = w / total;
        weights.push(p);
        acc += p;
        cdf.push(acc);
    }
    if let Some(last) = cdf.last_mut() {
        *last = 1.0;
    }
    Ok((weights, cdf))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_path(label: &str) -> Result<PathBuf> {
        let nanos = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        Ok(std::env::temp_dir().join(format!(
            "alignmark-expression-{label}-{}-{nanos}.tsv",
            std::process::id()
        )))
    }

    #[test]
    fn normalizes_weights() -> Result<()> {
        let (weights, cdf) = normalize_weights(vec![1.0, 3.0])?;
        assert!((weights[0] - 0.25).abs() < 1e-12);
        assert!((weights[1] - 0.75).abs() < 1e-12);
        assert!((cdf[1] - 1.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn loads_headered_expression_table() -> Result<()> {
        let path = temp_path("weights")?;
        fs::write(&path, "transcript_id\tweight\ntx1\t2.5\ntx2\t0\n")?;
        let weights = load_expression_weights(&path)?;
        assert_eq!(
            weights,
            vec![("tx1".to_string(), 2.5), ("tx2".to_string(), 0.0)]
        );
        fs::remove_file(path).ok();
        Ok(())
    }
}
