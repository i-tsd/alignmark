use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::rng::AlignmarkRng;
use crate::transcript::{TranscriptModel, TranscriptProjectionBlock};

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case", tag = "family")]
pub enum InsertLengthModel {
    Fixed {
        len: u64,
    },
    LogNormal {
        mu: f64,
        sigma: f64,
    },
    ShiftedGamma {
        offset: f64,
        shape: f64,
        scale: f64,
        min_len: u64,
        max_len: u64,
    },
    Empirical {
        source: String,
        lengths: Vec<u64>,
        #[serde(skip)]
        cdf: Vec<f64>,
    },
}

impl InsertLengthModel {
    pub fn sample_len(&self, rng: &mut AlignmarkRng) -> Result<u64> {
        let len = match self {
            InsertLengthModel::Fixed { len } => *len,
            InsertLengthModel::LogNormal { mu, sigma } => {
                if !mu.is_finite() || !sigma.is_finite() || *sigma < 0.0 {
                    bail!("invalid lognormal insert parameters: mu={mu}, sigma={sigma}");
                }
                (*mu + *sigma * rng.normal01()).exp().round().max(1.0) as u64
            }
            InsertLengthModel::ShiftedGamma {
                offset,
                shape,
                scale,
                min_len,
                max_len,
            } => {
                if !offset.is_finite()
                    || !shape.is_finite()
                    || !scale.is_finite()
                    || *shape <= 0.0
                    || *scale <= 0.0
                    || *min_len == 0
                    || max_len < min_len
                {
                    bail!(
                        "invalid shifted-gamma insert parameters: offset={offset}, shape={shape}, scale={scale}, min_len={min_len}, max_len={max_len}"
                    );
                }
                let raw = (*offset + rng.gamma(*shape) * *scale).round();
                raw.clamp(*min_len as f64, *max_len as f64) as u64
            }
            InsertLengthModel::Empirical { lengths, cdf, .. } => {
                let draw = rng.uniform_f64();
                let index = cdf
                    .binary_search_by(|value| value.partial_cmp(&draw).unwrap())
                    .unwrap_or_else(|index| index)
                    .min(lengths.len() - 1);
                lengths[index]
            }
        };
        if len == 0 {
            bail!("insert length model produced zero-length insert");
        }
        Ok(len)
    }

    pub fn from_table(path: &Path) -> Result<Self> {
        let reader =
            BufReader::new(File::open(path).with_context(|| {
                format!("failed to open insert length table {}", path.display())
            })?);
        let mut lengths = Vec::new();
        let mut weights = Vec::new();
        for (line_no, line) in reader.lines().enumerate() {
            let line = line?;
            if line_no == 0 {
                if line != "length\tweight" {
                    bail!("insert length table header must be length and weight");
                }
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let (length, weight) = line
                .split_once('\t')
                .ok_or_else(|| anyhow::anyhow!("invalid insert length row {}", line_no + 1))?;
            lengths.push(length.parse::<u64>()?);
            weights.push(weight.parse::<f64>()?);
        }
        let total: f64 = weights.iter().sum();
        if lengths.is_empty()
            || lengths.contains(&0)
            || weights
                .iter()
                .any(|weight| !weight.is_finite() || *weight < 0.0)
            || total <= 0.0
        {
            bail!("insert length table has no positive distribution");
        }
        let mut running = 0.0;
        let mut cdf = weights
            .into_iter()
            .map(|weight| {
                running += weight / total;
                running
            })
            .collect::<Vec<_>>();
        *cdf.last_mut().unwrap() = 1.0;
        Ok(Self::Empirical {
            source: path.display().to_string(),
            lengths,
            cdf,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case", tag = "mode")]
pub enum InsertPositionModel {
    Uniform,
    CoveragePrior { knots: Vec<(f64, f64)> },
}

impl InsertPositionModel {
    fn sample_start(
        &self,
        transcript_len: u64,
        insert_len: u64,
        rng: &mut AlignmarkRng,
    ) -> Result<u64> {
        if insert_len > transcript_len {
            bail!(
                "insert length {} exceeds transcript length {}",
                insert_len,
                transcript_len
            );
        }
        let choices = transcript_len - insert_len + 1;
        match self {
            InsertPositionModel::Uniform => Ok(rng.uniform_usize(choices as usize) as u64),
            InsertPositionModel::CoveragePrior { knots } => {
                let curve = CoverageCurve::new(knots)?;
                let max_weight = curve.max_weight().max(f64::MIN_POSITIVE);
                for _ in 0..4096 {
                    let start = rng.uniform_usize(choices as usize) as u64;
                    let center = start as f64 + insert_len as f64 / 2.0;
                    let u = center / transcript_len as f64;
                    if rng.uniform_f64() <= curve.weight(u) / max_weight {
                        return Ok(start);
                    }
                }
                Ok(rng.uniform_usize(choices as usize) as u64)
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SampledInsert {
    pub transcript_index: usize,
    pub transcript_id: String,
    pub tx_start0: u64,
    pub tx_end0: u64,
    pub len: u64,
    pub center_u: f64,
    pub genomic_blocks: Vec<TranscriptProjectionBlock>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct InsertSampler {
    pub length_model: InsertLengthModel,
    pub position_model: InsertPositionModel,
    pub max_len_attempts: u32,
}

impl InsertSampler {
    pub fn new(length_model: InsertLengthModel, position_model: InsertPositionModel) -> Self {
        Self {
            length_model,
            position_model,
            max_len_attempts: 1024,
        }
    }

    pub fn sample_for_transcript(
        &self,
        transcript: &TranscriptModel,
        rng: &mut AlignmarkRng,
    ) -> Result<SampledInsert> {
        let mut rejected_long = 0_u32;
        let len = loop {
            let candidate = self.length_model.sample_len(rng)?;
            if candidate <= transcript.spliced_len {
                break candidate;
            }
            rejected_long += 1;
            if rejected_long >= self.max_len_attempts {
                bail!(
                    "failed to sample insert <= transcript length {} for {} after {} attempts",
                    transcript.spliced_len,
                    transcript.transcript_id,
                    self.max_len_attempts
                );
            }
        };
        self.sample_for_transcript_with_len(transcript, len, rng)
    }

    pub fn sample_for_transcript_with_len(
        &self,
        transcript: &TranscriptModel,
        len: u64,
        rng: &mut AlignmarkRng,
    ) -> Result<SampledInsert> {
        let tx_start0 = self
            .position_model
            .sample_start(transcript.spliced_len, len, rng)?;
        let tx_end0 = tx_start0 + len;
        let genomic_blocks = transcript.project_interval(tx_start0, tx_end0)?;
        Ok(SampledInsert {
            transcript_index: transcript.transcript_index,
            transcript_id: transcript.transcript_id.clone(),
            tx_start0,
            tx_end0,
            len,
            center_u: (tx_start0 as f64 + len as f64 / 2.0) / transcript.spliced_len as f64,
            genomic_blocks,
        })
    }
}

struct CoverageCurve<'a> {
    knots: &'a [(f64, f64)],
}

impl<'a> CoverageCurve<'a> {
    fn new(knots: &'a [(f64, f64)]) -> Result<Self> {
        if knots.len() < 2 {
            bail!("coverage_prior requires at least two knots");
        }
        let mut prev_u = f64::NEG_INFINITY;
        for &(u, w) in knots {
            if !u.is_finite() || !w.is_finite() || w < 0.0 {
                bail!("coverage_prior knots must be finite with non-negative weights");
            }
            if !(0.0..=1.0).contains(&u) {
                bail!("coverage_prior knot coordinate out of [0,1]: {u}");
            }
            if u <= prev_u {
                bail!("coverage_prior knot coordinates must be strictly increasing");
            }
            prev_u = u;
        }
        Ok(Self { knots })
    }

    fn weight(&self, u: f64) -> f64 {
        let u = u.clamp(0.0, 1.0);
        if u <= self.knots[0].0 {
            return self.knots[0].1;
        }
        for pair in self.knots.windows(2) {
            let (u0, w0) = pair[0];
            let (u1, w1) = pair[1];
            if u <= u1 {
                let t = (u - u0) / (u1 - u0);
                return w0 + t * (w1 - w0);
            }
        }
        self.knots.last().unwrap().1
    }

    fn max_weight(&self) -> f64 {
        self.knots.iter().map(|(_, w)| *w).fold(0.0_f64, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shifted_gamma_respects_bounds() -> Result<()> {
        let mut rng = AlignmarkRng::new(19);
        let model = InsertLengthModel::ShiftedGamma {
            offset: 24.0,
            shape: 2.0,
            scale: 12.0,
            min_len: 25,
            max_len: 101,
        };
        for _ in 0..256 {
            let len = model.sample_len(&mut rng)?;
            assert!((25..=101).contains(&len));
        }
        Ok(())
    }

    #[test]
    fn coverage_curve_interpolates() -> Result<()> {
        let knots = vec![(0.0, 1.0), (0.5, 3.0), (1.0, 1.0)];
        let curve = CoverageCurve::new(&knots)?;
        assert!((curve.weight(0.25) - 2.0).abs() < 1e-12);
        assert!((curve.max_weight() - 3.0).abs() < 1e-12);
        Ok(())
    }
}
