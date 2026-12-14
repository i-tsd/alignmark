use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{anyhow, bail, Context, Result};
use serde::Serialize;

use crate::rng::AlignmarkRng;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArtIlluminaPreset {
    Pe100Hs20,
    Pe150Hs25,
    Pe150HsXn,
    Pe150HsXt,
}

impl ArtIlluminaPreset {
    pub fn profile_filenames(self) -> (&'static str, &'static str) {
        match self {
            Self::Pe100Hs20 => ("HiSeq2kL100R1.txt", "HiSeq2kL100R2.txt"),
            Self::Pe150Hs25 => ("HiSeq2500L150R1.txt", "HiSeq2500L150R2.txt"),
            Self::Pe150HsXn => ("HiSeqXPCRfreeL150R1.txt", "HiSeqXPCRfreeL150R2.txt"),
            Self::Pe150HsXt => ("HiSeqXtruSeqL150R1.txt", "HiSeqXtruSeqL150R2.txt"),
        }
    }

    pub fn profile_paths(self, profile_dir: impl AsRef<Path>) -> (PathBuf, PathBuf) {
        let dir = profile_dir.as_ref();
        let (r1, r2) = self.profile_filenames();
        (dir.join(r1), dir.join(r2))
    }

    pub fn default_indel_models(self) -> (ArtLikeIndelModel, ArtLikeIndelModel) {
        let _ = self;
        (
            ArtLikeIndelModel {
                insertion_rate: 0.00009,
                deletion_rate: 0.00011,
            },
            ArtLikeIndelModel {
                insertion_rate: 0.00015,
                deletion_rate: 0.00023,
            },
        )
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ArtQualityProfile {
    pub label: String,
    cycles: Vec<QualityCycleDist>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct QualityCycleDist {
    q_by_cumulative: Vec<(u64, u8)>,
    max_cumulative: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SequencingErrorKind {
    Substitution,
    Insertion,
    Deletion,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SequencingErrorEvent {
    pub kind: SequencingErrorKind,
    pub template_offset0: u64,
    pub read_offset0: u64,
    pub from_base: Option<u8>,
    pub to_base: Option<u8>,
    pub quality: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct ReadAlignmentOp {
    pub op: char,
    pub len: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SequencedRead {
    pub sequence: Vec<u8>,
    pub qualities: Vec<u8>,
    pub error_events: Vec<SequencingErrorEvent>,
    pub alignment_ops: Vec<ReadAlignmentOp>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SequencingErrorPlan {
    cycles: Vec<SequencingCyclePlan>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
struct SequencingCyclePlan {
    quality: u8,
    deletion: bool,
    substitution_draw: f64,
    substitution_alt_index: usize,
    insertion_base: Option<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ArtLikeIndelModel {
    pub insertion_rate: f64,
    pub deletion_rate: f64,
}

impl Default for ArtLikeIndelModel {
    fn default() -> Self {
        Self {
            insertion_rate: 0.0,
            deletion_rate: 0.0,
        }
    }
}

impl ArtQualityProfile {
    pub fn from_path(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let file = File::open(path)
            .with_context(|| format!("failed to open ART quality profile: {}", path.display()))?;
        let label = path
            .file_stem()
            .and_then(|x| x.to_str())
            .unwrap_or("art_profile")
            .to_string();
        Self::from_reader(label, BufReader::new(file))
    }

    pub fn from_reader(label: impl Into<String>, reader: impl BufRead) -> Result<Self> {
        let mut cycles: Vec<Option<QualityCycleDist>> = Vec::new();
        let mut lines = reader.lines().enumerate();
        while let Some((line_no, line)) = lines.next() {
            let q_line = line?;
            if q_line.trim().is_empty() {
                continue;
            }
            let Some((dist_line_no, dist_line)) = lines.next() else {
                bail!(
                    "ART quality profile ended after quality line {} without cumulative line",
                    line_no + 1
                );
            };
            let dist_line = dist_line?;
            let q_fields: Vec<&str> = q_line.split_whitespace().collect();
            let d_fields: Vec<&str> = dist_line.split_whitespace().collect();
            if q_fields.is_empty() {
                continue;
            }
            if q_fields[0] != "." {
                continue;
            }
            if q_fields.len() < 3 || d_fields.len() < 3 {
                bail!(
                    "bad ART quality profile near lines {}-{}",
                    line_no + 1,
                    dist_line_no + 1
                );
            }
            if d_fields[0] != q_fields[0] || d_fields[1] != q_fields[1] {
                bail!(
                    "ART quality profile line pair has mismatched symbol/cycle at lines {}-{}",
                    line_no + 1,
                    dist_line_no + 1
                );
            }
            let cycle: usize = q_fields[1]
                .parse()
                .with_context(|| format!("invalid ART profile cycle at line {}", line_no + 1))?;
            let q_values: Vec<u8> = q_fields[2..]
                .iter()
                .map(|x| {
                    x.parse::<u8>()
                        .with_context(|| format!("invalid quality value at line {}", line_no + 1))
                })
                .collect::<Result<_>>()?;
            let cumulatives: Vec<u64> = d_fields[2..]
                .iter()
                .map(|x| {
                    x.parse::<u64>().with_context(|| {
                        format!("invalid cumulative value at line {}", dist_line_no + 1)
                    })
                })
                .collect::<Result<_>>()?;
            if q_values.len() != cumulatives.len() {
                bail!(
                    "ART quality profile line pair has {} qualities but {} cumulatives at cycle {}",
                    q_values.len(),
                    cumulatives.len(),
                    cycle
                );
            }
            let max_cumulative = *cumulatives
                .last()
                .ok_or_else(|| anyhow!("empty cumulative distribution at cycle {}", cycle))?;
            if max_cumulative == 0 {
                bail!("zero cumulative max at ART profile cycle {}", cycle);
            }
            let mut prev = 0_u64;
            for &cum in &cumulatives {
                if cum <= prev {
                    bail!("ART cumulative values must increase at cycle {}", cycle);
                }
                prev = cum;
            }
            if cycles.len() <= cycle {
                cycles.resize_with(cycle + 1, || None);
            }
            cycles[cycle] = Some(QualityCycleDist {
                q_by_cumulative: cumulatives.into_iter().zip(q_values.into_iter()).collect(),
                max_cumulative,
            });
        }
        let cycles: Vec<QualityCycleDist> = cycles
            .into_iter()
            .enumerate()
            .map(|(idx, dist)| dist.ok_or_else(|| anyhow!("missing ART quality cycle {}", idx)))
            .collect::<Result<_>>()?;
        if cycles.is_empty() {
            bail!("ART quality profile did not contain any combined '.' cycles");
        }
        Ok(Self {
            label: label.into(),
            cycles,
        })
    }

    pub fn max_len(&self) -> usize {
        self.cycles.len()
    }

    pub fn sample_quality(&self, cycle: usize, rng: &mut AlignmarkRng) -> Result<u8> {
        let dist = self
            .cycles
            .get(cycle)
            .ok_or_else(|| anyhow!("quality profile '{}' has no cycle {}", self.label, cycle))?;
        let draw = (rng.uniform_f64() * dist.max_cumulative as f64).floor() as u64 + 1;
        let idx = dist
            .q_by_cumulative
            .binary_search_by_key(&draw, |(cum, _)| *cum)
            .unwrap_or_else(|idx| idx);
        Ok(dist.q_by_cumulative[idx].1)
    }

    pub fn sample_ascii_qualities(&self, len: usize, rng: &mut AlignmarkRng) -> Result<Vec<u8>> {
        if len > self.max_len() {
            bail!(
                "requested read length {} exceeds ART profile '{}' max length {}",
                len,
                self.label,
                self.max_len()
            );
        }
        let mut out = Vec::with_capacity(len);
        for cycle in 0..len {
            out.push(self.sample_quality(cycle, rng)?.saturating_add(33));
        }
        Ok(out)
    }
}

pub fn apply_art_substitution_errors(
    sequence: &[u8],
    profile: &ArtQualityProfile,
    rng: &mut AlignmarkRng,
) -> Result<SequencedRead> {
    apply_art_errors(sequence, profile, ArtLikeIndelModel::default(), rng)
}

pub fn apply_art_errors(
    sequence: &[u8],
    profile: &ArtQualityProfile,
    indel_model: ArtLikeIndelModel,
    rng: &mut AlignmarkRng,
) -> Result<SequencedRead> {
    let plan = SequencingErrorPlan::sample(sequence.len(), profile, indel_model, rng)?;
    apply_art_errors_with_plan(sequence, &plan)
}

impl SequencingErrorPlan {
    pub fn sample(
        template_len: usize,
        profile: &ArtQualityProfile,
        indel_model: ArtLikeIndelModel,
        rng: &mut AlignmarkRng,
    ) -> Result<Self> {
        validate_rate(indel_model.insertion_rate, "insertion_rate")?;
        validate_rate(indel_model.deletion_rate, "deletion_rate")?;
        if template_len > profile.max_len() {
            bail!(
                "requested read template length {} exceeds ART profile '{}' max length {}",
                template_len,
                profile.label,
                profile.max_len()
            );
        }
        let mut cycles = Vec::with_capacity(template_len);
        for idx in 0..template_len {
            let quality = profile.sample_quality(idx, rng)?;
            let deletion = rng.uniform_f64() < indel_model.deletion_rate;
            let substitution_draw = rng.uniform_f64();
            let substitution_alt_index = rng.uniform_usize(3);
            let insertion_base = if rng.uniform_f64() < indel_model.insertion_rate {
                Some(random_base(rng))
            } else {
                None
            };
            cycles.push(SequencingCyclePlan {
                quality,
                deletion,
                substitution_draw,
                substitution_alt_index,
                insertion_base,
            });
        }
        Ok(Self { cycles })
    }

    pub fn len(&self) -> usize {
        self.cycles.len()
    }

    pub fn is_empty(&self) -> bool {
        self.cycles.is_empty()
    }
}

pub fn apply_art_errors_with_plan(
    sequence: &[u8],
    plan: &SequencingErrorPlan,
) -> Result<SequencedRead> {
    apply_art_errors_with_reference_plan(sequence, sequence, plan)
}

pub fn apply_art_errors_with_reference_plan(
    sequence: &[u8],
    substitution_reference: &[u8],
    plan: &SequencingErrorPlan,
) -> Result<SequencedRead> {
    apply_errors_with_reference_plan(sequence, substitution_reference, plan, None)
}

pub fn apply_errors_with_reference_plan(
    sequence: &[u8],
    substitution_reference: &[u8],
    plan: &SequencingErrorPlan,
    fixed_substitution_rate: Option<f64>,
) -> Result<SequencedRead> {
    if let Some(rate) = fixed_substitution_rate {
        validate_rate(rate, "fixed_substitution_rate")?;
    }
    if sequence.len() != plan.len() {
        bail!(
            "sequencing error plan length {} does not match template length {}",
            plan.len(),
            sequence.len()
        );
    }
    if substitution_reference.len() != sequence.len() {
        bail!(
            "substitution reference length {} does not match template length {}",
            substitution_reference.len(),
            sequence.len()
        );
    }
    let mut out = Vec::with_capacity(sequence.len());
    let mut qualities = Vec::with_capacity(sequence.len());
    let mut error_events = Vec::new();
    let mut alignment_ops = Vec::new();
    for (idx, ((base, reference_base), cycle)) in sequence
        .iter()
        .copied()
        .zip(substitution_reference.iter().copied())
        .zip(&plan.cycles)
        .enumerate()
    {
        let q = fixed_substitution_rate
            .map(phred_quality_for_probability)
            .unwrap_or(cycle.quality);
        let substitution_probability =
            fixed_substitution_rate.unwrap_or_else(|| phred_error_probability(cycle.quality));
        if is_acgt(base) && cycle.deletion {
            push_read_op(&mut alignment_ops, 'D', 1);
            error_events.push(SequencingErrorEvent {
                kind: SequencingErrorKind::Deletion,
                template_offset0: idx as u64,
                read_offset0: out.len() as u64,
                from_base: Some(base),
                to_base: None,
                quality: q,
            });
        } else {
            let mut observed = base;
            if is_acgt(observed) && cycle.substitution_draw < substitution_probability {
                let from_base = observed;
                let anchor = if fixed_substitution_rate.is_some() {
                    from_base
                } else if is_acgt(reference_base) {
                    reference_base
                } else {
                    from_base
                };
                observed = other_base_by_index(anchor, cycle.substitution_alt_index);
                if observed != from_base {
                    error_events.push(SequencingErrorEvent {
                        kind: SequencingErrorKind::Substitution,
                        template_offset0: idx as u64,
                        read_offset0: out.len() as u64,
                        from_base: Some(from_base),
                        to_base: Some(observed),
                        quality: q,
                    });
                }
            }
            out.push(observed);
            qualities.push(q.saturating_add(33));
            push_read_op(&mut alignment_ops, 'M', 1);
        }
        if let Some(inserted) = cycle.insertion_base {
            out.push(inserted);
            qualities.push(q.saturating_add(33));
            push_read_op(&mut alignment_ops, 'I', 1);
            error_events.push(SequencingErrorEvent {
                kind: SequencingErrorKind::Insertion,
                template_offset0: idx as u64,
                read_offset0: out.len().saturating_sub(1) as u64,
                from_base: None,
                to_base: Some(inserted),
                quality: q,
            });
        }
    }
    Ok(SequencedRead {
        sequence: out,
        qualities,
        error_events,
        alignment_ops,
    })
}

fn validate_rate(rate: f64, name: &str) -> Result<()> {
    if !rate.is_finite() || !(0.0..=1.0).contains(&rate) {
        bail!("{name} must be a finite probability in [0,1], got {rate}");
    }
    Ok(())
}

fn push_read_op(ops: &mut Vec<ReadAlignmentOp>, op: char, len: u64) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if last.op == op {
            last.len += len;
            return;
        }
    }
    ops.push(ReadAlignmentOp { op, len });
}

fn phred_error_probability(q: u8) -> f64 {
    10_f64.powf(-(q as f64) / 10.0)
}

fn phred_quality_for_probability(probability: f64) -> u8 {
    if probability == 0.0 {
        return 93;
    }
    (-10.0 * probability.log10()).round().clamp(0.0, 93.0) as u8
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

fn other_base_by_index(base: u8, idx: usize) -> u8 {
    let mut seen = 0_usize;
    for candidate in *b"ACGT" {
        if candidate == base {
            continue;
        }
        if seen == idx % 3 {
            return candidate;
        }
        seen += 1;
    }
    unreachable!("ACGT has three alternatives for any ACGT base")
}

fn random_base(rng: &mut AlignmarkRng) -> u8 {
    const BASES: &[u8; 4] = b"ACGT";
    BASES[rng.uniform_usize(BASES.len())]
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    #[test]
    fn q0_forces_substitution_on_acgt() -> Result<()> {
        let profile = ArtQualityProfile::from_reader("q0", Cursor::new(". 0 0\n. 0 1\n"))?;
        let mut rng = AlignmarkRng::new(2);
        let read = apply_art_substitution_errors(b"A", &profile, &mut rng)?;
        assert_ne!(read.sequence, b"A");
        assert_eq!(read.qualities, b"!");
        assert_eq!(read.error_events.len(), 1);
        assert_eq!(read.error_events[0].kind, SequencingErrorKind::Substitution);
        assert_eq!(
            read.alignment_ops,
            vec![ReadAlignmentOp { op: 'M', len: 1 }]
        );
        Ok(())
    }

    #[test]
    fn indels_change_sequence_and_alignment_ops() -> Result<()> {
        let profile =
            ArtQualityProfile::from_reader("q40", Cursor::new(". 0 40\n. 0 1\n. 1 40\n. 1 1\n"))?;
        let mut rng = AlignmarkRng::new(3);
        let read = apply_art_errors(
            b"AC",
            &profile,
            ArtLikeIndelModel {
                insertion_rate: 1.0,
                deletion_rate: 1.0,
            },
            &mut rng,
        )?;
        assert_eq!(read.sequence.len(), 2);
        assert_eq!(
            read.alignment_ops,
            vec![
                ReadAlignmentOp { op: 'D', len: 1 },
                ReadAlignmentOp { op: 'I', len: 1 },
                ReadAlignmentOp { op: 'D', len: 1 },
                ReadAlignmentOp { op: 'I', len: 1 }
            ]
        );
        assert_eq!(read.error_events.len(), 4);
        Ok(())
    }
}
