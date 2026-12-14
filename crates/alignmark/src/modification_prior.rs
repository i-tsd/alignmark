//! Empirical exon modification probabilities from compact plant and mammal priors.
use crate::transcript::{TranscriptModel, TranscriptRegionSpan};
use crate::{AlignmarkRng, ConversionDirection, GenomicSite};
use annotate_lib::types::RegionKind;
use clap::ValueEnum;
use serde::Serialize;

const PRIOR_GROUPS: usize = 4;
const PRIOR_CALLABLE_THRESHOLD: f64 = 0.1;

#[derive(Debug, Clone, Copy, ValueEnum, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ModificationPrior {
    Plant,
    Mammal,
}

#[derive(Debug, Clone, Copy)]
enum MotifClass {
    Rrach,
    DrachNotRrach,
    RacNotDrach,
    NonRac,
}

impl MotifClass {
    fn index(self) -> usize {
        match self {
            Self::Rrach => 0,
            Self::DrachNotRrach => 1,
            Self::RacNotDrach => 2,
            Self::NonRac => 3,
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum CandidateGroup {
    Annotated(usize),
    ExonOther,
    NonExon,
}

impl CandidateGroup {
    fn prior_index(self) -> Option<usize> {
        match self {
            Self::Annotated(index) => Some(index),
            Self::ExonOther => Some(3),
            Self::NonExon => None,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct CandidateShape {
    group: usize,
    positional_weight: f64,
    motif: Option<MotifClass>,
}

#[derive(Debug)]
struct PriorStats {
    weighted_totals: [f64; PRIOR_GROUPS],
    annotated_baseline: f64,
}

impl PriorStats {
    fn new() -> Self {
        Self {
            weighted_totals: [0.0; PRIOR_GROUPS],
            annotated_baseline: 0.0,
        }
    }

    fn observe(&mut self, shape: CandidateShape, site_probability: f64) {
        self.weighted_totals[shape.group] += shape.positional_weight * site_probability;
        if shape.group < 3 {
            self.annotated_baseline += site_probability;
        }
    }
}

/// Select callable exon sites from absolute motif probabilities, redistribute
/// them with the metagene envelope, and sample their modification fraction.
pub fn site_probabilities(
    transcripts: &[&TranscriptModel],
    direction: ConversionDirection,
    preset: Option<ModificationPrior>,
    uniform_modified_fraction: f64,
    rng: &mut AlignmarkRng,
) -> Vec<GenomicSite> {
    let params = preset.map(PriorParams::for_preset);
    let mut stats = PriorStats::new();
    if let Some(params) = params {
        for transcript in transcripts {
            for (pos, &base) in transcript.sequence().iter().enumerate() {
                if base != direction.from_base() {
                    continue;
                }
                let region = region_at(&transcript.regions, pos as u64);
                let kind = region.map_or(RegionKind::ExonOther, |span| span.kind);
                let group = candidate_group(kind, params);
                if let Some(shape) =
                    candidate_shape(transcript, pos, region, group, direction, params)
                {
                    stats.observe(shape, params.site_probability(shape.motif));
                }
            }
        }
    }
    let mut group_mass = [0.0; PRIOR_GROUPS];
    if let Some(params) = params {
        let present_fraction: f64 = params
            .regions
            .iter()
            .enumerate()
            .filter(|(region, _)| stats.weighted_totals[*region] > 0.0)
            .map(|(_, region)| region.fraction)
            .sum();
        for (region_index, region) in params.regions.iter().enumerate() {
            if stats.weighted_totals[region_index] > 0.0 {
                group_mass[region_index] =
                    stats.annotated_baseline * region.fraction / present_fraction;
            }
        }
    }

    let mut sites = Vec::new();
    for transcript in transcripts {
        for (pos, &base) in transcript.sequence().iter().enumerate() {
            if base != direction.from_base() {
                continue;
            }
            let region = region_at(&transcript.regions, pos as u64);
            let kind = region.map_or(RegionKind::ExonOther, |span| span.kind);
            let selection_probability = params
                .and_then(|params| {
                    let group = candidate_group(kind, params);
                    candidate_shape(transcript, pos, region, group, direction, params).map(
                        |shape| {
                            let base_probability = params.site_probability(shape.motif);
                            if shape.group == 3 {
                                base_probability
                            } else {
                                group_mass[shape.group] * shape.positional_weight * base_probability
                                    / stats.weighted_totals[shape.group]
                            }
                        },
                    )
                })
                .unwrap_or(0.0);
            let selected = rng.uniform_f64() < selection_probability;
            if !selected && uniform_modified_fraction == 0.0 {
                continue;
            }
            let site_probability = if selected {
                sample_callable_beta(params.unwrap(), rng)
            } else {
                0.0
            };
            let probability = 1.0 - (1.0 - uniform_modified_fraction) * (1.0 - site_probability);
            sites.push(genomic_site(transcript, pos as u64, kind, probability));
        }
    }
    sites
}

fn sample_callable_beta(params: PriorParams, rng: &mut AlignmarkRng) -> f64 {
    loop {
        let x = rng.gamma(params.stoichiometry_alpha);
        let value = x / (x + rng.gamma(params.stoichiometry_beta));
        if value > PRIOR_CALLABLE_THRESHOLD {
            return value;
        }
    }
}

fn candidate_group(kind: RegionKind, params: PriorParams) -> CandidateGroup {
    if let Some(index) = params.region_index(kind) {
        CandidateGroup::Annotated(index)
    } else if kind == RegionKind::ExonOther {
        CandidateGroup::ExonOther
    } else {
        CandidateGroup::NonExon
    }
}

fn candidate_shape(
    transcript: &TranscriptModel,
    pos: usize,
    region: Option<&TranscriptRegionSpan>,
    group: CandidateGroup,
    direction: ConversionDirection,
    params: PriorParams,
) -> Option<CandidateShape> {
    let group_index = group.prior_index()?;
    let positional_weight = match group {
        CandidateGroup::Annotated(index) => {
            let span = region.unwrap();
            let u = ((pos as u64 - span.tx_start0) as f64 + 0.5)
                / (span.tx_end0 - span.tx_start0) as f64;
            beta_kernel(u, params.regions[index].alpha, params.regions[index].beta)
        }
        CandidateGroup::ExonOther => 1.0,
        CandidateGroup::NonExon => unreachable!(),
    };
    Some(CandidateShape {
        group: group_index,
        positional_weight,
        motif: (direction.from_base() == b'A').then(|| classify_motif(transcript.sequence(), pos)),
    })
}

fn genomic_site(
    transcript: &TranscriptModel,
    pos0: u64,
    kind: RegionKind,
    p_modified: f64,
) -> GenomicSite {
    let block = transcript
        .exons
        .iter()
        .find(|block| block.tx_start0 <= pos0 && pos0 < block.tx_end0)
        .unwrap();
    let offset = pos0 - block.tx_start0;
    GenomicSite {
        chrom: block.chrom.clone(),
        pos1: if block.strand.as_char() == '+' {
            block.genome_start1 + offset
        } else {
            block.genome_end1 - offset
        },
        strand: block.strand.as_char(),
        p_modified,
        region: format!("{:?}", kind),
    }
}

#[derive(Debug, Clone, Copy)]
struct PriorParams {
    regions: [RegionPriorParams; 3],
    motif_site_probabilities: [f64; 4],
    other_base_site_probability: f64,
    stoichiometry_alpha: f64,
    stoichiometry_beta: f64,
}

#[derive(Debug, Clone, Copy)]
struct RegionPriorParams {
    kind: RegionKind,
    fraction: f64,
    alpha: f64,
    beta: f64,
}

impl PriorParams {
    fn for_preset(preset: ModificationPrior) -> Self {
        match preset {
            ModificationPrior::Plant => Self {
                regions: [
                    RegionPriorParams {
                        kind: RegionKind::Utr5,
                        fraction: 0.013559,
                        alpha: 1.0,
                        beta: 1.0,
                    },
                    RegionPriorParams {
                        kind: RegionKind::Cds,
                        fraction: 0.090275,
                        alpha: 2.689767,
                        beta: 1.0,
                    },
                    RegionPriorParams {
                        kind: RegionKind::Utr3,
                        fraction: 0.896166,
                        alpha: 1.0,
                        beta: 1.243210,
                    },
                ],
                motif_site_probabilities: [0.019600779, 0.016691234, 0.006703905, 0.001799750],
                other_base_site_probability: 0.003028282,
                stoichiometry_alpha: 0.498016,
                stoichiometry_beta: 1.547946,
            },
            ModificationPrior::Mammal => Self {
                regions: [
                    RegionPriorParams {
                        kind: RegionKind::Utr5,
                        fraction: 0.097635,
                        alpha: 1.0,
                        beta: 1.646929,
                    },
                    RegionPriorParams {
                        kind: RegionKind::Cds,
                        fraction: 0.490886,
                        alpha: 1.273616,
                        beta: 1.0,
                    },
                    RegionPriorParams {
                        kind: RegionKind::Utr3,
                        fraction: 0.411480,
                        alpha: 1.0,
                        beta: 1.971893,
                    },
                ],
                motif_site_probabilities: [0.086285838, 0.035159286, 0.018042225, 0.000662319],
                other_base_site_probability: 0.006264940,
                stoichiometry_alpha: 0.265813,
                stoichiometry_beta: 0.921080,
            },
        }
    }

    fn region_index(&self, kind: RegionKind) -> Option<usize> {
        self.regions.iter().position(|region| region.kind == kind)
    }

    fn site_probability(&self, motif: Option<MotifClass>) -> f64 {
        motif.map_or(self.other_base_site_probability, |motif| {
            self.motif_site_probabilities[motif.index()]
        })
    }
}

fn region_at(regions: &[TranscriptRegionSpan], pos0: u64) -> Option<&TranscriptRegionSpan> {
    regions
        .iter()
        .find(|region| region.tx_start0 <= pos0 && pos0 < region.tx_end0)
}

fn classify_motif(sequence: &[u8], pos: usize) -> MotifClass {
    if pos < 2 || pos + 2 >= sequence.len() {
        return MotifClass::NonRac;
    }
    let m2 = sequence[pos - 2];
    let m1 = sequence[pos - 1];
    let p1 = sequence[pos + 1];
    let p2 = sequence[pos + 2];
    if is_r(m2) && is_r(m1) && p1 == b'C' && is_h(p2) {
        MotifClass::Rrach
    } else if is_d(m2) && is_r(m1) && p1 == b'C' && is_h(p2) {
        MotifClass::DrachNotRrach
    } else if is_r(m1) && p1 == b'C' {
        MotifClass::RacNotDrach
    } else {
        MotifClass::NonRac
    }
}

fn beta_kernel(u: f64, alpha: f64, beta: f64) -> f64 {
    let u = u.clamp(1e-9, 1.0 - 1e-9);
    u.powf(alpha - 1.0) * (1.0 - u).powf(beta - 1.0)
}

fn is_r(base: u8) -> bool {
    matches!(base, b'A' | b'G')
}

fn is_d(base: u8) -> bool {
    matches!(base, b'A' | b'G' | b'T')
}

fn is_h(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'T')
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TranscriptProjectionBlock;
    use annotate_lib::types::{RegionSource, Strand};

    fn transcript(sequence: Vec<u8>, regions: Vec<TranscriptRegionSpan>) -> TranscriptModel {
        let length = sequence.len() as u64;
        TranscriptModel {
            transcript_index: 0,
            gene_id: "g".into(),
            gene_name: None,
            gene_biotype: None,
            transcript_id: "tx".into(),
            transcript_name: None,
            transcript_biotype: None,
            chrom: "chr1".into(),
            strand: Strand::Plus,
            spliced_len: length,
            exon_count: 1,
            is_predicted_like: false,
            is_protein_coding_like: true,
            exons: vec![TranscriptProjectionBlock {
                tx_start0: 0,
                tx_end0: length,
                chrom: "chr1".into(),
                genome_start1: 1,
                genome_end1: length,
                strand: Strand::Plus,
                exon_index: 0,
            }],
            regions,
            sequence,
        }
    }

    #[test]
    fn stoichiometry_follows_the_mammal_beta_approximation() {
        let params = PriorParams::for_preset(ModificationPrior::Mammal);
        let mut rng = AlignmarkRng::new(11);
        let values = (0..20_000)
            .map(|_| sample_callable_beta(params, &mut rng))
            .collect::<Vec<_>>();
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        assert!(values.iter().all(|value| *value > 0.1));
        assert!((mean - 0.449).abs() < 0.01);
    }

    #[test]
    fn absolute_rrach_prior_sets_site_density() {
        let tx = transcript(b"GGACT".repeat(100_000), vec![]);
        let sites = site_probabilities(
            &[&tx],
            ConversionDirection::A2G,
            Some(ModificationPrior::Mammal),
            0.0,
            &mut AlignmarkRng::new(11),
        );
        assert!((8_200..9_000).contains(&sites.len()));
    }

    #[test]
    fn prior_excludes_non_exon_bases_without_uniform_background() {
        let tx = transcript(
            b"GGACT".repeat(20_000),
            vec![
                TranscriptRegionSpan {
                    tx_start0: 0,
                    tx_end0: 50_000,
                    kind: RegionKind::Cds,
                    source: RegionSource::Annotated,
                },
                TranscriptRegionSpan {
                    tx_start0: 50_000,
                    tx_end0: 100_000,
                    kind: RegionKind::Intron,
                    source: RegionSource::Annotated,
                },
            ],
        );
        let sites = site_probabilities(
            &[&tx],
            ConversionDirection::A2G,
            Some(ModificationPrior::Mammal),
            0.0,
            &mut AlignmarkRng::new(11),
        );
        assert!(!sites.is_empty());
        assert!(sites.iter().all(|site| site.region == "Cds"));
    }

    #[test]
    fn uniform_background_includes_every_source_base() {
        let tx = transcript(
            b"AGAAAGAAAA".to_vec(),
            vec![TranscriptRegionSpan {
                tx_start0: 0,
                tx_end0: 10,
                kind: RegionKind::Intron,
                source: RegionSource::Annotated,
            }],
        );
        let sites = site_probabilities(
            &[&tx],
            ConversionDirection::A2G,
            None,
            0.25,
            &mut AlignmarkRng::new(11),
        );
        assert_eq!(sites.len(), 8);
        assert!(sites.iter().all(|site| site.p_modified == 0.25));
    }
}
