use std::collections::HashMap;

use serde::Serialize;

use crate::conversion::{ConversionDirection, ModificationProfile, ModificationSite};
use crate::insert::SampledInsert;
use crate::rng::AlignmarkRng;
use crate::transcript::{TranscriptModel, TranscriptProjectionBlock};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ModificationState {
    Modified,
    Unmodified,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CoveredSiteTruth {
    pub tx_pos0: u64,
    pub insert_offset0: u64,
    pub state: ModificationState,
    pub site: ModificationSite,
}

impl CoveredSiteTruth {
    pub fn site_id(&self) -> &str {
        &self.site.site_id
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct InsertTemplate {
    pub transcript_index: usize,
    pub transcript_id: String,
    pub isoform_id: String,
    pub tx_start0: u64,
    pub tx_end0: u64,
    pub genomic_blocks: Vec<TranscriptProjectionBlock>,
    pub sequence: Vec<u8>,
    pub covered_sites: Vec<CoveredSiteTruth>,
}

impl InsertTemplate {
    pub fn construct(
        transcript: &TranscriptModel,
        insert: &SampledInsert,
        isoform_id: impl Into<String>,
        profile: Option<&ModificationProfile>,
        rng: &mut AlignmarkRng,
    ) -> Self {
        let covered_sites = profile
            .into_iter()
            .flat_map(|profile| profile.covered_sites(insert))
            .map(|covered| CoveredSiteTruth {
                tx_pos0: covered.site.tx_pos0,
                insert_offset0: covered.insert_offset0,
                state: if rng.uniform_f64() < covered.site.p_modified {
                    ModificationState::Modified
                } else {
                    ModificationState::Unmodified
                },
                site: covered.site.clone(),
            })
            .collect();
        Self {
            transcript_index: transcript.transcript_index,
            transcript_id: transcript.transcript_id.clone(),
            isoform_id: isoform_id.into(),
            tx_start0: insert.tx_start0,
            tx_end0: insert.tx_end0,
            genomic_blocks: insert.genomic_blocks.clone(),
            sequence: transcript.sequence()[insert.tx_start0 as usize..insert.tx_end0 as usize]
                .to_vec(),
            covered_sites,
        }
    }

    pub fn construct_from_sequence(
        transcript_id: impl Into<String>,
        insert: &SampledInsert,
        isoform_id: impl Into<String>,
        sequence: Vec<u8>,
        profile: Option<&ModificationProfile>,
        rng: &mut AlignmarkRng,
    ) -> Self {
        let covered_sites = profile
            .into_iter()
            .flat_map(|profile| profile.covered_sites(insert))
            .map(|covered| CoveredSiteTruth {
                tx_pos0: covered.site.tx_pos0,
                insert_offset0: covered.insert_offset0,
                state: if rng.uniform_f64() < covered.site.p_modified {
                    ModificationState::Modified
                } else {
                    ModificationState::Unmodified
                },
                site: covered.site.clone(),
            })
            .collect();
        Self {
            transcript_index: insert.transcript_index,
            transcript_id: transcript_id.into(),
            isoform_id: isoform_id.into(),
            tx_start0: insert.tx_start0,
            tx_end0: insert.tx_end0,
            genomic_blocks: insert.genomic_blocks.clone(),
            sequence,
            covered_sites,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct SecondaryConversion {
    pub direction: ConversionDirection,
    pub rate: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ConversionModel {
    pub primary_direction: ConversionDirection,
    pub primary_rate: f64,
    pub modified_leak_rate: f64,
    pub uniform_modified_fraction: f64,
    pub secondary: Option<SecondaryConversion>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "snake_case", tag = "mode")]
pub enum ConversionMode {
    None,
    Directional { model: ConversionModel },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ConversionEventKind {
    Converted,
    RetainedModified,
    LeakConverted,
    Unconverted,
    SecondaryConverted,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ConversionEvent {
    pub insert_offset0: u64,
    pub tx_pos0: u64,
    pub direction: ConversionDirection,
    pub kind: ConversionEventKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ConvertedInsert {
    pub template: InsertTemplate,
    pub sequence: Vec<u8>,
    pub events: Vec<ConversionEvent>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ConversionOutputPlan {
    pub name: String,
    pub conversion: ConversionMode,
}

impl ConversionOutputPlan {
    pub fn none(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            conversion: ConversionMode::None,
        }
    }

    pub fn directional(name: impl Into<String>, model: ConversionModel) -> Self {
        Self {
            name: name.into(),
            conversion: ConversionMode::Directional { model },
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ConversionOutputInsert {
    pub output_name: String,
    pub converted: ConvertedInsert,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MoleculeBatchRecord {
    pub molecule_id: u64,
    pub template: InsertTemplate,
    pub outputs: Vec<ConversionOutputInsert>,
}

impl MoleculeBatchRecord {
    pub fn branch_outputs(
        molecule_id: u64,
        template: InsertTemplate,
        plans: &[ConversionOutputPlan],
        rng: &mut AlignmarkRng,
    ) -> Self {
        let outputs = plans
            .iter()
            .map(|plan| ConversionOutputInsert {
                output_name: plan.name.clone(),
                converted: ConvertedInsert::from_template_with_mode(
                    template.clone(),
                    plan.conversion,
                    rng,
                ),
            })
            .collect();
        Self {
            molecule_id,
            template,
            outputs,
        }
    }
}

impl ConvertedInsert {
    pub fn from_template_with_mode(
        template: InsertTemplate,
        mode: ConversionMode,
        rng: &mut AlignmarkRng,
    ) -> Self {
        match mode {
            ConversionMode::None => Self::without_conversion(template),
            ConversionMode::Directional { model } => Self::convert(template, model, rng),
        }
    }

    pub fn without_conversion(template: InsertTemplate) -> Self {
        Self {
            sequence: template.sequence.clone(),
            template,
            events: Vec::new(),
        }
    }

    pub fn convert(
        template: InsertTemplate,
        model: ConversionModel,
        rng: &mut AlignmarkRng,
    ) -> Self {
        let explicit_states: HashMap<u64, ModificationState> = template
            .covered_sites
            .iter()
            .map(|site| (site.insert_offset0, site.state))
            .collect();
        let mut sequence = template.sequence.clone();
        let mut events = Vec::new();
        for (offset, base) in sequence.iter_mut().enumerate() {
            let offset0 = offset as u64;
            let tx_pos0 = template.tx_start0 + offset0;
            if *base == model.primary_direction.from_base() {
                let state = explicit_states.get(&offset0).copied().unwrap_or_else(|| {
                    if rng.uniform_f64() < model.uniform_modified_fraction {
                        ModificationState::Modified
                    } else {
                        ModificationState::Unmodified
                    }
                });
                let (rate, converted_kind, retained_kind) = match state {
                    ModificationState::Modified => (
                        model.modified_leak_rate,
                        ConversionEventKind::LeakConverted,
                        ConversionEventKind::RetainedModified,
                    ),
                    ModificationState::Unmodified => (
                        model.primary_rate,
                        ConversionEventKind::Converted,
                        ConversionEventKind::Unconverted,
                    ),
                };
                let kind = if rng.uniform_f64() < rate {
                    *base = model.primary_direction.to_base();
                    converted_kind
                } else {
                    retained_kind
                };
                events.push(ConversionEvent {
                    insert_offset0: offset0,
                    tx_pos0,
                    direction: model.primary_direction,
                    kind,
                });
            } else if let Some(secondary) = model.secondary {
                if *base == secondary.direction.from_base() && rng.uniform_f64() < secondary.rate {
                    *base = secondary.direction.to_base();
                    events.push(ConversionEvent {
                        insert_offset0: offset0,
                        tx_pos0,
                        direction: secondary.direction,
                        kind: ConversionEventKind::SecondaryConverted,
                    });
                }
            }
        }
        Self {
            template,
            sequence,
            events,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn template(sequence: &[u8]) -> InsertTemplate {
        InsertTemplate {
            transcript_index: 0,
            transcript_id: "tx".into(),
            isoform_id: "mature".into(),
            tx_start0: 0,
            tx_end0: sequence.len() as u64,
            genomic_blocks: vec![],
            sequence: sequence.to_vec(),
            covered_sites: vec![],
        }
    }

    #[test]
    fn every_direction_uses_the_same_conversion_engine() {
        for direction in ConversionDirection::ALL {
            let mut rng = AlignmarkRng::new(1);
            let converted = ConvertedInsert::convert(
                template(&[direction.from_base()]),
                ConversionModel {
                    primary_direction: direction,
                    primary_rate: 1.0,
                    modified_leak_rate: 0.0,
                    uniform_modified_fraction: 0.0,
                    secondary: None,
                },
                &mut rng,
            );
            assert_eq!(converted.sequence, [direction.to_base()]);
            assert_eq!(converted.events[0].kind, ConversionEventKind::Converted);
        }
    }

    #[test]
    fn applies_primary_and_secondary_conversions() {
        let mut rng = AlignmarkRng::new(1);
        let converted = ConvertedInsert::convert(
            template(b"AC"),
            ConversionModel {
                primary_direction: ConversionDirection::A2G,
                primary_rate: 1.0,
                modified_leak_rate: 0.0,
                uniform_modified_fraction: 0.0,
                secondary: Some(SecondaryConversion {
                    direction: ConversionDirection::C2T,
                    rate: 1.0,
                }),
            },
            &mut rng,
        );
        assert_eq!(converted.sequence, b"GT");
        assert_eq!(
            converted.events[1].kind,
            ConversionEventKind::SecondaryConverted
        );
    }

    #[test]
    fn modified_sites_are_retained() {
        let mut template = template(b"AA");
        template.covered_sites.push(CoveredSiteTruth {
            tx_pos0: 0,
            insert_offset0: 0,
            state: ModificationState::Modified,
            site: ModificationSite {
                site_id: "chr1:1:+".into(),
                tx_pos0: 0,
                p_modified: 1.0,
            },
        });
        let mut rng = AlignmarkRng::new(2);
        let converted = ConvertedInsert::convert(
            template,
            ConversionModel {
                primary_direction: ConversionDirection::A2G,
                primary_rate: 1.0,
                modified_leak_rate: 0.0,
                uniform_modified_fraction: 0.0,
                secondary: None,
            },
            &mut rng,
        );
        assert_eq!(converted.sequence, b"AG");
        assert_eq!(
            converted.events[0].kind,
            ConversionEventKind::RetainedModified
        );
    }
}
