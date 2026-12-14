use crate::cli::LabelingChannel;
use alignmark::{AlignmarkRng, ConversionMode, ConversionOutputPlan};
use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub(super) struct Labeling {
    states: BTreeMap<(String, String), (f64, [u64; 2])>,
    rng: AlignmarkRng,
}

impl Labeling {
    pub(super) fn load(path: &Path, seed: u64) -> Result<Self> {
        let mut states = BTreeMap::new();
        for line in BufReader::new(File::open(path)?).lines().skip(1) {
            let line = line?;
            let mut fields = line.split('\t');
            let transcript = fields.next().context("missing transcript_id")?;
            let isoform = fields.next().context("missing isoform_id")?;
            let fraction = fields.next().context("missing labeled_fraction")?.parse()?;
            states.insert(
                (transcript.to_owned(), isoform.to_owned()),
                (fraction, [0; 2]),
            );
        }
        Ok(Self {
            states,
            rng: AlignmarkRng::new(seed ^ 0x534c_414d_6c61_6265),
        })
    }

    pub(super) fn sample(&mut self, transcript: &str, isoform: &str) -> Result<bool> {
        let (fraction, counts) = self
            .states
            .get_mut(&(transcript.to_owned(), isoform.to_owned()))
            .with_context(|| format!("missing labeling row for {transcript}/{isoform}"))?;
        let labeled = self.rng.uniform_f64() < *fraction;
        counts[usize::from(labeled)] += 1;
        Ok(labeled)
    }

    pub(super) fn write_summary(&self, path: &Path) -> Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        writeln!(
            writer,
            "transcript_id\tisoform_id\tlabeled_fraction\tunlabeled_molecules\tlabeled_molecules"
        )?;
        for ((transcript, isoform), (fraction, counts)) in &self.states {
            writeln!(
                writer,
                "{transcript}\t{isoform}\t{fraction}\t{}\t{}",
                counts[0], counts[1]
            )?;
        }
        writer.flush()?;
        Ok(())
    }
}

pub(super) fn unlabeled_plans(
    plans: &[ConversionOutputPlan],
    channel: LabelingChannel,
) -> Vec<ConversionOutputPlan> {
    let mut plans = plans.to_vec();
    for plan in &mut plans {
        if let ConversionMode::Directional { model } = &mut plan.conversion {
            match channel {
                LabelingChannel::Primary => {
                    model.primary_rate = 0.0;
                    model.modified_leak_rate = 0.0;
                }
                LabelingChannel::Secondary => {
                    if let Some(secondary) = &mut model.secondary {
                        secondary.rate = 0.0;
                    }
                }
            }
        }
    }
    plans
}
