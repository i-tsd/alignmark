use alignmark::{ModificationState, SiteCatalog};
use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Debug, Clone, Default)]
pub struct SiteTruthCounts {
    pub molecule_count: u64,
    pub modified_count: u64,
}

#[derive(Debug)]
pub struct SiteTruthAccumulator {
    counts: BTreeMap<String, SiteTruthCounts>,
}

impl SiteTruthAccumulator {
    pub fn new(catalog: &SiteCatalog) -> Self {
        Self {
            counts: catalog
                .sites
                .iter()
                .map(|site| (site.site_id.clone(), SiteTruthCounts::default()))
                .collect(),
        }
    }

    pub fn observe_molecule(&mut self, covered_sites: &[alignmark::CoveredSiteTruth]) {
        for covered in covered_sites {
            let counts = self.counts.get_mut(covered.site_id()).unwrap();
            counts.molecule_count += 1;
            if covered.state == ModificationState::Modified {
                counts.modified_count += 1;
            }
        }
    }

    fn counts(&self, site_id: &str) -> &SiteTruthCounts {
        &self.counts[site_id]
    }
}

pub fn write_catalog(
    path: impl AsRef<Path>,
    catalog: &SiteCatalog,
    conversion_rate: f64,
    leak_rate: f64,
) -> Result<()> {
    let path = path.as_ref();
    let mut writer =
        BufWriter::new(File::create(path).with_context(|| format!("create {}", path.display()))?);
    writeln!(
        writer,
        "site_id\tchrom\tpos1\tstrand\tp_modified\texpected_unconverted\tregion\tconversion"
    )?;
    for site in &catalog.sites {
        let expected =
            site.p_modified * (1.0 - leak_rate) + (1.0 - site.p_modified) * (1.0 - conversion_rate);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            site.site_id,
            site.chrom,
            site.pos1,
            site.strand,
            site.p_modified,
            expected,
            site.region,
            catalog.direction
        )?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_origins(path: impl AsRef<Path>, catalog: &SiteCatalog) -> Result<()> {
    let path = path.as_ref();
    let mut writer =
        BufWriter::new(File::create(path).with_context(|| format!("create {}", path.display()))?);
    writeln!(writer, "site_id\ttranscript_id\tisoform_id\ttx_pos0")?;
    for origin in &catalog.origins {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}",
            origin.site_id, origin.transcript_id, origin.isoform_id, origin.tx_pos0
        )?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_site_summary(
    path: impl AsRef<Path>,
    catalog: &SiteCatalog,
    accumulator: &SiteTruthAccumulator,
) -> Result<()> {
    let path = path.as_ref();
    let mut writer =
        BufWriter::new(File::create(path).with_context(|| format!("create {}", path.display()))?);
    writeln!(
        writer,
        "site_id\tp_modified\tmolecule_count\tmodified_count\tsampled_modified_fraction"
    )?;
    for site in &catalog.sites {
        let counts = accumulator.counts(&site.site_id);
        let sampled = if counts.molecule_count == 0 {
            "NA".to_string()
        } else {
            (counts.modified_count as f64 / counts.molecule_count as f64).to_string()
        };
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            site.site_id, site.p_modified, counts.molecule_count, counts.modified_count, sampled
        )?;
    }
    writer.flush()?;
    Ok(())
}
