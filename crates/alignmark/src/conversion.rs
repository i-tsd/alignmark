use std::fmt;
use std::str::FromStr;

use anyhow::{bail, Result};
use serde::Serialize;

use crate::insert::SampledInsert;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum ConversionDirection {
    A2G,
    G2A,
    T2C,
    C2T,
    A2C,
    C2A,
    T2G,
    G2T,
    A2T,
    T2A,
    C2G,
    G2C,
}

impl ConversionDirection {
    pub const ALL: [Self; 12] = [
        Self::A2G,
        Self::G2A,
        Self::T2C,
        Self::C2T,
        Self::A2C,
        Self::C2A,
        Self::T2G,
        Self::G2T,
        Self::A2T,
        Self::T2A,
        Self::C2G,
        Self::G2C,
    ];

    pub fn from_base(self) -> u8 {
        self.to_string().as_bytes()[0]
    }

    pub fn to_base(self) -> u8 {
        self.to_string().as_bytes()[2]
    }

    pub fn label_lower(self) -> String {
        self.to_string().to_ascii_lowercase()
    }
}

impl fmt::Display for ConversionDirection {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let label = match self {
            Self::A2G => "A2G",
            Self::G2A => "G2A",
            Self::T2C => "T2C",
            Self::C2T => "C2T",
            Self::A2C => "A2C",
            Self::C2A => "C2A",
            Self::T2G => "T2G",
            Self::G2T => "G2T",
            Self::A2T => "A2T",
            Self::T2A => "T2A",
            Self::C2G => "C2G",
            Self::G2C => "G2C",
        };
        f.write_str(label)
    }
}

impl FromStr for ConversionDirection {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_uppercase().as_str() {
            "A2G" => Ok(Self::A2G),
            "G2A" => Ok(Self::G2A),
            "T2C" => Ok(Self::T2C),
            "C2T" => Ok(Self::C2T),
            "A2C" => Ok(Self::A2C),
            "C2A" => Ok(Self::C2A),
            "T2G" => Ok(Self::T2G),
            "G2T" => Ok(Self::G2T),
            "A2T" => Ok(Self::A2T),
            "T2A" => Ok(Self::T2A),
            "C2G" => Ok(Self::C2G),
            "G2C" => Ok(Self::G2C),
            other => bail!("unsupported conversion direction '{other}'"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ModificationSite {
    pub site_id: String,
    pub tx_pos0: u64,
    pub p_modified: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ModificationProfile {
    pub transcript_index: usize,
    pub sites: Vec<ModificationSite>,
}

#[derive(Debug, Clone, Copy)]
pub struct CoveredModificationSite<'a> {
    pub site: &'a ModificationSite,
    pub insert_offset0: u64,
}

impl ModificationProfile {
    pub fn new(transcript_index: usize, mut sites: Vec<ModificationSite>) -> Self {
        sites.sort_by_key(|site| site.tx_pos0);
        Self {
            transcript_index,
            sites,
        }
    }

    pub fn covered_sites<'a>(&'a self, insert: &SampledInsert) -> Vec<CoveredModificationSite<'a>> {
        let first = self
            .sites
            .partition_point(|site| site.tx_pos0 < insert.tx_start0);
        let last = self
            .sites
            .partition_point(|site| site.tx_pos0 < insert.tx_end0);
        self.sites[first..last]
            .iter()
            .map(|site| CoveredModificationSite {
                site,
                insert_offset0: site.tx_pos0 - insert.tx_start0,
            })
            .collect()
    }
}
