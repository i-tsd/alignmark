use anyhow::{anyhow, Context, Result};
use rust_htslib::faidx;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use crate::chrom_alias::ChromAliasResolver;
use crate::strand::normalize_base;

#[derive(Clone, Debug, serde::Serialize)]
pub struct FastaIndexSummary {
    pub path: String,
    pub contigs: Vec<String>,
    pub contig_lengths: HashMap<String, usize>,
}

pub fn read_fasta_index_summary<P: AsRef<Path>>(path: P) -> Result<FastaIndexSummary> {
    let path_ref = path.as_ref();
    let contig_lengths = read_fai_lengths(path_ref)?;
    let mut contigs: Vec<String> = contig_lengths.keys().cloned().collect();
    contigs.sort();
    Ok(FastaIndexSummary {
        path: path_ref.display().to_string(),
        contigs,
        contig_lengths,
    })
}

pub struct GenomeReader {
    reader: faidx::Reader,
    contig_lengths: HashMap<String, usize>,
    chrom_alias: ChromAliasResolver,
}

impl GenomeReader {
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path_ref = path.as_ref();
        let reader = faidx::Reader::from_path(path_ref)
            .with_context(|| format!("failed to open fasta via faidx: {}", path_ref.display()))?;
        let contig_lengths = read_fai_lengths(path_ref)?;
        let mut chrom_alias = ChromAliasResolver::new();
        for name in contig_lengths.keys() {
            chrom_alias.register_gtf_seqname(name);
        }
        Ok(Self {
            reader,
            contig_lengths,
            chrom_alias,
        })
    }

    pub fn resolve_chrom<'a>(&'a self, chrom: &'a str) -> Option<&'a str> {
        if self.contig_lengths.contains_key(chrom) {
            Some(chrom)
        } else {
            self.chrom_alias.resolve(chrom)
        }
    }

    pub fn contig_len(&self, chrom: &str) -> Option<usize> {
        let resolved = self.resolve_chrom(chrom)?;
        self.contig_lengths.get(resolved).copied()
    }

    pub fn fetch_seq(&self, chrom: &str, start0: usize, end0: usize) -> Result<Vec<u8>> {
        let resolved = self
            .resolve_chrom(chrom)
            .ok_or_else(|| anyhow!("chromosome/contig not found in fasta index: {}", chrom))?;
        let s = self
            .reader
            .fetch_seq_string(resolved, start0, end0)
            .with_context(|| {
                format!(
                    "faidx fetch failed: {} (resolved from {}):{}-{}",
                    resolved,
                    chrom,
                    start0 + 1,
                    end0 + 1
                )
            })?;
        Ok(s.as_bytes().iter().map(|&b| normalize_base(b)).collect())
    }
}

fn fai_path_from_fasta(path: &Path) -> PathBuf {
    if path.extension().and_then(|s| s.to_str()) == Some("fai") {
        path.to_path_buf()
    } else {
        PathBuf::from(format!("{}.fai", path.display()))
    }
}

fn read_fai_lengths(path: &Path) -> Result<HashMap<String, usize>> {
    let fai_path = fai_path_from_fasta(path);
    let txt = fs::read_to_string(&fai_path).with_context(|| {
        format!(
            "failed to read FASTA index {} for {}",
            fai_path.display(),
            path.display()
        )
    })?;
    let mut out = HashMap::new();
    for (ln, line) in txt.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let mut it = line.split('\t');
        let name = it
            .next()
            .ok_or_else(|| anyhow!("bad .fai format at line {}", ln + 1))?
            .to_string();
        let len_s = it
            .next()
            .ok_or_else(|| anyhow!("bad .fai format at line {}", ln + 1))?;
        let len = len_s
            .parse::<usize>()
            .with_context(|| format!("bad contig length in .fai at line {}", ln + 1))?;
        out.insert(name, len);
    }
    Ok(out)
}
