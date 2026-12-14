use std::collections::{BTreeSet, HashMap};

use serde::Serialize;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ContigStyle {
    Keep,
    Ucsc,
    Araport,
}

pub fn to_contig_style(raw: &str, style: ContigStyle) -> String {
    match style {
        ContigStyle::Keep => raw.trim().to_string(),
        ContigStyle::Ucsc => to_ucsc_style(raw),
        ContigStyle::Araport => to_araport_style(raw),
    }
}

pub fn to_araport_style(raw: &str) -> String {
    let raw_trim = raw.trim();
    if raw_trim.is_empty() {
        return String::new();
    }
    let upper = raw_trim.to_ascii_uppercase();
    if let Some(rest) = upper.strip_prefix("CHR") {
        if let Some(chrom) = canonical_arabidopsis_alias(rest) {
            return canonical_to_araport(chrom);
        }
    }
    if let Some(chrom) = canonical_arabidopsis_alias(&upper) {
        return canonical_to_araport(chrom);
    }
    raw_trim.to_string()
}

fn canonical_to_araport(chrom: CanonicalChrom) -> String {
    match chrom {
        CanonicalChrom::Num(n) => format!("Chr{}", n),
        CanonicalChrom::Mito => "ChrM".to_string(),
        CanonicalChrom::Chloro => "ChrC".to_string(),
        CanonicalChrom::X => "ChrX".to_string(),
        CanonicalChrom::Y => "ChrY".to_string(),
    }
}

#[derive(Clone, Default)]
pub struct ChromAliasResolver {
    alias_to_gtf: HashMap<String, String>,
}

impl std::fmt::Debug for ChromAliasResolver {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut keys: Vec<&String> = self.alias_to_gtf.keys().collect();
        keys.sort();
        f.debug_struct("ChromAliasResolver")
            .field("alias_keys", &keys)
            .finish()
    }
}

impl ChromAliasResolver {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn register_gtf_seqname(&mut self, raw: &str) {
        let aliases = common_contig_aliases(raw);
        for alias in aliases {
            self.alias_to_gtf
                .entry(alias)
                .or_insert_with(|| raw.to_string());
        }
        self.alias_to_gtf
            .entry(raw.to_string())
            .or_insert_with(|| raw.to_string());
    }

    pub fn resolve<'a>(&'a self, query: &str) -> Option<&'a str> {
        self.alias_to_gtf
            .get(query)
            .map(|s| s.as_str())
            .or_else(|| {
                let aliases = common_contig_aliases(query);
                aliases
                    .into_iter()
                    .find_map(|alias| self.alias_to_gtf.get(&alias).map(|s| s.as_str()))
            })
    }
}

pub fn to_ucsc_style(raw: &str) -> String {
    let raw_trim = raw.trim();
    if raw_trim.is_empty() {
        return String::new();
    }
    let upper = raw_trim.to_ascii_uppercase();
    if let Some(base) = upper.strip_prefix("CHR") {
        return format!("chr{}", normalize_ucsc_base(base));
    }
    if let Some(norm) = canonical_chrom_alias(&upper) {
        return canonical_to_ucsc(norm);
    }
    if let Some(norm) = refseq_to_canonical(&upper) {
        return canonical_to_ucsc(norm);
    }
    raw_trim.to_string()
}

fn normalize_ucsc_base(base: &str) -> String {
    match base {
        "MT" | "M" => "M".to_string(),
        _ => base.to_string(),
    }
}

fn canonical_to_ucsc(chrom: CanonicalChrom) -> String {
    match chrom {
        CanonicalChrom::Num(n) => format!("chr{}", n),
        CanonicalChrom::X => "chrX".to_string(),
        CanonicalChrom::Y => "chrY".to_string(),
        CanonicalChrom::Mito => "chrM".to_string(),
        CanonicalChrom::Chloro => "chrC".to_string(),
    }
}

pub fn common_contig_aliases(raw: &str) -> Vec<String> {
    let mut set = BTreeSet::new();
    let raw_trim = raw.trim();
    if raw_trim.is_empty() {
        return Vec::new();
    }

    set.insert(raw_trim.to_string());

    let upper = raw_trim.to_ascii_uppercase();
    if let Some(base) = upper.strip_prefix("CHR") {
        if !base.is_empty() {
            set.insert(base.to_string());
            if let Some(norm) = canonical_chrom_alias(base) {
                add_canonical_aliases(&mut set, norm);
            }
        }
    } else if let Some(norm) = canonical_chrom_alias(&upper) {
        add_canonical_aliases(&mut set, norm);
    }

    if let Some(base) = accession_without_version(raw_trim) {
        set.insert(base.to_string());
        if let Some(norm) = refseq_to_canonical(base) {
            add_canonical_aliases(&mut set, norm);
        }
    } else if let Some(norm) = refseq_to_canonical(&upper) {
        add_canonical_aliases(&mut set, norm);
    }

    set.into_iter().collect()
}

#[derive(Clone, Copy)]
enum CanonicalChrom {
    Num(u8),
    X,
    Y,
    Mito,
    Chloro,
}

fn canonical_chrom_alias(s: &str) -> Option<CanonicalChrom> {
    match s {
        "X" => Some(CanonicalChrom::X),
        "Y" => Some(CanonicalChrom::Y),
        "M" | "MT" | "CHRM" | "CHRMT" => Some(CanonicalChrom::Mito),
        "C" | "PT" | "CHRC" | "CHRPT" | "CHRCP" => Some(CanonicalChrom::Chloro),
        _ => s
            .parse::<u8>()
            .ok()
            .filter(|n| (1..=22).contains(n))
            .map(CanonicalChrom::Num),
    }
}

fn canonical_arabidopsis_alias(s: &str) -> Option<CanonicalChrom> {
    match s {
        "M" | "MT" | "CHRM" | "MTDNA" => Some(CanonicalChrom::Mito),
        "C" | "PT" | "CHRC" | "CP" | "CHLOROPLAST" => Some(CanonicalChrom::Chloro),
        _ => canonical_chrom_alias(s),
    }
}

fn accession_without_version(s: &str) -> Option<&str> {
    if s.starts_with("NC_") {
        Some(s.split('.').next().unwrap_or(s))
    } else {
        None
    }
}

fn refseq_to_canonical(s: &str) -> Option<CanonicalChrom> {
    let base = accession_without_version(s).unwrap_or(s);
    match base {
        // Human primary chromosomes
        "NC_012920" => Some(CanonicalChrom::Mito),
        "NC_000023" => Some(CanonicalChrom::X),
        "NC_000024" => Some(CanonicalChrom::Y),
        // Mouse primary chromosomes (GRCm38/GRCm39 family)
        "NC_005089" => Some(CanonicalChrom::Mito),
        "NC_000086" => Some(CanonicalChrom::X),
        "NC_000087" => Some(CanonicalChrom::Y),
        _ => {
            if let Some(n) = base
                .strip_prefix("NC_0000")
                .and_then(|rest| rest.parse::<u8>().ok())
                .filter(|n| (1..=22).contains(n))
            {
                return Some(CanonicalChrom::Num(n));
            }
            if let Some(n) = base
                .strip_prefix("NC_0000")
                .and_then(|rest| rest.parse::<u16>().ok())
            {
                if (67..=85).contains(&n) {
                    return Some(CanonicalChrom::Num((n - 66) as u8));
                }
            }
            None
        }
    }
}

fn add_canonical_aliases(set: &mut BTreeSet<String>, chrom: CanonicalChrom) {
    match chrom {
        CanonicalChrom::Num(n) => {
            set.insert(n.to_string());
            set.insert(format!("chr{}", n));
            set.insert(format!("NC_{:06}", n));
            set.insert(format!("NC_{:06}.{}", n, 1));
            set.insert(format!("NC_{:06}.{}", n, 10));
            set.insert(format!("NC_{:06}.{}", n, 14));
        }
        CanonicalChrom::X => {
            set.insert("X".to_string());
            set.insert("chrX".to_string());
            set.insert("NC_000023".to_string());
            set.insert("NC_000023.11".to_string());
            set.insert("NC_000086".to_string());
            set.insert("NC_000086.8".to_string());
        }
        CanonicalChrom::Y => {
            set.insert("Y".to_string());
            set.insert("chrY".to_string());
            set.insert("NC_000024".to_string());
            set.insert("NC_000024.10".to_string());
            set.insert("NC_000087".to_string());
            set.insert("NC_000087.8".to_string());
        }
        CanonicalChrom::Mito => {
            set.insert("M".to_string());
            set.insert("MT".to_string());
            set.insert("chrM".to_string());
            set.insert("chrMT".to_string());
            set.insert("NC_012920".to_string());
            set.insert("NC_012920.1".to_string());
            set.insert("NC_005089".to_string());
            set.insert("NC_005089.1".to_string());
            set.insert("ChrM".to_string());
        }
        CanonicalChrom::Chloro => {
            set.insert("C".to_string());
            set.insert("PT".to_string());
            set.insert("chrC".to_string());
            set.insert("chrPT".to_string());
            set.insert("ChrC".to_string());
        }
    }
}
