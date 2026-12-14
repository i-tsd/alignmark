use crate::cli::BuildPanelArgs;
use crate::output::create_bufwriter;
use alignmark::{LoadOptions, ReferenceTranscriptome, TranscriptModel};
use anyhow::{bail, Result};
use std::collections::HashSet;
use std::io::Write;

#[derive(Debug, Clone)]
struct Candidate {
    chrom: String,
    pos1: u64,
    strand: char,
    region: &'static str,
}

fn reservoir_offer(
    reservoir: &mut Vec<Candidate>,
    seen: &mut u64,
    capacity: usize,
    candidate: Candidate,
    rng: &mut alignmark::AlignmarkRng,
) {
    *seen += 1;
    if reservoir.len() < capacity {
        reservoir.push(candidate);
    } else {
        let index = rng.uniform_usize(*seen as usize);
        if index < capacity {
            reservoir[index] = candidate;
        }
    }
}

fn genomic_site(tx: &TranscriptModel, tx_pos0: u64) -> Option<(String, u64, char)> {
    let block = tx
        .exons
        .iter()
        .find(|block| block.tx_start0 <= tx_pos0 && tx_pos0 < block.tx_end0)?;
    let offset = tx_pos0 - block.tx_start0;
    let pos1 = if block.strand.as_char() == '+' {
        block.genome_start1 + offset
    } else {
        block.genome_end1 - offset
    };
    Some((block.chrom.clone(), pos1, block.strand.as_char()))
}

pub(crate) fn build_panel(args: BuildPanelArgs) -> Result<()> {
    let insert_len = args.target_insert_len.unwrap_or(args.read_len as u64);
    let txome = ReferenceTranscriptome::load(
        &args.genome,
        &args.annotation,
        LoadOptions {
            min_len: args.min_len.max(insert_len),
            max_transcripts: args.max_transcripts,
            ..LoadOptions::default()
        },
    )?;
    let quota = args.num_sites.div_ceil(3);
    let mut rng = alignmark::AlignmarkRng::new(args.seed);
    let mut internal = Vec::new();
    let mut splice = Vec::new();
    let mut terminal = Vec::new();
    let mut fallback = Vec::new();
    let (mut n_internal, mut n_splice, mut n_terminal, mut n_fallback) = (0, 0, 0, 0);

    for tx in &txome.transcripts {
        let boundaries = tx
            .exons
            .iter()
            .flat_map(|exon| [exon.tx_start0, exon.tx_end0])
            .filter(|pos| *pos > 0 && *pos < tx.spliced_len)
            .collect::<Vec<_>>();
        for (position, &base) in tx.sequence().iter().enumerate() {
            if base != args.conversion.from_base() {
                continue;
            }
            let tx_pos0 = position as u64;
            if !site_targetable(tx.spliced_len, tx_pos0, args.read_len, insert_len) {
                continue;
            }
            let Some((chrom, pos1, strand)) = genomic_site(tx, tx_pos0) else {
                continue;
            };
            let near_splice = boundaries
                .iter()
                .any(|boundary| boundary.abs_diff(tx_pos0) <= 10);
            let region = if tx.spliced_len - tx_pos0 <= args.read_len as u64 {
                "terminal"
            } else if near_splice {
                "splice_near"
            } else {
                "exon_internal"
            };
            let candidate = Candidate {
                chrom,
                pos1,
                strand,
                region,
            };
            reservoir_offer(
                &mut fallback,
                &mut n_fallback,
                args.num_sites * 2,
                candidate.clone(),
                &mut rng,
            );
            let (reservoir, seen) = match region {
                "terminal" => (&mut terminal, &mut n_terminal),
                "splice_near" => (&mut splice, &mut n_splice),
                _ => (&mut internal, &mut n_internal),
            };
            reservoir_offer(reservoir, seen, quota, candidate, &mut rng);
        }
    }

    let mut selected = [internal, splice, terminal].concat();
    let mut seen = HashSet::new();
    selected.retain(|site| seen.insert((site.chrom.clone(), site.pos1, site.strand)));
    for site in fallback {
        if selected.len() == args.num_sites {
            break;
        }
        if seen.insert((site.chrom.clone(), site.pos1, site.strand)) {
            selected.push(site);
        }
    }
    selected.truncate(args.num_sites);
    if selected.len() < args.num_sites {
        bail!("only {} targetable sites were available", selected.len());
    }
    selected.sort_by(|a, b| {
        (a.region, a.chrom.as_str(), a.pos1, a.strand).cmp(&(
            b.region,
            b.chrom.as_str(),
            b.pos1,
            b.strand,
        ))
    });
    let mut writer = create_bufwriter(&args.output)?;
    writeln!(writer, "chrom\tpos1\tstrand\tp_modified\tregion")?;
    for site in selected {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            site.chrom, site.pos1, site.strand, args.p_modified, site.region
        )?;
    }
    writer.flush()?;
    Ok(())
}

fn site_targetable(spliced_len: u64, pos0: u64, read_len: usize, insert_len: u64) -> bool {
    if spliced_len < insert_len {
        return false;
    }
    let lower = pos0.saturating_add(1).saturating_sub(read_len as u64);
    let upper = pos0.min(spliced_len - insert_len);
    lower <= upper
}
