use crate::types::Strand;

pub fn normalize_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'U' => b'T',
        x => x,
    }
}

pub fn complement_base(b: u8) -> u8 {
    match normalize_base(b) {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'N' => b'N',
        _ => b'N',
    }
}

pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

pub fn orient_base(base: u8, strand: Strand) -> u8 {
    match strand {
        Strand::Plus => normalize_base(base),
        Strand::Minus => complement_base(base),
    }
}

pub fn orient_seq(seq: &[u8], strand: Strand) -> Vec<u8> {
    match strand {
        Strand::Plus => seq.iter().map(|&b| normalize_base(b)).collect(),
        Strand::Minus => reverse_complement(seq),
    }
}

pub fn display_seq(seq: &[u8], rna: bool) -> String {
    let mut out = String::with_capacity(seq.len());
    for &b in seq {
        let x = normalize_base(b);
        if rna && x == b'T' {
            out.push('U');
        } else {
            out.push(char::from(x));
        }
    }
    out
}

pub fn display_base(b: u8, rna: bool) -> char {
    let x = normalize_base(b);
    if rna && x == b'T' {
        'U'
    } else {
        char::from(x)
    }
}
