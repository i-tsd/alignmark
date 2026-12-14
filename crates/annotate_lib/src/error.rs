use anyhow::{anyhow, Result};

pub const MAX_SEQ_LEN: usize = 100_000;

pub fn ensure_seq_len(seq_len: usize) -> Result<()> {
    if seq_len > MAX_SEQ_LEN {
        return Err(anyhow!(
            "requested sequence length {} exceeds hard limit {}",
            seq_len,
            MAX_SEQ_LEN
        ));
    }
    Ok(())
}
