use std::io::Write;

use anyhow::Result;
use serde::Serialize;

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct FastqRecord {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

impl FastqRecord {
    pub fn new(name: impl Into<String>, seq: Vec<u8>, qual: Vec<u8>) -> Self {
        Self {
            name: name.into(),
            seq,
            qual,
        }
    }

    pub fn write_to(&self, writer: &mut impl Write) -> Result<()> {
        writer.write_all(b"@")?;
        writer.write_all(self.name.as_bytes())?;
        writer.write_all(b"\n")?;
        writer.write_all(&self.seq)?;
        writer.write_all(b"\n+\n")?;
        writer.write_all(&self.qual)?;
        writer.write_all(b"\n")?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn writes_fastq_record() -> Result<()> {
        let rec = FastqRecord::new("r1", b"AC".to_vec(), b"II".to_vec());
        let mut out = Vec::new();
        rec.write_to(&mut out)?;
        assert_eq!(String::from_utf8(out)?, "@r1\nAC\n+\nII\n");
        Ok(())
    }
}
