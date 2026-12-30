//! Reads files and pictures, from bytes already in memory.

use thiserror::Error;

#[derive(Debug, Error, PartialEq, Eq)]
pub enum InputError {
    #[error("the file is gzip-compressed; unpack it first (gunzip)")]
    Gzip,
    #[error("not an MNIST image file (IDX3) or a PGM picture")]
    NotAPicture,
    #[error("not an MNIST label file (IDX1)")]
    NotLabels,
    #[error("the file is shorter than its header says")]
    TooShort,
}

/// Grey pictures of one size, 0 to 255 per pixel, row by row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pictures {
    pub width: usize,
    pub height: usize,
    pixels: Vec<u8>,
}

impl Pictures {
    /// Read an MNIST image file (IDX3) or one PGM picture (P2 or P5).
    pub fn parse(bytes: &[u8]) -> Result<Self, InputError> {
        match bytes {
            [0x1F, 0x8B, ..] => Err(InputError::Gzip),
            [0, 0, 8, 3, rest @ ..] => {
                let mut size = [0usize; 3];
                for (i, s) in size.iter_mut().enumerate() {
                    *s = be32(rest, i * 4)?;
                }
                let [count, height, width] = size;
                let need = count
                    .checked_mul(height)
                    .and_then(|n| n.checked_mul(width))
                    .ok_or(InputError::NotAPicture)?;
                let pixels = rest[12..].get(..need).ok_or(InputError::TooShort)?;
                if width * height == 0 {
                    return Err(InputError::NotAPicture);
                }
                Ok(Self {
                    width,
                    height,
                    pixels: pixels.to_vec(),
                })
            }
            [b'P', kind @ (b'2' | b'5'), rest @ ..] => parse_pgm(rest, *kind == b'5'),
            _ => Err(InputError::NotAPicture),
        }
    }

    pub fn count(&self) -> usize {
        self.pixels.len() / (self.width * self.height)
    }

    pub fn get(&self, index: usize) -> Option<&[u8]> {
        self.pixels
            .chunks_exact(self.width * self.height)
            .nth(index)
    }
}

fn be32(bytes: &[u8], at: usize) -> Result<usize, InputError> {
    let b = bytes.get(at..at + 4).ok_or(InputError::TooShort)?;
    Ok(b.iter().fold(0, |v, &x| v << 8 | usize::from(x)))
}

fn parse_pgm(bytes: &[u8], raw: bool) -> Result<Pictures, InputError> {
    let mut at = 0;
    let mut number = || -> Result<usize, InputError> {
        loop {
            match bytes.get(at) {
                Some(b'#') => {
                    while bytes.get(at).is_some_and(|&c| c != b'\n') {
                        at += 1;
                    }
                }
                Some(c) if c.is_ascii_whitespace() => at += 1,
                Some(c) if c.is_ascii_digit() => break,
                Some(_) => return Err(InputError::NotAPicture),
                None => return Err(InputError::TooShort),
            }
        }
        let mut v = 0usize;
        while let Some(c) = bytes.get(at).filter(|c| c.is_ascii_digit()) {
            v = v.saturating_mul(10).saturating_add(usize::from(c - b'0'));
            at += 1;
        }
        Ok(v)
    };
    let (width, height, max) = (number()?, number()?, number()?);
    if !(1..=4096).contains(&width) || !(1..=4096).contains(&height) || !(1..=255).contains(&max) {
        return Err(InputError::NotAPicture);
    }
    let need = width * height;
    let values: Vec<usize> = if raw {
        let pixels = bytes.get(at + 1..).and_then(|b| b.get(..need));
        let pixels = pixels.ok_or(InputError::TooShort)?;
        pixels.iter().map(|&p| usize::from(p)).collect()
    } else {
        (0..need).map(|_| number()).collect::<Result<_, _>>()?
    };
    Ok(Pictures {
        width,
        height,
        pixels: values
            .into_iter()
            .map(|v| (v.min(max) * 255 / max) as u8)
            .collect(),
    })
}

/// Read an MNIST label file (IDX1).
pub fn parse_labels(bytes: &[u8]) -> Result<Vec<u8>, InputError> {
    match bytes {
        [0x1F, 0x8B, ..] => Err(InputError::Gzip),
        [0, 0, 8, 1, rest @ ..] => {
            let count = be32(rest, 0)?;
            let labels = rest[4..].get(..count).ok_or(InputError::TooShort)?;
            Ok(labels.to_vec())
        }
        _ => Err(InputError::NotLabels),
    }
}

/// Shrink a 28x28 picture to the 8x8 input of the 28-cell trial network:
/// the middle 24x24 pixels, each 3x3 square averaged, times 1.2, on a scale of
/// 0 to 16. This step runs OUTSIDE the strand and only that network needs it.
pub fn shrink_for_trial(pixels: &[u8]) -> Option<Vec<u16>> {
    if pixels.len() != 28 * 28 {
        return None;
    }
    let cell = |i: usize| {
        let (y, x) = (2 + i / 8 * 3, 2 + i % 8 * 3);
        let sum: u32 = (0..9)
            .map(|k| u32::from(pixels[(y + k / 3) * 28 + x + k % 3]))
            .sum();
        ((sum * 384 + 22_950) / 45_900).min(16) as u16
    };
    Some((0..64).map(cell).collect())
}

/// Split the text of a reads file into reads. Accepts FASTA, FASTQ, or one
/// read per line.
pub fn split_reads(text: &str) -> Vec<String> {
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    let mut reads: Vec<String> = Vec::new();
    let mut fasta = false;
    while let Some(line) = lines.next() {
        if line.starts_with('>') {
            fasta = true;
            reads.push(String::new());
        } else if line.starts_with('@') {
            reads.extend(lines.next().map(str::to_string));
            // The "+" line and the quality line.
            lines.next();
            lines.next();
        } else if fasta {
            if let Some(last) = reads.last_mut() {
                last.push_str(line);
            }
        } else {
            reads.push(line.to_string());
        }
    }
    reads.retain(|r| !r.is_empty());
    reads
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn idx_pictures_and_labels() {
        let mut f = vec![0, 0, 8, 3, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 3];
        f.extend([1, 2, 3, 4, 5, 6]);
        let p = Pictures::parse(&f).unwrap();
        assert_eq!((p.width, p.height, p.count()), (3, 1, 2));
        assert_eq!(p.get(1), Some(&[4, 5, 6][..]));
        assert_eq!(p.get(2), None);
        f.pop();
        assert_eq!(Pictures::parse(&f), Err(InputError::TooShort));
        assert_eq!(
            parse_labels(&[0, 0, 8, 1, 0, 0, 0, 2, 7, 1]),
            Ok(vec![7, 1])
        );
        assert_eq!(parse_labels(&[0, 0, 8, 1, 0]), Err(InputError::TooShort));
        assert_eq!(Pictures::parse(&[0x1F, 0x8B, 8]), Err(InputError::Gzip));
    }

    #[test]
    fn hostile_pictures_are_refused() {
        let huge = [
            0, 0, 8, 3, 255, 255, 255, 255, 255, 255, 255, 255, 9, 9, 9, 9,
        ];
        assert!(Pictures::parse(&huge).is_err());
        let flat = [0, 0, 8, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0];
        assert!(Pictures::parse(&flat).is_err());
        assert!(Pictures::parse(b"P5 2 2 255").is_err());
        assert!(Pictures::parse(b"P2 99999999999999999999999 2 255 1").is_err());
        assert!(Pictures::parse(b"").is_err());
    }

    #[test]
    fn pgm_text_and_raw() {
        let a = Pictures::parse(b"P2\n# note\n2 2\n15\n0 15 5 1\n").unwrap();
        assert_eq!(a.get(0), Some(&[0, 255, 85, 17][..]));
        let b = Pictures::parse(b"P5 2 2 255\n\x00\xff\x55\x11").unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn reads_files() {
        let two = vec!["ACGT".to_string(), "GG".to_string()];
        assert_eq!(split_reads("ACGT\n\nGG\n"), two);
        assert_eq!(split_reads(">a\nAC\nGT\n>b\nGG\n"), two);
        assert_eq!(split_reads("@a\nACGT\n+\n!!!!\n@b\nGG\n+\n@@\n"), two);
    }
}
