//! `.hx` source and a weights file to a dense strand (format v0.3).

use crate::emitter::{loader_prologue, AssembleError};
use crate::parser::parse;
use crate::resolver::resolve;
use helix_dense::{write_strand, DenseProgram, DenseStrand, WriteError, WriteOptions};
use helix_dense::{MAX_MEMORY_WORDS, MIN_MEMORY_WORDS};
use thiserror::Error;

#[derive(Debug, Error)]
pub enum DenseError {
    #[error(transparent)]
    Assemble(#[from] AssembleError),
    #[error(transparent)]
    Write(#[from] WriteError),
    #[error("weights file, line {line}: {msg}")]
    Weights { line: usize, msg: String },
    #[error("the source has a .data section and a weights file was given too; use one")]
    TwoDataSections,
}

/// The contents of a weights file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Weights {
    /// Bits per value.
    pub bits: u8,
    /// Address of the first value.
    pub base: u16,
    /// Memory size in words, if the file gives one.
    pub memory_words: Option<usize>,
    pub values: Vec<i16>,
}

/// Read a weights file: lines `bits N`, `base N` and (optional) `memory N`,
/// and signed whole numbers separated by blanks or commas. `#` starts a
/// comment. Without a `bits` line the smallest width that fits is used.
pub fn parse_weights(text: &str) -> Result<Weights, DenseError> {
    let (mut bits, mut base, mut memory_words) = (None, 0, None);
    let mut values: Vec<i16> = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let bad = |msg: String| DenseError::Weights { line: i + 1, msg };
        let line = line.split('#').next().unwrap_or("");
        let mut words = line
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|w| !w.is_empty())
            .peekable();
        let Some(first) = words.peek().copied() else {
            continue;
        };
        if first.starts_with(|c: char| c.is_ascii_alphabetic()) {
            words.next();
            let value = words.next().unwrap_or("");
            let n: usize = value
                .parse()
                .map_err(|_| bad(format!("'{first}' needs a number, not '{value}'")))?;
            let out_of_range = || bad(format!("{n} is out of range for '{first}'"));
            match first {
                "bits" => bits = Some(u8::try_from(n).map_err(|_| out_of_range())?),
                "base" => base = u16::try_from(n).map_err(|_| out_of_range())?,
                "memory" => memory_words = Some(n),
                _ => return Err(bad(format!("unknown setting '{first}'"))),
            }
            if let Some(extra) = words.next() {
                return Err(bad(format!("unexpected '{extra}'")));
            }
            continue;
        }
        for w in words {
            let v = w.parse().map_err(|_| bad(format!("invalid value '{w}'")))?;
            values.push(v);
        }
    }
    let widest = values.iter().map(|&v| 17 - (v ^ v >> 15).leading_zeros());
    Ok(Weights {
        bits: bits.unwrap_or_else(|| widest.max().unwrap_or(1) as u8),
        base,
        memory_words,
        values,
    })
}

/// Assemble `source`, add the data, and write the strand. Without weights, a
/// `.data` section is stored as 16-bit values from address 0.
pub fn assemble_dense(
    source: &str,
    weights: Option<&Weights>,
    options: &WriteOptions,
) -> Result<(DenseProgram, DenseStrand), DenseError> {
    let program =
        resolve(&parse(source).map_err(AssembleError::from)?).map_err(AssembleError::from)?;
    // Only a jump to the entry point is needed; the data travels as data.
    let mut instructions = loader_prologue(&[], program.entry)?;
    instructions.extend(&program.instructions);
    let asked = usize::from(program.memory_words)
        .next_power_of_two()
        .clamp(MIN_MEMORY_WORDS, MAX_MEMORY_WORDS);
    let dense = match weights {
        Some(_) if !program.data.is_empty() => return Err(DenseError::TwoDataSections),
        Some(w) => DenseProgram {
            instructions,
            data: w.values.clone(),
            bits: w.bits,
            base: w.base,
            memory_words: w.memory_words.unwrap_or(asked),
        },
        None => DenseProgram {
            instructions,
            data: program.data.iter().map(|&v| v as i16).collect(),
            bits: 16,
            base: 0,
            memory_words: asked,
        },
    };
    let strand = write_strand(&dense, options)?;
    Ok((dense, strand))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weights_file() {
        let w =
            parse_weights("# net\nbits 4\nbase 102\nmemory 4096\n1 -8, 7\n\n0 # end\n").unwrap();
        assert_eq!((w.bits, w.base, w.memory_words), (4, 102, Some(4096)));
        assert_eq!(w.values, [1, -8, 7, 0]);
    }

    #[test]
    fn width_is_found_if_not_given() {
        for (text, bits) in [
            ("", 1),
            ("0 -1", 1),
            ("1", 2),
            ("-8 7", 4),
            ("8", 5),
            ("-32768", 16),
        ] {
            assert_eq!(parse_weights(text).unwrap().bits, bits, "{text}");
        }
    }

    #[test]
    fn bad_weights_files_are_refused() {
        for text in [
            "bits",
            "bits four",
            "bits 300",
            "base 70000",
            "colour 3",
            "1 2 x",
            "40000",
            "base 1 2",
        ] {
            assert!(parse_weights(text).is_err(), "{text}");
        }
    }
}
