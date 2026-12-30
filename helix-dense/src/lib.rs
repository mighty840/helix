//! The dense strand format (v0.3): one program plus one section of small
//! signed integers on a single strand, read back from one or several damaged
//! reads.
//!
//! * [`write_strand`] turns a [`DenseProgram`] into letters. The strand obeys
//!   the four sequence rules of `helix-bio`, and the same input always gives
//!   the same strand.
//! * [`read_strand`] takes reads in either direction, with wrong, missing and
//!   extra letters and with missing ends, and returns exactly the program that
//!   was written, or an error. A 32-bit checksum decides.
//!
//! The format is specified in section 14 of `SPEC.md`. This crate uses no
//! threads, files or clocks, so it also builds for `wasm32-unknown-unknown`.
#![forbid(unsafe_code)]

mod align;
mod arith;
pub mod channel;
mod consensus;
mod gf4;
mod layout;
mod ldpc;
mod payload;
mod reader;
mod rng;
mod writer;

pub use layout::{capacity_bytes, GROUP_LETTERS, LEVELS, MAX_GROUPS, MAX_LETTERS};
pub use payload::{DenseProgram, PayloadError, MAX_MEMORY_WORDS, MIN_MEMORY_WORDS};
pub use reader::{read_strand, ReadError, ReadReport, Reading};
pub use writer::{write_strand, DenseStrand, WriteError, WriteOptions};
