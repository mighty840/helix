//! Payload bytes that fit a dense strand at every protection level.
//!
//! `cargo run --release -p helix-dense --example budget [letters]`

use helix_dense::{capacity_bytes, GROUP_LETTERS, LEVELS};

fn main() {
    let letters = std::env::args().nth(1).and_then(|a| a.parse().ok());
    let groups = letters.unwrap_or(4960) / GROUP_LETTERS;
    println!("{} letters without primers", groups * GROUP_LETTERS);
    println!("level  payload bytes");
    for level in 0..LEVELS {
        println!("{level:5}  {}", capacity_bytes(groups, level));
    }
}
