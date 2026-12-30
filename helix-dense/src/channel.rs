//! Simulated damage, for tests and measurements. Nothing here has touched DNA.

use crate::rng::Rng;

/// Source of simulated damage. The same seed gives the same damage.
pub struct Channel {
    rng: Rng,
}

/// Which way letters are damaged, as shares of the total error rate.
#[derive(Debug, Clone, Copy)]
pub struct Mix {
    pub wrong: f64,
    pub missing: f64,
    pub extra: f64,
}

impl Mix {
    /// 40% wrong, 35% missing, 25% extra letters.
    pub const USUAL: Self = Self {
        wrong: 0.40,
        missing: 0.35,
        extra: 0.25,
    };
}

impl Channel {
    pub fn new(seed: u32) -> Self {
        let mut rng = Rng::new(seed.wrapping_mul(0x9E37_79B1) ^ 0x5bd1_e995);
        for _ in 0..8 {
            rng.next();
        }
        Self { rng }
    }

    /// A number in `0..n`.
    pub fn below(&mut self, n: usize) -> usize {
        self.rng.below(n)
    }

    pub fn letter(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }

    fn chance(&mut self) -> f64 {
        f64::from(self.rng.next()) / 4_294_967_296.0
    }

    /// Damage every letter independently at a total rate of `rate`.
    pub fn damage(&mut self, dna: &str, rate: f64, mix: Mix) -> String {
        let mut out = String::with_capacity(dna.len() + 64);
        for c in dna.chars() {
            let x = self.chance() / rate.max(1e-12);
            if x < mix.wrong {
                let mut w = self.letter() as char;
                while w == c {
                    w = self.letter() as char;
                }
                out.push(w);
            } else if x < mix.wrong + mix.missing {
            } else if x < mix.wrong + mix.missing + mix.extra {
                out.push(self.letter() as char);
                out.push(c);
            } else {
                out.push(c);
            }
        }
        out
    }

    /// Drop up to `most` letters from each end.
    pub fn trim(&mut self, dna: &str, most: usize) -> String {
        let (a, b) = (self.below(most + 1), self.below(most + 1));
        dna.get(a..dna.len().saturating_sub(b))
            .unwrap_or("")
            .to_string()
    }
}

/// The other strand, as read from its own start.
pub fn reverse_complement(dna: &str) -> String {
    dna.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            c => c,
        })
        .collect()
}
