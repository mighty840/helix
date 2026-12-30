//! The field with four elements, one per letter: A=0, C=1, G=2, T=3.
//! Addition is XOR; 2 is a root of x^2 + x + 1.

const MUL: [[u8; 4]; 4] = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]];

pub(crate) fn mul(a: u8, b: u8) -> u8 {
    MUL[(a & 3) as usize][(b & 3) as usize]
}
