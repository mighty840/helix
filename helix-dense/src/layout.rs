//! Where everything sits on the strand. Fixed by two numbers only: how many
//! groups of 248 letters there are, and the protection level.

use crate::gf4::mul;
use crate::rng::Rng;

/// Letters in one group. Every dense strand is a whole number of groups.
pub const GROUP_LETTERS: usize = 248;
/// Letters in one block. Each block has its own mask, one of 16.
pub(crate) const BLOCK: usize = 124;
/// Offsets, in a block, of the two seed letters that select the mask.
const SEEDS: [usize; 2] = [0, 62];
/// Offsets, in a block, of the fixed marker letters.
const MARKERS: [usize; 8] = [12, 25, 37, 50, 74, 87, 99, 112];
/// Masks to choose from.
pub(crate) const MASKS: usize = 16;
/// Offset, in a group, of the header letter.
const HEADER_AT: usize = 6;

/// Longest strand the format allows, in groups.
pub const MAX_GROUPS: usize = 40;
/// Longest strand the format allows, in letters.
pub const MAX_LETTERS: usize = MAX_GROUPS * GROUP_LETTERS;

/// Share of the code letters that is parity, in 64ths, for levels 0 to 15.
const PARITY_64THS: [usize; 16] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 17, 21, 28, 38];
/// Number of protection levels.
pub const LEVELS: usize = PARITY_64THS.len();

/// Bytes at the end of the information part that hold the CRC-32.
pub(crate) const CRC_BYTES: usize = 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Role {
    /// The first (0) or second (1) base-4 digit of the block's mask number.
    Seed(u8),
    /// Always `base`.
    Marker,
    /// Carries the first (0) or second (1) base-4 digit of the level.
    Header(u8),
    /// Letter `index` of the codeword.
    Code(u32),
}

/// Number of codeword letters in a strand of `groups` groups.
pub(crate) fn code_len(groups: usize) -> usize {
    groups * (GROUP_LETTERS - 1 - (GROUP_LETTERS / BLOCK) * (SEEDS.len() + MARKERS.len()))
}

/// Codeword split: (information letters, parity letters).
pub(crate) fn split(groups: usize, level: usize) -> (usize, usize) {
    let n = code_len(groups);
    let k = (n - n * PARITY_64THS[level.min(LEVELS - 1)] / 64) / 4 * 4;
    (k, n - k)
}

/// Payload bytes (program and data, checksum not counted) that fit a strand of
/// `groups` groups at protection `level`.
pub fn capacity_bytes(groups: usize, level: usize) -> usize {
    if groups == 0 {
        return 0;
    }
    split(groups, level).0 / 4 - CRC_BYTES
}

/// The fixed pattern of a strand, which does not depend on the level.
pub(crate) struct Layout {
    pub(crate) groups: usize,
    pub(crate) role: Vec<Role>,
    /// Letter added to every position.
    pub(crate) base: Vec<u8>,
    /// What each mask adds at every codeword position, 0 elsewhere.
    pub(crate) mask: Vec<[u8; MASKS]>,
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

impl Layout {
    pub(crate) fn new(groups: usize) -> Self {
        let len = groups * GROUP_LETTERS;
        let n = code_len(groups);
        // Neighbouring letters of the strand are spread over the codeword by a
        // stride near the golden ratio.
        let mut stride = (n * 618 / 1000).max(1);
        while gcd(stride, n.max(1)) != 1 {
            stride += 1;
        }
        let mut rng = Rng::new(0x4845_4C58);
        let (mut role, mut base, mut mask) = (Vec::new(), Vec::new(), Vec::new());
        let mut slot = 0;
        for p in 0..len {
            let r = rng.next();
            base.push((r >> 30) as u8);
            let r = if let Some(h) = SEEDS.iter().position(|&o| o == p % BLOCK) {
                Role::Seed(h as u8)
            } else if MARKERS.contains(&(p % BLOCK)) {
                Role::Marker
            } else if p % GROUP_LETTERS == HEADER_AT {
                Role::Header((p / GROUP_LETTERS % 2) as u8)
            } else {
                slot += 1;
                let (x, y) = ((r >> 28) as u8 & 3, (r >> 26) as u8 & 3);
                mask.push(std::array::from_fn(|z| {
                    mul(z as u8 >> 2, x) ^ mul(z as u8 & 3, y)
                }));
                role.push(Role::Code(((slot - 1) * stride % n) as u32));
                continue;
            };
            mask.push([0; MASKS]);
            role.push(r);
        }
        Self {
            groups,
            role,
            base,
            mask,
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.role.len()
    }

    pub(crate) fn blocks(&self) -> usize {
        self.len() / BLOCK
    }

    /// The letter at `p`, given the codeword, the level and the block's mask.
    pub(crate) fn letter(&self, p: usize, code: &[u8], level: usize, mask: usize) -> u8 {
        self.base[p]
            ^ match self.role[p] {
                Role::Seed(0) => mask as u8 >> 2,
                Role::Seed(_) => mask as u8 & 3,
                Role::Marker => 0,
                Role::Header(0) => (level >> 2) as u8 & 3,
                Role::Header(_) => level as u8 & 3,
                Role::Code(i) => code[i as usize] ^ self.mask[p][mask],
            }
    }
}

/// CRC-32 (the one of zlib and PNG).
pub(crate) fn crc32(bytes: impl IntoIterator<Item = u8>) -> u32 {
    let mut c = !0u32;
    for b in bytes {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = c >> 1 ^ (0xEDB8_8320 & (c & 1).wrapping_neg());
        }
    }
    !c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc_reference_value() {
        assert_eq!(crc32(*b"123456789"), 0xCBF4_3926);
    }

    #[test]
    fn every_code_letter_has_one_place() {
        for groups in [1, 2, 7, 20, MAX_GROUPS] {
            let l = Layout::new(groups);
            assert_eq!(l.len(), groups * GROUP_LETTERS);
            let mut seen = vec![0; code_len(groups)];
            for r in &l.role {
                if let Role::Code(i) = r {
                    seen[*i as usize] += 1;
                }
            }
            assert!(seen.iter().all(|&c| c == 1));
        }
    }

    #[test]
    fn capacity_grows_with_length_and_shrinks_with_level() {
        for level in 1..LEVELS {
            assert!(capacity_bytes(20, level) < capacity_bytes(20, level - 1));
            assert!(capacity_bytes(20, level) > capacity_bytes(19, level));
        }
        assert_eq!(capacity_bytes(0, 0), 0);
    }
}
