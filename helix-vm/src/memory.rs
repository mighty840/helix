use thiserror::Error;

/// Default size of the 16-bit word-addressed memory: 1024 words (2 KB).
pub const MEM_SIZE: usize = 1024;
/// Largest memory: addresses and the stack pointer are 16 bits wide.
pub const MAX_MEM_SIZE: usize = u16::MAX as usize;
pub const STACK_INIT: u16 = MEM_SIZE as u16; // SP starts at top (empty stack)

#[derive(Debug, Error)]
pub enum MemError {
    #[error("memory address {0:#06x} out of bounds")]
    OutOfBounds(u16),
    #[error("stack overflow")]
    StackOverflow,
    #[error("stack underflow")]
    StackUnderflow,
}

pub struct Memory {
    data: Vec<u16>,
    pub sp: u16,
}

impl Memory {
    /// Memory of the default size.
    pub fn new() -> Self {
        Self::with_size(MEM_SIZE)
    }

    /// Memory of `words` words, at most `MAX_MEM_SIZE`. The stack starts at
    /// the top.
    pub fn with_size(words: usize) -> Self {
        let words = words.min(MAX_MEM_SIZE);
        Self {
            data: vec![0; words],
            sp: words as u16,
        }
    }

    /// Number of words.
    pub fn size(&self) -> usize {
        self.data.len()
    }

    /// Words now on the stack.
    pub fn stack_depth(&self) -> usize {
        self.size().saturating_sub(self.sp as usize)
    }

    pub fn load(&self, addr: u16) -> Result<u16, MemError> {
        self.data
            .get(addr as usize)
            .copied()
            .ok_or(MemError::OutOfBounds(addr))
    }

    pub fn store(&mut self, addr: u16, val: u16) -> Result<(), MemError> {
        let word = self
            .data
            .get_mut(addr as usize)
            .ok_or(MemError::OutOfBounds(addr))?;
        *word = val;
        Ok(())
    }

    pub fn push(&mut self, val: u16) -> Result<(), MemError> {
        if self.sp == 0 {
            return Err(MemError::StackOverflow);
        }
        self.sp -= 1;
        self.data[self.sp as usize] = val;
        Ok(())
    }

    pub fn pop(&mut self) -> Result<u16, MemError> {
        if self.sp as usize >= self.size() {
            return Err(MemError::StackUnderflow);
        }
        let val = self.data[self.sp as usize];
        self.sp += 1;
        Ok(val)
    }

    /// Load a slice of words into memory starting at address 0.
    pub fn load_data(&mut self, data: &[u16]) {
        self.load_data_at(0, data);
    }

    /// Load a slice of words starting at `base`. Words past the end of memory
    /// are dropped.
    pub fn load_data_at(&mut self, base: usize, data: &[u16]) {
        for (word, &v) in self.data.iter_mut().skip(base).zip(data) {
            *word = v;
        }
    }

    /// Return a snapshot of a range for inspection/testing.
    pub fn read_range(&self, start: usize, len: usize) -> &[u16] {
        let end = (start + len).min(self.size());
        &self.data[start..end]
    }
}

impl Default for Memory {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn load_store() {
        let mut mem = Memory::new();
        mem.store(100, 0xABCD).unwrap();
        assert_eq!(mem.load(100).unwrap(), 0xABCD);
    }

    #[test]
    fn out_of_bounds() {
        let mem = Memory::new();
        assert!(mem.load(MEM_SIZE as u16).is_err());
    }

    #[test]
    fn size_is_a_setting() {
        let mut mem = Memory::with_size(4096);
        assert_eq!((mem.size(), mem.sp), (4096, 4096));
        mem.store(4095, 7).unwrap();
        assert_eq!(mem.pop().ok(), None);
        mem.push(9).unwrap();
        assert_eq!(mem.load(4095).unwrap(), 9);
        assert_eq!(mem.stack_depth(), 1);
        assert!(mem.load(4096).is_err());
        mem.load_data_at(4094, &[1, 2, 3]);
        assert_eq!(mem.read_range(4090, 100), [0, 0, 0, 0, 1, 2]);
        assert_eq!(Memory::with_size(1 << 20).size(), MAX_MEM_SIZE);
    }

    #[test]
    fn push_pop() {
        let mut mem = Memory::new();
        mem.push(10).unwrap();
        mem.push(20).unwrap();
        assert_eq!(mem.pop().unwrap(), 20);
        assert_eq!(mem.pop().unwrap(), 10);
    }

    #[test]
    fn stack_underflow() {
        let mut mem = Memory::new();
        assert!(mem.pop().is_err());
    }
}
