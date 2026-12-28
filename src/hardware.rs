use crate::Error;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Backend {
    Avx2,
    Neon,
    Scalar,
}

/// A capability token for the supported SIMD baseline.
#[derive(Clone, Copy, Debug)]
pub struct Hardware(Backend);

impl Hardware {
    pub fn detect() -> Result<Self, Error> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            return Ok(Self(Backend::Avx2));
        }
        #[cfg(target_arch = "aarch64")]
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Ok(Self(Backend::Neon));
        }
        Ok(Self(Backend::Scalar))
    }

    pub const fn backend(self) -> Backend {
        self.0
    }

    pub(crate) fn find_byte(self, bytes: &[u8], needle: u8) -> Option<usize> {
        match self.0 {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: only detect constructs this token after checking AVX2.
            Backend::Avx2 => unsafe { find_byte_avx2(bytes, needle) },
            #[cfg(target_arch = "aarch64")]
            // SAFETY: only detect constructs this token after checking NEON.
            Backend::Neon => unsafe { find_byte_neon(bytes, needle) },
            _ => bytes.iter().position(|b| *b == needle),
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn find_byte_avx2(bytes: &[u8], needle: u8) -> Option<usize> {
    use core::arch::x86_64::*;
    let target = _mm256_set1_epi8(needle as i8);
    let (chunks, tail) = bytes.as_chunks::<32>();
    for (i, chunk) in chunks.iter().enumerate() {
        // SAFETY: each chunk has 32 readable bytes. No alignment is required.
        let value = unsafe { _mm256_loadu_si256(chunk.as_ptr().cast()) };
        let mask = _mm256_movemask_epi8(_mm256_cmpeq_epi8(value, target)) as u32;
        if mask != 0 {
            return Some(i * 32 + mask.trailing_zeros() as usize);
        }
    }
    tail.iter()
        .position(|b| *b == needle)
        .map(|n| chunks.len() * 32 + n)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn find_byte_neon(bytes: &[u8], needle: u8) -> Option<usize> {
    use core::arch::aarch64::{vceqq_u8, vdupq_n_u8, vld1q_u8, vmaxvq_u8};

    let target = vdupq_n_u8(needle);
    let (chunks, tail) = bytes.as_chunks::<16>();
    for (index, chunk) in chunks.iter().enumerate() {
        // SAFETY: as_chunks guarantees 16 readable bytes.
        let input = unsafe { vld1q_u8(chunk.as_ptr()) };
        if vmaxvq_u8(vceqq_u8(input, target)) != 0 {
            return chunk
                .iter()
                .position(|&byte| byte == needle)
                .map(|n| index * 16 + n);
        }
    }
    tail.iter()
        .position(|&byte| byte == needle)
        .map(|n| bytes.len() - tail.len() + n)
}

#[cfg(test)]
mod tests {
    use super::{Backend, Hardware};

    #[test]
    fn delimiter_search_matches_reference_at_every_offset() {
        for hardware in [Hardware::detect().unwrap(), Hardware(Backend::Scalar)] {
            for length in 0..=96 {
                let mut bytes = vec![b'a'; length + 1];
                for offset in 0..length {
                    bytes[offset + 1] = b'\t';
                    assert_eq!(hardware.find_byte(&bytes[1..], b'\t'), Some(offset));
                    bytes[offset + 1] = b'a';
                }
                assert_eq!(hardware.find_byte(&bytes[1..], b'\t'), None);
            }
        }
    }
}
