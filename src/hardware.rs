use crate::Error;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Backend {
    Avx2,
    Neon,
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
        Err(Error::UnsupportedHardware)
    }

    pub const fn backend(self) -> Backend {
        self.0
    }

    pub(crate) fn find_byte(self, bytes: &[u8], needle: u8) -> Option<usize> {
        #[cfg(target_arch = "x86_64")]
        return kira_simd::x86::avx2::find_byte(bytes, needle);
        #[cfg(target_arch = "aarch64")]
        // SAFETY: the capability token can only be created after checking NEON.
        return unsafe { find_byte_neon(bytes, needle) };
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        {
            let _ = (bytes, needle);
            unreachable!("hardware detection cannot succeed on this architecture")
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn find_byte_neon(bytes: &[u8], needle: u8) -> Option<usize> {
    use core::arch::aarch64::{vceqq_u8, vdupq_n_u8, vld1q_u8, vmaxvq_u8};

    let target = vdupq_n_u8(needle);
    let chunks = bytes.chunks_exact(16);
    let tail = chunks.remainder();
    for (index, chunk) in chunks.enumerate() {
        // SAFETY: chunks_exact guarantees 16 readable bytes.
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
    use super::Hardware;

    #[test]
    fn delimiter_search_matches_reference_at_every_offset() {
        let hardware = Hardware::detect().unwrap();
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
