use crate::{Error, invalid, storage::SEQUENCE_BLOCK_SIZE};
use std::{
    fs::File,
    io,
    sync::{Arc, Mutex},
};

pub(super) struct SequenceFile {
    #[cfg(test)]
    pub(super) reads: std::sync::atomic::AtomicUsize,
    #[cfg(any(unix, windows))]
    file: File,
    #[cfg(not(any(unix, windows)))]
    file: Mutex<File>,
    cache: Option<Mutex<BlockCache>>,
}

impl SequenceFile {
    pub(super) fn new(file: File) -> Self {
        Self {
            #[cfg(test)]
            reads: std::sync::atomic::AtomicUsize::new(0),
            #[cfg(any(unix, windows))]
            file,
            #[cfg(not(any(unix, windows)))]
            file: Mutex::new(file),
            cache: None,
        }
    }

    pub(super) fn set_cache_limit(&mut self, limit: usize) -> Result<(), Error> {
        let count = limit / SEQUENCE_BLOCK_SIZE;
        if count == 0 {
            self.cache = None;
        } else {
            let mut slots = Vec::new();
            slots
                .try_reserve_exact(count)
                .map_err(|_| invalid("cannot allocate KREF sequence cache directory"))?;
            slots.resize_with(count, || None);
            self.cache = Some(Mutex::new(BlockCache(slots)));
        }
        Ok(())
    }

    pub(super) fn read_exact_at(&self, mut output: &mut [u8], mut offset: u64) -> io::Result<()> {
        #[cfg(test)]
        self.reads
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        while !output.is_empty() {
            match self.read_at(output, offset) {
                Ok(0) => return Err(io::ErrorKind::UnexpectedEof.into()),
                Ok(count) => {
                    offset += count as u64;
                    output = &mut output[count..];
                }
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    fn read_at(&self, output: &mut [u8], offset: u64) -> io::Result<usize> {
        use std::os::unix::fs::FileExt;
        self.file.read_at(output, offset)
    }

    #[cfg(windows)]
    fn read_at(&self, output: &mut [u8], offset: u64) -> io::Result<usize> {
        use std::os::windows::fs::FileExt;
        self.file.seek_read(output, offset)
    }

    #[cfg(not(any(unix, windows)))]
    fn read_at(&self, output: &mut [u8], offset: u64) -> io::Result<usize> {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = self
            .file
            .lock()
            .map_err(|_| io::Error::other("KREF sequence file is unavailable"))?;
        file.seek(SeekFrom::Start(offset))?;
        file.read(output)
    }

    pub(super) fn cached_block(
        &self,
        index: u64,
        size: usize,
        load: impl FnOnce(&mut [u8]) -> Result<(), Error>,
    ) -> Result<Option<Arc<[u8]>>, Error> {
        let Some(cache) = &self.cache else {
            return Ok(None);
        };
        {
            let cache = cache
                .lock()
                .map_err(|_| invalid("KREF sequence cache is unavailable"))?;
            if let Some(bytes) = cache.get(index) {
                return Ok(Some(bytes));
            }
        }
        // Positional reads and verification run outside the cache lock.
        let mut loaded = vec![0; size];
        load(&mut loaded)?;
        let bytes: Arc<[u8]> = loaded.into();
        cache
            .lock()
            .map_err(|_| invalid("KREF sequence cache is unavailable"))?
            .put(index, Arc::clone(&bytes));
        Ok(Some(bytes))
    }
}

type CachedBlock = (u64, Arc<[u8]>);

// Direct mapping keeps lookup and eviction constant-time.
struct BlockCache(Vec<Option<CachedBlock>>);

impl BlockCache {
    fn slot(&self, index: u64) -> usize {
        (index % self.0.len() as u64) as usize
    }

    fn get(&self, index: u64) -> Option<Arc<[u8]>> {
        let (stored_index, bytes) = self.0[self.slot(index)].as_ref()?;
        (*stored_index == index).then(|| Arc::clone(bytes))
    }

    fn put(&mut self, index: u64, bytes: Arc<[u8]>) {
        let slot = self.slot(index);
        self.0[slot] = Some((index, bytes));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn caches_only_successful_blocks_and_evicts_at_capacity() {
        let mut file = SequenceFile::new(tempfile::tempfile().unwrap());
        file.set_cache_limit(SEQUENCE_BLOCK_SIZE).unwrap();
        let missing = file.cached_block(0, 1, |_| Err(invalid("bad checksum")));
        assert!(missing.is_err());
        let get = |index, value| {
            file.cached_block(index, 1, |bytes| {
                bytes[0] = value;
                Ok(())
            })
            .unwrap()
            .unwrap()[0]
        };
        assert_eq!(get(0, b'A'), b'A');
        assert_eq!(get(0, b'T'), b'A');
        assert_eq!(get(1, b'C'), b'C');
        assert_eq!(get(0, b'G'), b'G');
    }
}
