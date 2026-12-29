//! Sequence dictionary lookups and checked sequence ranges.

use super::*;

impl ReferenceDb {
    pub(super) fn contig(&self, index: usize) -> Result<(&str, u64, Option<u64>), Error> {
        let [name, len, offset, length] = row::<4>(self.section(CONTIGS), index)?;
        let length = (length != u64::MAX).then_some(length);
        if let Some(length) = length
            && offset
                .checked_add(length)
                .is_none_or(|end| end > self.sections[SEQUENCES].length)
        {
            return Err(invalid("contig outside KREF sequence section"));
        }
        Ok((self.metadata_string(name, len)?, offset, length))
    }

    pub fn contigs(&self) -> impl Iterator<Item = Result<(&str, Option<u64>), Error>> + '_ {
        let available = !matches!(
            self.bytes,
            Bytes::Buffered {
                scope: Some(ReferenceScope::Identity | ReferenceScope::Postings),
                ..
            }
        );
        let error = (!available).then(|| {
            Err(invalid(
                "contig dictionary is unavailable in this subset reader",
            ))
        });
        let count = if available {
            self.header.contig_count as usize
        } else {
            0
        };
        error
            .into_iter()
            .chain((0..count).map(|index| self.contig(index).map(|(name, _, len)| (name, len))))
    }

    pub fn comments(&self) -> impl Iterator<Item = Result<&str, Error>> + '_ {
        let bytes = self.section(COMMENTS);
        let error = matches!(self.bytes, Bytes::Buffered { scope: Some(_), .. })
            .then(|| Err(invalid("comments are unavailable in a subset reader")));
        error.into_iter().chain((0..bytes.len() / 16).map(|index| {
            let [offset, length] = row::<2>(bytes, index)?;
            self.text(offset, length)
        }))
    }

    pub(super) fn contig_entry(&self, contig: &str) -> Result<(u64, Option<u64>), Error> {
        let (_, offset, length) = self.indexed_contig(contig)?;
        Ok((offset, length))
    }

    pub(super) fn indexed_contig(&self, contig: &str) -> Result<(usize, u64, Option<u64>), Error> {
        let count = self.header.contig_count as usize;
        let index = partition(0, count, |index| Ok(self.contig(index)?.0 < contig))?;
        if index >= count {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        let (name, offset, length) = self.contig(index)?;
        if name != contig {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        Ok((index, offset, length))
    }

    pub(super) fn sequence_contig(&self, contig: &str) -> Result<(u64, u64), Error> {
        self.require_table(SEQUENCE_CHECKSUMS)?;
        if !self.header.has_sequence {
            return Err(invalid("reference has no sequence section"));
        }
        let (offset, length) = self.contig_entry(contig)?;
        let length = length.ok_or_else(|| invalid(format!("no sequence for contig {contig}")))?;
        Ok((offset, length))
    }

    /// Obtain the length of a contig with stored sequence.
    pub fn sequence_len(&self, contig: &str) -> Result<u64, Error> {
        self.sequence_contig(contig).map(|(_, length)| length)
    }

    pub(super) fn sequence_offset(&self, contig: &str, interval: Interval) -> Result<u64, Error> {
        let (offset, length) = self.sequence_contig(contig)?;
        if interval.end() > length {
            return Err(invalid(format!(
                "sequence interval exceeds contig {contig} length {length}"
            )));
        }
        offset
            .checked_add(interval.start())
            .ok_or_else(|| invalid("KREF sequence offset overflow"))
    }
}
