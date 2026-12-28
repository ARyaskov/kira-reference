//! Optional read-only acceleration for repeated exact identifier searches.
use super::{Category, Error, FeatureId, Lookup, ReferenceDb, invalid, partition};
use kira_kv_engine::{Index, IndexBuilder};
use std::ops::Range;

/// Keys borrow a single immutable KREF generation. Postings remain in file order.
pub struct ExactIndex<'db> {
    index: Option<Index>,
    slots: Vec<(&'db str, Range<usize>)>,
    postings: Vec<FeatureId>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PostingStorage {
    Resident,
    Reference,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexFallback {
    Native,
    Error,
}

#[derive(Clone, Copy, Debug)]
pub struct ExactIndexOptions {
    /// Soft construction estimate including KV scratch, keys, slots and postings.
    pub memory_limit: usize,
    pub posting_storage: PostingStorage,
    pub fallback: IndexFallback,
}

/// A budgeted exact lookup plan, borrowing the database for native and range reads.
pub struct ExactSearch<'db> {
    db: &'db ReferenceDb,
    attribute: Option<&'db str>,
    index: Option<ExactIndex<'db>>,
    storage: PostingStorage,
    estimate: usize,
}

impl ExactSearch<'_> {
    pub fn is_native(&self) -> bool {
        self.index.is_none()
    }
    pub fn estimated_build_bytes(&self) -> usize {
        self.estimate
    }
    pub fn lookup(
        &self,
        key: &str,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        let range = match &self.index {
            Some(index) => index.range(key).unwrap_or_default(),
            None => self
                .db
                .posting_range(self.attribute.map_or(Lookup::Id(key), |field| {
                    Lookup::Attribute {
                        key: field,
                        value: key,
                    }
                }))?,
        };
        Ok(range.map(move |i| match &self.index {
            Some(index) if self.storage == PostingStorage::Resident => Ok(index.postings[i]),
            _ => self.db.posting_id(i),
        }))
    }
}

impl ReferenceDb {
    /// Index structural IDs with None, or one attribute such as Some("gene_id").
    /// Construction scans the selected posting range once. Prefer lookup for
    /// one-off queries. No bytes are added to the KREF file.
    pub fn exact_index(&self, attribute: Option<&str>) -> Result<ExactIndex<'_>, Error> {
        self.build_exact_index(
            attribute,
            self.exact_range(attribute)?,
            PostingStorage::Resident,
        )
    }

    /// Count distinct keys without allocating a dictionary before accepting the plan.
    pub fn exact_index_with_options<'a>(
        &'a self,
        attribute: Option<&'a str>,
        options: ExactIndexOptions,
    ) -> Result<ExactSearch<'a>, Error> {
        let range = self.exact_range(attribute)?;
        let mut last = None;
        let mut unique = 0usize;
        for i in range.clone() {
            let (_, field, value, _) = self.lookup_sort_key(i)?;
            let text = if attribute.is_some() { value } else { field };
            if last.replace(text) != Some(text) {
                unique += 1;
            }
        }
        // Allow for the builder's transient key arrays and slot slack. The engine
        // owns its allocator, so this is a planning threshold, not an RSS limit.
        let mut estimate = unique.saturating_mul(256);
        if unique > 0 {
            estimate = estimate.saturating_add(64 << 10);
        }
        if options.posting_storage == PostingStorage::Resident {
            estimate = estimate.saturating_add(range.len().saturating_mul(size_of::<FeatureId>()));
        }
        let index = if estimate <= options.memory_limit {
            Some(self.build_exact_index(attribute, range, options.posting_storage)?)
        } else if options.fallback == IndexFallback::Native {
            None
        } else {
            return Err(invalid(format!(
                "exact index estimate {estimate} exceeds the memory limit"
            )));
        };
        Ok(ExactSearch {
            db: self,
            attribute,
            index,
            storage: options.posting_storage,
            estimate,
        })
    }

    fn exact_range(&self, attribute: Option<&str>) -> Result<Range<usize>, Error> {
        self.require_annotation()?;
        let count = self.lookup_count()?;
        let target = attribute.map_or((Category::Id as u64, ""), |key| {
            (Category::Attribute as u64, key)
        });
        let group = |i| -> Result<_, Error> {
            let (category, key, _, _) = self.lookup_sort_key(i)?;
            Ok((category, if attribute.is_some() { key } else { "" }))
        };
        let start = partition(0, count, |i| Ok(group(i)? < target))?;
        let end = partition(start, count, |i| Ok(group(i)? <= target))?;
        Ok(start..end)
    }
    fn build_exact_index(
        &self,
        attribute: Option<&str>,
        range: Range<usize>,
        storage: PostingStorage,
    ) -> Result<ExactIndex<'_>, Error> {
        let start = range.start;
        let end = range.end;
        let resident = storage == PostingStorage::Resident;
        let mut keys = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::new();
        postings
            .try_reserve_exact(if resident { end - start } else { 0 })
            .map_err(|_| invalid("exact index exceeds available memory"))?;
        for i in start..end {
            let (_, key, value, id) = self.lookup_sort_key(i)?;
            let text = if attribute.is_some() { value } else { key };
            if keys.last() != Some(&text) {
                if keys.last().is_some_and(|&last| last > text) {
                    return Err(invalid("unordered exact index keys"));
                }
                keys.push(text);
                offsets.push(if resident { i - start } else { i });
            }
            if resident {
                postings.push(id);
            }
        }
        offsets.push(if resident { end - start } else { end });
        if keys.is_empty() {
            return Ok(ExactIndex {
                index: None,
                slots: Vec::new(),
                postings,
            });
        }
        let index = IndexBuilder::new()
            .with_lean_mph(true)
            .build_index_ref(&keys)
            .map_err(|error| invalid(format!("cannot build exact index: {error}")))?;
        let mut slots = vec![("", 0..0); index.slot_capacity()];
        for (i, key) in keys.into_iter().enumerate() {
            let slot = index
                .lookup(key.as_bytes())
                .ok()
                .and_then(|pos| slots.get_mut(pos))
                .filter(|(_, range)| range.is_empty())
                .ok_or_else(|| invalid("invalid exact index slot"))?;
            *slot = (key, offsets[i]..offsets[i + 1]);
        }
        Ok(ExactIndex {
            index: Some(index),
            slots,
            postings,
        })
    }
}

impl ExactIndex<'_> {
    /// Verify the complete key before returning a hit, including for absent IDs.
    pub fn lookup(&self, key: &str) -> &[FeatureId] {
        self.range(key).map_or(&[], |range| &self.postings[range])
    }

    fn range(&self, key: &str) -> Option<Range<usize>> {
        self.index
            .as_ref()
            .and_then(|index| {
                index
                    .lookup_verified(key.as_bytes(), |i, k| self.slots[i].0.as_bytes() == k)
                    .ok()
            })
            .map(|i| self.slots[i].1.clone())
    }
}
