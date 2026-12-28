//! Optional read-only acceleration for repeated exact identifier searches.
use super::{Category, Error, FeatureId, ReferenceDb, invalid, partition};
use kira_kv_engine::{Index, IndexBuilder};
use std::ops::Range;

/// Keys borrow a single immutable KREF generation. Postings remain in file order.
pub struct ExactIndex<'db> {
    index: Option<Index>,
    slots: Vec<(&'db str, Range<usize>)>,
    postings: Vec<FeatureId>,
}

impl ReferenceDb {
    /// Index structural IDs with None, or one attribute such as Some("gene_id").
    /// Construction scans the selected posting range once. Prefer lookup for
    /// one-off queries. No bytes are added to the KREF file.
    pub fn exact_index(&self, attribute: Option<&str>) -> Result<ExactIndex<'_>, Error> {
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
        let mut keys = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::new();
        postings
            .try_reserve_exact(end - start)
            .map_err(|_| invalid("exact index exceeds available memory"))?;
        for i in start..end {
            let (_, key, value, id) = self.lookup_sort_key(i)?;
            let text = if attribute.is_some() { value } else { key };
            if keys.last() != Some(&text) {
                if keys.last().is_some_and(|&last| last > text) {
                    return Err(invalid("unordered exact index keys"));
                }
                keys.push(text);
                offsets.push(postings.len());
            }
            postings.push(id);
        }
        offsets.push(postings.len());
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
        self.index
            .as_ref()
            .and_then(|index| {
                index
                    .lookup_verified(key.as_bytes(), |i, k| self.slots[i].0.as_bytes() == k)
                    .ok()
            })
            .map_or(&[], |i| &self.postings[self.slots[i].1.clone()])
    }
}
