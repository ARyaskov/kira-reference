//! Coordinate, block and nearest-neighbor queries.

use super::*;

impl ReferenceDb {
    pub(super) fn coordinate(&self, index: usize) -> Result<(&str, Interval, FeatureId), Error> {
        let [key, key_len, start, end, id] = row::<5>(self.section(COORDINATES), index)?;
        if id >= self.header.feature_count {
            return Err(invalid("invalid KREF coordinate row"));
        }
        Ok((
            self.metadata_string(key, key_len)?,
            Interval::new(start, end)?,
            FeatureId(id),
        ))
    }

    pub(super) fn interval_maximum(&self, index: usize) -> Result<u64, Error> {
        row::<1>(self.section(INTERVAL_MAXIMA), index).map(|[maximum]| maximum)
    }

    pub(crate) fn coordinate_candidates(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<std::ops::Range<usize>, Error> {
        self.require_table(COORDINATES)?;
        self.require_annotation()?;
        if interval.is_empty() {
            return Ok(0..0);
        }
        let count = table_len::<5>(self.section(COORDINATES))?;
        let start = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let end = partition(start, count, |index| {
            let (name, position, _) = self.coordinate(index)?;
            Ok(name == contig && position.start() < interval.end())
        })?;
        Ok(start..end)
    }

    /// Enumerate overlaps in contig, start, end, and stable row order.
    pub fn region(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        let candidates = self.coordinate_candidates(contig, interval)?;
        self.region_candidates(candidates, interval)
    }

    /// Count rows in surviving leaves without decoding each coordinate.
    pub(crate) fn coordinate_work(
        &self,
        candidates: std::ops::Range<usize>,
        interval: Interval,
        stop_at: usize,
    ) -> Result<usize, Error> {
        let count = table_len::<5>(self.section(COORDINATES))?;
        let mut cursor = interval_index::Cursor::new(count, candidates, false);
        let mut rows = 0;
        while rows < stop_at {
            let Some(leaf) = cursor.next(interval.start().saturating_add(1), |index| {
                self.interval_maximum(index)
            })?
            else {
                break;
            };
            rows += leaf.len();
        }
        Ok(rows)
    }

    pub(crate) fn region_candidates(
        &self,
        candidates: std::ops::Range<usize>,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        let count = table_len::<5>(self.section(COORDINATES))?;
        let mut cursor = interval_index::Cursor::new(count, candidates, false);
        let mut leaf = 0..0;
        Ok(std::iter::from_fn(move || {
            loop {
                if let Some(index) = leaf.next() {
                    match self.coordinate(index) {
                        Ok((_, position, id)) if position.overlaps(interval) => {
                            return Some(Ok(id));
                        }
                        Ok(_) => continue,
                        Err(error) => return Some(Err(error)),
                    }
                }
                leaf = match cursor.next(interval.start().saturating_add(1), |index| {
                    self.interval_maximum(index)
                }) {
                    Ok(Some(rows)) => rows,
                    Ok(None) => return None,
                    Err(error) => return Some(Err(error)),
                };
            }
        }))
    }

    /// Find overlaps using explicit blocks wherever present and the ordinary
    /// feature interval for records without blocks. Each hit is returned once.
    pub fn region_blocks(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        Ok(self.region(contig, interval)?.filter_map(move |id| {
            let result = id.and_then(|id| {
                let blocks = self.feature(id)?.blocks()?;
                Ok(blocks
                    .is_none_or(|blocks| blocks.into_iter().any(|block| block.overlaps(interval)))
                    .then_some(id))
            });
            result.transpose()
        }))
    }

    /// Find all equally nearest nonempty features. An overlap or an abutting
    /// edge has zero gap. Results use the same coordinate order as [Self::region].
    pub fn nearest(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        self.nearest_with_policy(contig, interval, kind, DistancePolicy::Gap)
    }

    /// Nearest physical rows on a declared circular contig. The best
    /// wrapping gap must touch a rightmost end or a leftmost start.
    pub fn nearest_circular(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
        policy: DistancePolicy,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        let length = crate::circular::contig_length(self, contig)?
            .ok_or_else(|| invalid("missing circular landmark"))?;
        if interval.end() > length || interval.is_empty() {
            return Err(invalid("invalid circular query bounds"));
        }
        let mut candidates = std::collections::BTreeSet::new();
        for span in [
            interval,
            Interval::new(0, 1)?,
            Interval::new(length - 1, length)?,
        ] {
            for (id, _) in self.nearest_with_policy(contig, span, kind, DistancePolicy::Bedtools)? {
                candidates.insert((self.feature(id)?.interval, id));
            }
        }
        // Gap policy includes adjacent rows tied with overlapping rows.
        if policy == DistancePolicy::Gap {
            for (id, _) in self.nearest_with_policy(contig, interval, kind, policy)? {
                candidates.insert((self.feature(id)?.interval, id));
            }
        }
        let mut nearest = Vec::new();
        let mut best = u64::MAX;
        for (position, id) in candidates {
            let distance = if position.overlaps(interval) {
                0
            } else {
                let (left, right) = if position.start() < interval.start() {
                    (position, interval)
                } else {
                    (interval, position)
                };
                let wrap = length
                    .checked_sub(right.end())
                    .ok_or_else(|| invalid("feature exceeds circular length"))?
                    + left.start();
                wrap.min(right.start() - left.end()) + u64::from(policy == DistancePolicy::Bedtools)
            };
            update_nearest(&mut nearest, &mut best, id, distance);
        }
        Ok(nearest)
    }

    /// Select the tie and distance convention without changing coordinate order.
    pub fn nearest_with_policy(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
        policy: DistancePolicy,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        self.nearest_iter(contig, interval, kind, policy)?.collect()
    }

    /// Yield ties in coordinate order. Sparse postings use a bounded sort.
    /// Dense queries determine the minimum before streaming the tied interval.
    pub fn nearest_iter<'a>(
        &'a self,
        contig: &str,
        interval: Interval,
        kind: Option<&'a str>,
        policy: DistancePolicy,
    ) -> Result<impl Iterator<Item = Result<(FeatureId, u64), Error>> + 'a, Error> {
        let mut sparse = Vec::new();
        let mut best = u64::MAX;
        // For nonempty intervals the largest possible gap is u64::MAX - 2.
        let distance = move |position: Interval, gap: u64| {
            gap + u64::from(policy == DistancePolicy::Bedtools && !position.overlaps(interval))
        };
        self.require_table(COORDINATES)?;
        self.require_annotation()?;
        if interval.is_empty() {
            return Err(invalid("nearest query requires a nonempty interval"));
        }
        let count = table_len::<5>(self.section(COORDINATES))?;
        let low = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let high = partition(low, count, |index| Ok(self.coordinate(index)?.0 == contig))?;
        // For rare kinds, probing the type index bounds work even when no
        // candidate exists on this contig. Coordinate-only readers retain
        // the original pruning path. Cap random reads for common kinds.
        let range = kind
            .filter(|_| self.require_table(LOOKUP).is_ok())
            .map(|k| self.posting_range(Lookup::Type(k)))
            .transpose()?
            .filter(|range| range.len() <= ((high - low) / 16).clamp(16, 1024));
        let scan = range.is_none();
        if let (Some(range), Some(kind)) = (range, kind) {
            for index in range {
                let id = self.posting_id(index)?;
                let row = self.feature(id)?;
                let pos = row.interval;
                if row.contig != contig || pos.is_empty() || row.kind != kind {
                    continue;
                }
                let gap = interval
                    .start()
                    .saturating_sub(pos.end())
                    .max(pos.start().saturating_sub(interval.end()));
                let d = distance(pos, gap);
                if d < best {
                    sparse.clear();
                    best = d;
                }
                if d == best {
                    sparse.push((pos.start(), pos.end(), id));
                }
            }
            sparse.sort_unstable();
        } else {
            let middle = partition(low, high, |index| {
                Ok(self.coordinate(index)?.1.start() < interval.start())
            })?;
            let mut cursor = interval_index::Cursor::new(count, low..middle, true);
            while let Some(leaf) = cursor.next(interval.start().saturating_sub(best), |index| {
                self.interval_maximum(index)
            })? {
                for index in leaf.rev() {
                    let (_, position, id) = self.coordinate(index)?;
                    if !position.is_empty()
                        && (kind.is_none() || Some(self.feature(id)?.kind) == kind)
                    {
                        best = best.min(distance(
                            position,
                            interval.start().saturating_sub(position.end()),
                        ));
                    }
                }
            }

            for index in middle..high {
                let (_, position, id) = self.coordinate(index)?;
                let gap = position.start().saturating_sub(interval.end());
                if gap > best {
                    break;
                }
                if !position.is_empty() && (kind.is_none() || Some(self.feature(id)?.kind) == kind)
                {
                    best = best.min(distance(position, gap));
                }
            }
        }
        let stop = if scan && best != u64::MAX {
            partition(low, high, |i| {
                Ok(self.coordinate(i)?.1.start() <= interval.end().saturating_add(best))
            })?
        } else {
            low
        };
        let mut cursor = interval_index::Cursor::new(count, low..stop, false);
        let mut leaf = 0..0;
        let mut next = move || -> Result<Option<(FeatureId, u64)>, Error> {
            loop {
                if let Some(index) = leaf.next() {
                    let (_, pos, id) = self.coordinate(index)?;
                    let gap = interval
                        .start()
                        .saturating_sub(pos.end())
                        .max(pos.start().saturating_sub(interval.end()));
                    if !pos.is_empty()
                        && distance(pos, gap) == best
                        && (kind.is_none() || Some(self.feature(id)?.kind) == kind)
                    {
                        return Ok(Some((id, best)));
                    }
                } else if let Some(block) = cursor
                    .next(interval.start().saturating_sub(best), |i| {
                        self.interval_maximum(i)
                    })?
                {
                    leaf = block;
                } else {
                    return Ok(None);
                }
            }
        };
        Ok(sparse
            .into_iter()
            .map(move |(_, _, id)| Ok((id, best)))
            .chain(std::iter::from_fn(move || next().transpose())))
    }
}
