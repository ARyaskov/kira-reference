//! Stable posting intersection shared by explain and execution.
use crate::{Error, FeatureId, Interval, Lookup, ReferenceDb};
use std::ops::Range;

const MAX_SORTED_SEED: usize = 32_768;

enum Seed {
    Empty,
    Coordinates,
    Posting,
    Enumerate,
}

pub struct QueryPlan<'a> {
    db: &'a ReferenceDb,
    region: Option<(&'a str, Interval, Range<usize>)>,
    seed: Seed,
    ranges: Vec<Range<usize>>,
    label: &'static str,
}
impl ReferenceDb {
    pub fn plan<'a>(
        &'a self,
        keys: impl IntoIterator<Item = Lookup<'a>>,
        region: Option<(&'a str, Interval)>,
    ) -> Result<QueryPlan<'a>, Error> {
        let mut lists = Vec::new();
        for key in keys {
            let range = self.posting_range(key)?;
            let label = match key {
                Lookup::Type(_) => "feature-type index",
                Lookup::Id(_) => "identifier index",
                Lookup::Alias(_) => "alias index",
                Lookup::Attribute { .. } => "attribute posting index",
            };
            lists.push((range, label));
        }
        lists.sort_by_key(|(range, _)| range.len());
        let shortest = lists.first();
        let empty_posting = shortest.is_some_and(|(range, _)| range.is_empty());
        let region = match region {
            Some((name, span)) if !empty_posting => {
                Some((name, span, self.coordinate_candidates(name, span)?))
            }
            _ => None,
        };
        let (seed, label) = match (empty_posting, &region, shortest) {
            (true, _, _) => (Seed::Empty, "empty result"),
            (_, Some((_, _, range)), _) if range.is_empty() => (Seed::Empty, "empty result"),
            (_, Some((_, span, region)), Some((posting, label)))
                if posting.len() <= MAX_SORTED_SEED
                    && posting.len().saturating_mul(4) < region.len() =>
            {
                // Avoid scanning large postings for narrow windows near a
                // chromosome end. Limit planning to a small number of leaves.
                let cutoff = (posting.len() * 4).min(4096);
                if posting.len() > 8
                    && self.coordinate_work(region.clone(), *span, cutoff)? < cutoff
                {
                    (Seed::Coordinates, "coordinate index")
                } else {
                    (Seed::Posting, *label)
                }
            }
            (_, Some(_), _) => (Seed::Coordinates, "coordinate index"),
            (_, None, Some((_, label))) => (Seed::Posting, *label),
            _ => (Seed::Enumerate, "physical row enumeration"),
        };
        Ok(QueryPlan {
            db: self,
            region,
            seed,
            ranges: lists.into_iter().map(|v| v.0).collect(),
            label,
        })
    }
}
impl<'a> QueryPlan<'a> {
    pub fn seed(&self) -> &'static str {
        self.label
    }
    pub fn posting_sizes(&self) -> impl Iterator<Item = usize> + '_ {
        self.ranges.iter().map(Range::len)
    }
    /// Number of coordinate rows before pruning by endpoint maxima.
    /// Absent for nonregional queries or an empty required posting.
    pub fn coordinate_candidate_upper_bound(&self) -> Option<usize> {
        self.region.as_ref().map(|(_, _, rows)| rows.len())
    }

    /// Rows read by the seed for full execution, before intersection.
    /// Coordinate plans walk the maxima tree without fetching feature rows.
    pub fn seed_rows(&self) -> Result<usize, Error> {
        match self.seed {
            Seed::Empty => Ok(0),
            Seed::Posting => Ok(self.ranges[0].len()),
            Seed::Enumerate => Ok(self.db.features()?.count()),
            Seed::Coordinates => {
                let (_, span, range) = self.region.as_ref().expect("coordinate region");
                self.db.coordinate_work(range.clone(), *span, usize::MAX)
            }
        }
    }

    pub fn execute(self) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + 'a, Error> {
        let db = self.db;
        let mut ranges = self.ranges;
        let ids: Box<dyn Iterator<Item = Result<FeatureId, Error>> + 'a> = match self.seed {
            Seed::Empty => Box::new(std::iter::empty()),
            Seed::Coordinates => {
                let (_, span, candidates) = self.region.expect("coordinate seed has a region");
                Box::new(db.region_candidates(candidates, span)?)
            }
            Seed::Enumerate => Box::new(db.features()?.map(Ok)),
            Seed::Posting => {
                let posting = ranges.remove(0).map(|idx| db.posting_id(idx));
                if let Some((name, span, _)) = self.region {
                    let mut matches = Vec::new();
                    for id in posting {
                        let id = id?;
                        let row = db.feature(id)?;
                        if row.contig == name && row.interval.overlaps(span) {
                            matches.push((row.interval, id));
                        }
                    }
                    matches.sort_unstable();
                    Box::new(matches.into_iter().map(|(_, id)| Ok(id)))
                } else {
                    Box::new(posting)
                }
            }
        };
        Ok(ids.filter_map(move |id| {
            id.and_then(|id| {
                for range in &ranges {
                    let mut lo = range.start;
                    let mut hi = range.end;
                    while lo < hi {
                        let mid = lo + (hi - lo) / 2;
                        if db.posting_id(mid)? < id {
                            lo = mid + 1
                        } else {
                            hi = mid
                        }
                    }
                    if lo == range.end || db.posting_id(lo)? != id {
                        return Ok(None);
                    }
                }
                Ok(Some(id))
            })
            .transpose()
        }))
    }
}
