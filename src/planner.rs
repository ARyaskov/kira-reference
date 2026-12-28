//! Stable posting intersection shared by explain and execution.
use crate::{Error, FeatureId, Interval, Lookup, ReferenceDb};
use std::ops::Range;

pub struct QueryPlan<'a> {
    db: &'a ReferenceDb,
    region: Option<(&'a str, Interval)>,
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
        let label = if region.is_some() {
            "coordinate index"
        } else {
            lists.first().map_or("physical row enumeration", |v| v.1)
        };
        Ok(QueryPlan {
            db: self,
            region,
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
    pub fn execute(self) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + 'a, Error> {
        let db = self.db;
        let mut ranges = self.ranges;
        let ids: Box<dyn Iterator<Item = Result<FeatureId, Error>> + 'a> =
            if let Some((name, span)) = self.region {
                Box::new(db.region(name, span)?)
            } else if !ranges.is_empty() {
                Box::new(ranges.remove(0).map(|idx| db.posting_id(idx)))
            } else {
                Box::new(db.features()?.map(Ok))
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
