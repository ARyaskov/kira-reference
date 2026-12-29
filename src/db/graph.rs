//! Indexed parent and child traversal.

use super::*;

impl ReferenceDb {
    pub fn parents(
        &self,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.relationships(0, feature)
    }

    pub fn children(
        &self,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.relationships(1, feature)
    }

    pub(super) fn edge(&self, index: usize) -> Result<[u64; 3], Error> {
        let [owner, other] = row::<2>(self.section(GRAPH), index)?;
        let edge = [owner >> 63, owner & ((1 << 63) - 1), other];
        if edge[0] > 1
            || edge[1] >= self.header.feature_count
            || edge[2] >= self.header.feature_count
        {
            return Err(invalid("invalid KREF graph edge"));
        }
        Ok(edge)
    }

    pub(super) fn edge_range(
        &self,
        direction: u64,
        feature: FeatureId,
    ) -> Result<std::ops::Range<usize>, Error> {
        self.require_table(GRAPH)?;
        self.require_annotation()?;
        if feature.0 >= self.header.feature_count {
            return Err(invalid("unknown feature row"));
        }
        let count = table_len::<2>(self.section(GRAPH))?;
        let key = (direction, feature.0);
        let compare = |index| -> Result<Ordering, Error> {
            let [direction, owner, _] = self.edge(index)?;
            Ok((direction, owner).cmp(&key))
        };
        let start = partition(0, count, |index| Ok(compare(index)? == Ordering::Less))?;
        let end = partition(start, count, |index| {
            Ok(compare(index)? != Ordering::Greater)
        })?;
        Ok(start..end)
    }

    fn relationships(
        &self,
        direction: u64,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        Ok(self
            .edge_range(direction, feature)?
            .map(|index| self.edge(index).map(|row| FeatureId(row[2]))))
    }

    /// Traverse structural edges in row order, visiting each reachable row once.
    /// Use `toward_parents = true` for ancestor traversal.
    pub fn traverse(
        &self,
        feature: FeatureId,
        toward_parents: bool,
    ) -> Result<BTreeSet<FeatureId>, Error> {
        self.walk(
            feature,
            if toward_parents {
                TraversalDirection::Ancestors
            } else {
                TraversalDirection::Descendants
            },
        )
    }

    pub fn walk(
        &self,
        feature: FeatureId,
        direction: TraversalDirection,
    ) -> Result<BTreeSet<FeatureId>, Error> {
        let direction = u64::from(direction == TraversalDirection::Descendants);
        let mut pending = vec![feature];
        let mut visited = BTreeSet::from([feature]);
        while let Some(id) = pending.pop() {
            for neighbor in self.relationships(direction, id)? {
                let neighbor = neighbor?;
                if visited.insert(neighbor) {
                    pending.push(neighbor);
                }
            }
        }
        visited.remove(&feature);
        Ok(visited)
    }
}
