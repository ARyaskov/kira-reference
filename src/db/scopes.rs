//! Tables required by each scoped reader.

use crate::storage::*;

/// Select the tables required by one operation. Other operations fail on unavailable tables.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReferenceScope {
    Identity,
    Dictionary,
    Sequence,
    /// Feature rows and identifier, alias and type lookups.
    Identifier,
    /// Exact lookups without decoding feature rows or attributes.
    Postings,
    /// Feature rows, interval queries and nearest neighbors.
    Interval,
    /// Combined identifier and interval filters without graph traversal.
    Query,
    /// Type counts without feature or attribute payloads.
    Statistics,
    /// Identifier queries and parent/child traversal.
    Graph,
    /// Graph traversal with spliced sequence access.
    Translation,
}

impl ReferenceScope {
    pub(super) fn includes(self, index: usize, metadata_strings: bool) -> bool {
        let lookup = matches!(
            self,
            Self::Postings
                | Self::Identifier
                | Self::Graph
                | Self::Translation
                | Self::Query
                | Self::Statistics
        );
        let annotation = (lookup && !matches!(self, Self::Statistics | Self::Postings))
            || self == Self::Interval;
        match index {
            STRINGS => annotation || lookup || !metadata_strings,
            FEATURES | ATTRIBUTES => annotation,
            LOOKUP => lookup,
            COORDINATES | INTERVAL_MAXIMA => matches!(self, Self::Interval | Self::Query),
            GRAPH => matches!(self, Self::Graph | Self::Translation),
            METADATA => true,
            CONTIGS => !matches!(self, Self::Identity | Self::Postings),
            SEQUENCE_CHECKSUMS => matches!(self, Self::Sequence | Self::Translation),
            _ => false,
        }
    }
}
