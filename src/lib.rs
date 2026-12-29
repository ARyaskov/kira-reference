//! Genomic reference and annotation access.

pub mod annotation;
mod biology;
mod cds_interchange;
mod hardware;
mod loci;

pub use hardware::{Backend, Hardware};
use std::{fmt, io};

/// Stable rejection categories independent of diagnostic wording.
#[derive(Debug, Clone, Copy, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum BiologicalError {
    UnsupportedCode,
    CdsPhase,
    CdsGeometry,
    ExonGeometryOrBases,
    InvalidBases,
    Noncoding,
    PartialCds,
    UnsupportedStart,
    InternalStop,
    MissingTerminalStop,
    UnresolvedCdsStop,
    MixedCdsStopConvention,
    UnprovenStopPlacement,
    UnprovenCdsPhase,
    UnprovenCdsCompleteness,
    ConflictingCdsCompleteness,
    UnspecifiedGeneticCode,
    PossibleInternalStop,
    AnnotatedException,
    InvalidCodonOverride,
    CdsInternalGap,
    AmbiguousCodingModels,
}

impl BiologicalError {
    pub(crate) fn error(self, message: impl Into<String>) -> Error {
        Error::Biological {
            code: self,
            message: message.into(),
        }
    }
}

/// Failures encountered while building or querying a reference.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    Io(io::Error),
    UnsupportedHardware,
    Invalid(String),
    Biological {
        code: BiologicalError,
        message: String,
    },
    Annotation {
        line: u64,
        message: String,
    },
    AmbiguousIdentifier {
        query: String,
        matches: Vec<String>,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => error.fmt(f),
            Self::UnsupportedHardware => f.write_str(
                "requires x86_64 with AVX2 and OS support, or aarch64 with Advanced SIMD",
            ),
            Self::Invalid(message) | Self::Biological { message, .. } => f.write_str(message),
            Self::Annotation { line, message } => write!(f, "annotation line {line}: {message}"),
            Self::AmbiguousIdentifier { query, matches } => {
                write!(f, "ambiguous identifier {query}: {}", matches.join(", "))
            }
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            _ => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

pub(crate) fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// Zero-based half-open genomic coordinates. Empty intervals overlap nothing.
///
/// ```
/// use kira_reference::Interval;
/// let interval = Interval::from_inclusive(5, 7)?;
/// assert_eq!((interval.start(), interval.end()), (4, 7));
/// assert!(!interval.overlaps(Interval::new(7, 8)?));
/// # Ok::<(), kira_reference::Error>(())
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct Interval {
    start: u64,
    end: u64,
}

impl Interval {
    pub fn new(start: u64, end: u64) -> Result<Self, Error> {
        if end < start {
            return Err(invalid(format!(
                "interval end {end} is before start {start}"
            )));
        }
        Ok(Self { start, end })
    }

    pub fn from_inclusive(start: u64, end: u64) -> Result<Self, Error> {
        let start = start
            .checked_sub(1)
            .ok_or_else(|| invalid("one-based start must be positive"))?;
        let interval = Self::new(start, end)?;
        if interval.is_empty() {
            return Err(invalid("one-based interval end is before start"));
        }
        Ok(interval)
    }

    pub const fn start(self) -> u64 {
        self.start
    }

    pub const fn end(self) -> u64 {
        self.end
    }

    pub const fn len(self) -> u64 {
        self.end - self.start
    }

    pub const fn is_empty(self) -> bool {
        self.start == self.end
    }

    pub const fn overlaps(self, other: Self) -> bool {
        !self.is_empty() && !other.is_empty() && self.start < other.end && other.start < self.end
    }
}

mod bgzf;
mod build_graph;
mod builder;
pub mod circular;
mod db;
pub mod fai;
mod fasta;
pub mod formats;
pub mod input;
pub mod interop;
mod storage;

pub use builder::{BuildOptions, IdScope, ReferenceBuilder};
pub use db::{
    FeatureFields, FeatureId, FeatureRef, FeatureSet, Lookup, ReferenceDb, ReferenceHeader,
    ReferenceScope,
};
pub use loci::GtfLocusPolicy;

mod model;
pub mod projection;
pub mod transcripts;
pub mod validation;
pub use model::{CLASSIFICATION_VERSION, FeatureClass, GeneMap, classify, is_gene, is_transcript};

mod identity;
pub use identity::{SequenceIdentity, SourceIdentity};
mod interval_index;
pub use db::{DistancePolicy, TraversalDirection, VerificationLevel};
mod planner;
pub use planner::QueryPlan;
mod staging;

#[cfg(feature = "exact-index")]
pub use db::{ExactIndex, ExactIndexOptions, ExactSearch, IndexFallback, PostingStorage};
