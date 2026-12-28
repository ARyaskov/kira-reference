//! Coordinate projection over explicitly annotated exon intervals.

use crate::{Error, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand, invalid};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ProjectedSegment {
    pub genomic: Interval,
    pub transcript: Interval,
}

#[derive(Debug)]
pub struct TranscriptProjection<'a> {
    pub contig: &'a str,
    pub strand: Strand,
    genomic_order: Vec<ProjectedSegment>,
    circular_order: Option<Vec<ProjectedSegment>>,
    length: u64,
}

impl<'a> TranscriptProjection<'a> {
    /// Build from the direct exon children of a single annotated transcript.
    /// Exact duplicate exons are collapsed. Partially overlapping, out-of-bound,
    /// unstranded, and cross-contig exon models are rejected.
    pub fn from_reference(db: &'a ReferenceDb, transcript: FeatureId) -> Result<Self, Error> {
        crate::transcripts::TranscriptModel::load(db, transcript)?
            .projection()?
            .ok_or_else(|| {
                crate::BiologicalError::ExonGeometryOrBases
                    .error("projection requires annotated exon intervals")
            })
    }

    pub(crate) fn from_exons(
        row: FeatureRef<'a>,
        exons: &[Interval],
        origin: Option<u64>,
    ) -> Result<Self, Error> {
        if !matches!(row.strand, Strand::Forward | Strand::Reverse) {
            return Err(crate::BiologicalError::ExonGeometryOrBases
                .error("projection requires a known transcript strand"));
        }
        let length = exons.iter().try_fold(0u64, |length, exon| {
            length
                .checked_add(exon.len())
                .ok_or_else(|| invalid("transcript length exceeds 64 bits"))
        })?;
        let mut cursor = 0;
        let mut genomic_order = Vec::with_capacity(exons.len());
        let split = origin.map_or(0, |origin| {
            exons.partition_point(|span| span.start() < origin)
        });
        for &exon in exons[split..].iter().chain(&exons[..split]) {
            let (start, end) = if row.strand == Strand::Forward {
                (cursor, cursor + exon.len())
            } else {
                (length - cursor - exon.len(), length - cursor)
            };
            cursor += exon.len();
            genomic_order.push(ProjectedSegment {
                genomic: exon,
                transcript: Interval::new(start, end)?,
            });
        }
        let circular_order = (split != 0 && split != exons.len()).then(|| {
            let mut blocks = genomic_order.clone();
            if row.strand == Strand::Reverse {
                blocks.reverse();
            }
            genomic_order.rotate_right(split);
            blocks
        });
        Ok(Self {
            contig: row.contig,
            strand: row.strand,
            genomic_order,
            circular_order,
            length,
        })
    }

    pub const fn len(&self) -> u64 {
        self.length
    }

    pub const fn is_empty(&self) -> bool {
        self.length == 0
    }

    /// Project a nonempty interval contained in a single exon.
    pub(crate) fn project_exon_span(&self, interval: Interval) -> Option<Interval> {
        let index = self
            .genomic_order
            .partition_point(|block| block.genomic.end() <= interval.start());
        let exon = self.genomic_order.get(index)?;
        if exon.genomic.start() > interval.start() || interval.end() > exon.genomic.end() {
            return None;
        }
        project(exon.genomic, exon.transcript, interval, self.strand)
            .map(|(_, transcript)| transcript)
    }

    /// Return exonic intersections in transcript order. Introns are skipped.
    pub fn genomic_to_transcript(&self, interval: Interval) -> Vec<ProjectedSegment> {
        let start = self
            .genomic_order
            .partition_point(|block| block.genomic.end() <= interval.start());
        let selected = self.genomic_order[start..]
            .iter()
            .copied()
            .take_while(|block| block.genomic.start() < interval.end());
        let mut result: Vec<_> = selected
            .filter_map(|block| {
                project(block.genomic, block.transcript, interval, self.strand).map(
                    |(genomic, transcript)| ProjectedSegment {
                        genomic,
                        transcript,
                    },
                )
            })
            .collect();
        if self.circular_order.is_some() {
            result.sort_unstable_by_key(|block| block.transcript);
        } else if self.strand == Strand::Reverse {
            result.reverse();
        }
        result
    }

    /// Map a transcript interval to its genomic blocks in transcript order.
    pub fn transcript_to_genomic(
        &self,
        interval: Interval,
    ) -> Result<Vec<ProjectedSegment>, Error> {
        if interval.end() > self.length {
            return Err(invalid("projection interval exceeds transcript length"));
        }
        let blocks = self.circular_order.as_ref().unwrap_or(&self.genomic_order);
        let ascending = self.strand == Strand::Forward || self.circular_order.is_some();
        let start = blocks.partition_point(|block| {
            if ascending {
                block.transcript.end() <= interval.start()
            } else {
                block.transcript.start() >= interval.end()
            }
        });
        let mut result: Vec<_> = blocks[start..]
            .iter()
            .copied()
            .take_while(|block| {
                if ascending {
                    block.transcript.start() < interval.end()
                } else {
                    block.transcript.end() > interval.start()
                }
            })
            .filter_map(|block| {
                project(block.transcript, block.genomic, interval, self.strand).map(
                    |(transcript, genomic)| ProjectedSegment {
                        genomic,
                        transcript,
                    },
                )
            })
            .collect();
        if !ascending {
            result.reverse();
        }
        Ok(result)
    }
}

fn project(
    domain: Interval,
    target: Interval,
    span: Interval,
    strand: Strand,
) -> Option<(Interval, Interval)> {
    if !domain.overlaps(span) {
        return None;
    }
    let left = domain.start().max(span.start());
    let right = domain.end().min(span.end());
    let (start, end) = if strand == Strand::Forward {
        (
            target.start() + (left - domain.start()),
            target.start() + (right - domain.start()),
        )
    } else {
        (
            target.end() - (right - domain.start()),
            target.end() - (left - domain.start()),
        )
    };
    Some((
        Interval::new(left, right).ok()?,
        Interval::new(start, end).ok()?,
    ))
}
