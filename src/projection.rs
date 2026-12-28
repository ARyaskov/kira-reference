//! Coordinate projection over explicitly annotated exon intervals.

use crate::{Error, FeatureId, Interval, ReferenceDb, annotation::Strand, invalid};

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
    length: u64,
}

impl<'a> TranscriptProjection<'a> {
    /// Build from the direct exon children of a single annotated transcript.
    /// Exact duplicate exons are collapsed. Partially overlapping, out-of-bound,
    /// unstranded, and cross-contig exon models are rejected.
    pub fn from_reference(db: &'a ReferenceDb, transcript: FeatureId) -> Result<Self, Error> {
        let row = db.feature(transcript)?;
        if !crate::is_transcript(row.kind) {
            return Err(invalid("projection requires a transcript feature"));
        }
        if !matches!(row.strand, Strand::Forward | Strand::Reverse) {
            return Err(invalid("projection requires a known transcript strand"));
        }
        let mut exons = Vec::new();
        for child in db.children(transcript)? {
            let exon = db.feature(child?)?;
            if exon.kind != "exon" && exon.kind != "SO:0000147" {
                continue;
            }
            if exon.contig != row.contig
                || exon.strand != row.strand
                || exon.interval.start() < row.interval.start()
                || exon.interval.end() > row.interval.end()
            {
                return Err(invalid(
                    "exon lies outside the transcript contig, strand, or bounds",
                ));
            }
            if exon.interval.is_empty() {
                return Err(invalid("projection requires nonempty exons"));
            }
            exons.push(exon.interval);
        }
        if exons.is_empty() {
            exons = row.blocks()?.unwrap_or_default();
        }
        exons.sort_unstable();
        exons.dedup();
        if exons.is_empty() || exons.windows(2).any(|pair| pair[0].overlaps(pair[1])) {
            return Err(invalid("projection requires nonoverlapping exon intervals"));
        }
        let length = exons.iter().try_fold(0u64, |length, exon| {
            length
                .checked_add(exon.len())
                .ok_or_else(|| invalid("transcript length exceeds 64 bits"))
        })?;
        let mut cursor = 0;
        let mut genomic_order = Vec::with_capacity(exons.len());
        for exon in exons {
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
        Ok(Self {
            contig: row.contig,
            strand: row.strand,
            genomic_order,
            length,
        })
    }

    pub const fn len(&self) -> u64 {
        self.length
    }

    pub const fn is_empty(&self) -> bool {
        self.length == 0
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
        if self.strand == Strand::Reverse {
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
        let ascending = self.strand == Strand::Forward;
        let start = self.genomic_order.partition_point(|block| {
            if ascending {
                block.transcript.end() <= interval.start()
            } else {
                block.transcript.start() >= interval.end()
            }
        });
        let mut result: Vec<_> = self.genomic_order[start..]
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
