//! UCSC genePred and refFlat frames and boundaries.

use super::*;

/// Parse basic or extended UCSC genePred, or an eleven-column refFlat row.
pub fn parse_gene_pred(line: &str, ref_flat: bool) -> Result<Feature, Error> {
    let fields = line.split('\t').collect::<Vec<_>>();
    let rest = if ref_flat {
        fields
            .get(1..)
            .ok_or_else(|| invalid("missing refFlat transcript fields"))?
    } else {
        fields.as_slice()
    };
    let (rest, extension) = if !ref_flat && rest.len() == 15 {
        (&rest[..10], Some(&rest[10..]))
    } else {
        (rest, None)
    };
    let [
        name,
        contig,
        strand,
        tx_start,
        tx_end,
        cds_start,
        cds_end,
        count,
        starts,
        ends,
    ] = rest
    else {
        return Err(invalid("incorrect genePred/refFlat column count"));
    };
    let strand = Strand::parse(strand)?;
    if !matches!(strand, Strand::Forward | Strand::Reverse) {
        return Err(invalid("genePred/refFlat requires '+' or '-' strand"));
    }
    let interval = Interval::new(number(tx_start)?, number(tx_end)?)?;
    let coding = Interval::new(number(cds_start)?, number(cds_end)?)?;
    if coding.start() < interval.start() || coding.end() > interval.end() {
        return Err(invalid("coding bounds must lie inside the transcript"));
    }
    let blocks = checked_blocks(interval, number(count)?, numbers(starts)?, numbers(ends)?)?;
    let mut attributes = vec![
        single("ID", text_field(name)?),
        single("transcript_id", name),
        single(THICK_START, coding.start()),
        single(THICK_END, coding.end()),
    ];
    if ref_flat {
        attributes.push(single("gene_name", text_field(fields[0])?));
    }
    let score = if let Some([score, name, start_status, end_status, frames]) = extension {
        let score = score
            .parse::<i32>()
            .map_err(|_| invalid("invalid genePredExt score"))?;
        if !name.is_empty() {
            attributes.push(single("gene_name", text_field(name)?));
        }
        let frames = frames
            .strip_suffix(',')
            .unwrap_or(frames)
            .split(',')
            .collect::<Vec<_>>();
        check_gene_pred_frames(&blocks, coding, strand, &frames)?;
        for (key, status) in [
            (GENE_PRED_CDS_START, *start_status),
            (GENE_PRED_CDS_END, *end_status),
        ] {
            gene_pred_status(status)?;
            attributes.push(single(key, status));
        }
        attributes.push(attribute(
            GENE_PRED_FRAMES,
            frames.into_iter().map(str::to_owned).collect(),
        ));
        Some(f64::from(score))
    } else {
        None
    };
    attributes.extend(block_attributes(&blocks));
    Ok(Feature {
        contig: token(contig)?.into(),
        interval,
        source: if ref_flat { "refFlat" } else { "genePred" }.into(),
        kind: "transcript".into(),
        strand,
        phase: None,
        score,
        attributes,
    })
}

fn gene_pred_status(value: &str) -> Result<crate::transcripts::CdsEndStatus, Error> {
    use crate::transcripts::CdsEndStatus;
    match value {
        "cmpl" => Ok(CdsEndStatus::Complete),
        "incmpl" => Ok(CdsEndStatus::Incomplete),
        "unk" => Ok(CdsEndStatus::Unknown),
        "none" => Ok(CdsEndStatus::NotApplicable),
        _ => Err(invalid("invalid genePredExt CDS status")),
    }
}

fn check_gene_pred_frames(
    blocks: &[Interval],
    coding: Interval,
    strand: Strand,
    frames: &[&str],
) -> Result<Option<u8>, Error> {
    if frames.len() != blocks.len() {
        return Err(invalid(
            "genePredExt exon frame count does not match exon count",
        ));
    }
    let mut initial = None;
    let mut next = None;
    for i in 0..blocks.len() {
        // UCSC stores frames alongside the genomic exon arrays. For the minus
        // strand, walk both arrays backwards to recover transcription order.
        let i = if strand == Strand::Reverse {
            blocks.len() - i - 1
        } else {
            i
        };
        let span = blocks[i];
        if coding.is_empty() || !span.overlaps(coding) {
            if frames[i] != "-1" {
                return Err(invalid("genePredExt noncoding exon must have frame -1"));
            }
            continue;
        }
        let phase = match frames[i] {
            "0" => 0,
            "1" => 2,
            "2" => 1,
            _ => return Err(invalid("genePredExt coding exon requires frame 0, 1 or 2")),
        };
        if next.is_some_and(|previous| previous != phase) {
            return Err(
                crate::BiologicalError::CdsPhase.error("genePredExt exon frames are discontinuous")
            );
        }
        initial.get_or_insert(phase);
        let length = span.end().min(coding.end()) - span.start().max(coding.start());
        next = Some((phase + 3 - (length % 3) as u8) % 3);
    }
    Ok(initial)
}

pub(crate) struct GenePredCoding {
    pub spans: Vec<Interval>,
    pub phase: Option<u8>,
    pub completeness: crate::transcripts::CdsCompleteness,
    pub end_statuses: Option<[crate::transcripts::CdsEndStatus; 2]>,
}

pub(super) fn gene_pred_frame_evidence(
    values: &[&str],
    start: Option<&str>,
    end: Option<&str>,
    blocks: &[Interval],
    coding: Interval,
    strand: Strand,
) -> Result<(Option<u8>, Option<[crate::transcripts::CdsEndStatus; 2]>), Error> {
    let status = match (values.is_empty(), start, end) {
        (true, None, None) => return Ok((None, None)),
        (false, Some(start), Some(end)) => [gene_pred_status(start)?, gene_pred_status(end)?],
        _ => return Err(invalid("incomplete genePredExt frame evidence")),
    };
    let [five, three] = if strand == Strand::Reverse {
        [status[1], status[0]]
    } else {
        status
    };
    let phase = check_gene_pred_frames(blocks, coding, strand, values)?;
    crate::biology::check_gene_pred_start_frame(five, phase.unwrap_or_default())?;
    Ok((phase, Some([five, three])))
}

/// Return the exonic coding spans and frame evidence of a genePred or refFlat import.
pub(crate) fn gene_pred_coding(row: FeatureRef<'_>) -> Result<Option<GenePredCoding>, Error> {
    if !matches!(row.source, "genePred" | "refFlat") || row.kind != "transcript" {
        return Ok(None);
    }
    let bound = |key| {
        row.values(key)
            .next()
            .transpose()?
            .ok_or_else(|| invalid("genePred/refFlat transcript has no coding bounds"))
            .and_then(number)
    };
    let coding = Interval::new(bound(THICK_START)?, bound(THICK_END)?)?;
    if coding.start() < row.interval.start() || coding.end() > row.interval.end() {
        return Err(invalid("coding bounds must lie inside the transcript"));
    }
    let blocks = row
        .blocks()?
        .ok_or_else(|| invalid("missing genePred/refFlat exon blocks"))?;
    let frames = row
        .values(GENE_PRED_FRAMES)
        .collect::<Result<Vec<_>, _>>()?;
    let (phase, end_statuses) = gene_pred_frame_evidence(
        &frames,
        individual_group(row, GENE_PRED_CDS_START)?,
        individual_group(row, GENE_PRED_CDS_END)?,
        &blocks,
        coding,
        row.strand,
    )?;
    use crate::transcripts::{CdsCompleteness, CdsEndStatus};
    let mut completeness = CdsCompleteness::default();
    if let Some([five, three]) = end_statuses {
        completeness.five_prime_partial =
            five == CdsEndStatus::Incomplete || phase.is_some_and(|phase| phase != 0);
        completeness.three_prime_partial = three == CdsEndStatus::Incomplete;
        completeness.unspecified_partial = [five, three]
            .iter()
            .any(|status| matches!(status, CdsEndStatus::Unknown | CdsEndStatus::NotApplicable));
    }
    if coding.is_empty() {
        crate::biology::check_gene_pred_completeness(end_statuses, 0, phase.unwrap_or_default())?;
        return Ok(Some(GenePredCoding {
            spans: Vec::new(),
            phase,
            completeness,
            end_statuses,
        }));
    }
    let mut spans = blocks
        .into_iter()
        .filter(|block| block.overlaps(coding))
        .map(|block| {
            Interval::new(
                block.start().max(coding.start()),
                block.end().min(coding.end()),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    if spans.first().is_none_or(|s| s.start() != coding.start())
        || spans.last().is_none_or(|s| s.end() != coding.end())
    {
        return Err(invalid(
            "genePred/refFlat CDS boundaries must lie within exon blocks",
        ));
    }
    let length = spans.iter().map(|span| span.len()).sum();
    crate::biology::check_gene_pred_completeness(end_statuses, length, phase.unwrap_or_default())?;
    if row.strand == Strand::Reverse {
        spans.reverse();
    }
    Ok(Some(GenePredCoding {
        spans,
        phase,
        completeness,
        end_statuses,
    }))
}
