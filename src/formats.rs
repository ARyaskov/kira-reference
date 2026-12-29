//! Interchange formats for block annotations and reference dictionaries.

mod annotation_export;
mod assembly;
mod bed;
mod gene_pred;
mod sam_dictionary;
pub use annotation_export::{
    AnnotationExport, write_gff3_from_reference, write_gtf, write_gtf_from_reference,
};
pub use assembly::{AssemblyReport, AssemblySequence, read_assembly_report};
use bed::item_rgb;
pub use bed::{parse_bed12, write_bed3, write_bed12};
pub(crate) use gene_pred::gene_pred_coding;
use gene_pred::gene_pred_frame_evidence;
pub use gene_pred::parse_gene_pred;
pub use sam_dictionary::{
    DictionaryMode, SequenceDictionaryEntry, check_sam_dictionary, map_sam_dictionary,
    read_sam_dictionary, write_reference_dictionary, write_sam_dictionary,
};

use crate::{
    Error, FeatureRef, Interval, ReferenceDb,
    annotation::{Attribute, CDS_MODEL_ATTRIBUTE, Feature, MULTIPART_OWNER_ATTRIBUTE, Strand},
    cds_interchange::ConversionCache,
    interop::{
        OwnerKind, direct_owners, individual_group, logical_parts, owner_identity, owner_label,
    },
    invalid,
    transcripts::StopConvention,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{BufRead, Write},
};

const BLOCK_START: &str = "kref_block_start";
const BLOCK_END: &str = "kref_block_end";
const THICK_START: &str = "kref_thick_start";
const THICK_END: &str = "kref_thick_end";
const RGB: &str = "kref_item_rgb";
const GENE_PRED_FRAMES: &str = "kref_gene_pred_exon_frames";
const GENE_PRED_CDS_START: &str = "kref_gene_pred_cds_start";
const GENE_PRED_CDS_END: &str = "kref_gene_pred_cds_end";

fn number(value: &str) -> Result<u64, Error> {
    if value.is_empty() || !value.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err(invalid("expected an unsigned decimal field"));
    }
    value
        .parse()
        .map_err(|_| invalid("numeric field exceeds 64 bits"))
}

fn numbers(value: &str) -> Result<Vec<u64>, Error> {
    value
        .strip_suffix(',')
        .unwrap_or(value)
        .split(',')
        .map(number)
        .collect()
}

fn token(value: &str) -> Result<&str, Error> {
    if value.is_empty()
        || value
            .bytes()
            .any(|byte| byte.is_ascii_whitespace() || byte.is_ascii_control())
    {
        return Err(invalid("expected a nonempty name without whitespace"));
    }
    Ok(value)
}

fn text_field(value: &str) -> Result<&str, Error> {
    if value.is_empty() || value.chars().any(char::is_control) {
        return Err(invalid(
            "expected a nonempty field without control characters",
        ));
    }
    Ok(value)
}

fn attribute(key: &str, values: Vec<String>) -> Attribute {
    Attribute {
        key: key.into(),
        values,
    }
}

fn single(key: &str, value: impl ToString) -> Attribute {
    attribute(key, vec![value.to_string()])
}

fn checked_blocks(
    span: Interval,
    count: u64,
    starts: Vec<u64>,
    ends: Vec<u64>,
) -> Result<Vec<Interval>, Error> {
    if count == 0 || count != starts.len() as u64 || starts.len() != ends.len() {
        return Err(invalid("block count disagrees with the coordinate lists"));
    }
    let mut blocks: Vec<Interval> = Vec::with_capacity(starts.len());
    for (start, end) in starts.into_iter().zip(ends) {
        let block = Interval::new(start, end)?;
        if block.is_empty()
            || start < span.start()
            || end > span.end()
            || blocks.last().is_some_and(|previous| start < previous.end())
        {
            return Err(invalid(
                "blocks must be nonempty, sorted, disjoint, and inside the feature",
            ));
        }
        blocks.push(block);
    }
    if blocks.first().map(|block| block.start()) != Some(span.start())
        || blocks.last().map(|block| block.end()) != Some(span.end())
    {
        return Err(invalid(
            "outer block boundaries must match feature boundaries",
        ));
    }
    Ok(blocks)
}

fn block_attributes(blocks: &[Interval]) -> [Attribute; 2] {
    [
        attribute(
            BLOCK_START,
            blocks
                .iter()
                .map(|block| block.start().to_string())
                .collect(),
        ),
        attribute(
            BLOCK_END,
            blocks.iter().map(|block| block.end().to_string()).collect(),
        ),
    ]
}

pub(crate) fn block_intervals<'a>(
    span: Interval,
    starts: impl Iterator<Item = Result<&'a str, Error>>,
    ends: impl Iterator<Item = Result<&'a str, Error>>,
) -> Result<Option<Vec<Interval>>, Error> {
    let starts = starts
        .map(|value| number(value?))
        .collect::<Result<Vec<_>, _>>()?;
    let ends = ends
        .map(|value| number(value?))
        .collect::<Result<Vec<_>, _>>()?;
    if starts.is_empty() && ends.is_empty() {
        return Ok(None);
    }
    Ok(Some(checked_blocks(
        span,
        starts.len() as u64,
        starts,
        ends,
    )?))
}

/// Validate only fields that affect interpretation. Unknown user attributes
/// remain opaque so future extensions can still pass through a v1 reader.
pub(crate) fn validate_internal(feature: &Feature) -> Result<(), Error> {
    use crate::cds_interchange::{CODON_MODEL, RETAINED_INCLUDED_STOP, UNKNOWN_STOP};
    let single = |key| -> Result<Option<&str>, Error> {
        let mut values = feature.values(key);
        let first = values.next();
        if first.is_some_and(|v| v.is_empty() || v.chars().any(char::is_control))
            || values.next().is_some()
        {
            return Err(invalid(format!("invalid or repeated {key}")));
        }
        Ok(first)
    };
    let blocks = feature.blocks()?;
    let start = single(THICK_START)?.map(number).transpose()?;
    let end = single(THICK_END)?.map(number).transpose()?;
    match (start, end) {
        (None, None) => {}
        (Some(lo), Some(hi))
            if blocks.is_some()
                && feature.interval.start() <= lo
                && lo <= hi
                && hi <= feature.interval.end() => {}
        _ => return Err(invalid("invalid KREF thick bounds")),
    }
    if let Some(rgb) = single(RGB)? {
        item_rgb(rgb)?;
    }
    let frames: Vec<_> = feature.values(GENE_PRED_FRAMES).collect();
    let gene_pred_start = single(GENE_PRED_CDS_START)?;
    let gene_pred_end = single(GENE_PRED_CDS_END)?;
    if !frames.is_empty() || gene_pred_start.is_some() || gene_pred_end.is_some() {
        let (Some(blocks), Some(start), Some(end)) = (&blocks, start, end) else {
            return Err(invalid(
                "genePredExt frame evidence requires coding bounds and blocks",
            ));
        };
        gene_pred_frame_evidence(
            &frames,
            gene_pred_start,
            gene_pred_end,
            blocks,
            Interval::new(start, end)?,
            feature.strand,
        )?;
    }
    let origin = single(crate::circular::ORIGIN)?.map(number).transpose()?;
    if origin
        .is_some_and(|n| n == 0 || (feature.interval.start() != 0 && feature.interval.start() != n))
    {
        return Err(invalid("invalid circular fragment origin"));
    }
    if let Some(group) = single(crate::circular::GROUP)? {
        number(group)?;
        if origin.is_none() {
            return Err(invalid("circular group requires an origin"));
        }
    }
    let kind = crate::classify(&feature.kind);
    let unknown = single(UNKNOWN_STOP)?;
    let retained = single(RETAINED_INCLUDED_STOP)?;
    if (unknown.is_some() && retained.is_some())
        || unknown
            .or(retained)
            .is_some_and(|v| v != "true" || kind != crate::FeatureClass::Cds)
        || (single(CDS_MODEL_ATTRIBUTE)?.is_some() && kind != crate::FeatureClass::Cds)
        || (single(CODON_MODEL)?.is_some()
            && !matches!(
                kind,
                crate::FeatureClass::StartCodon | crate::FeatureClass::StopCodon
            ))
        || (single(MULTIPART_OWNER_ATTRIBUTE)?.is_some()
            && !crate::is_gene(&feature.kind)
            && !crate::is_transcript(&feature.kind))
    {
        return Err(invalid(
            "KREF model attribute does not match feature type or value",
        ));
    }
    Ok(())
}
