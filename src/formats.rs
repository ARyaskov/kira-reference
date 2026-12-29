//! Interchange formats for block annotations and reference dictionaries.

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

/// Write one checked, zero-based BED3 interval.
pub fn write_bed3(contig: &str, interval: Interval, mut output: impl Write) -> Result<(), Error> {
    writeln!(
        output,
        "{}\t{}\t{}",
        token(contig)?,
        interval.start(),
        interval.end()
    )?;
    Ok(())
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

fn item_rgb(value: &str) -> Result<&str, Error> {
    if value == "0" {
        return Ok(value);
    }
    let channels = numbers(value)?;
    if value.ends_with(',') || channels.len() != 3 || channels.iter().any(|&channel| channel > 255)
    {
        return Err(invalid(
            "BED itemRgb must be 0 or three color channels in 0..255",
        ));
    }
    Ok(value)
}

/// Parse one BED12 feature with validated half-open block coordinates.
pub fn parse_bed12(line: &str) -> Result<Feature, Error> {
    let fields = line.split('\t').collect::<Vec<_>>();
    let [
        contig,
        start,
        end,
        name,
        score,
        strand,
        thick_start,
        thick_end,
        rgb,
        count,
        sizes,
        offsets,
    ] = fields.as_slice()
    else {
        return Err(invalid("expected twelve BED columns"));
    };
    let interval = Interval::new(number(start)?, number(end)?)?;
    let thick = Interval::new(number(thick_start)?, number(thick_end)?)?;
    let score = number(score)?;
    if score > 1000 || thick.start() < interval.start() || thick.end() > interval.end() {
        return Err(invalid("invalid BED12 score or thick bounds"));
    }
    let starts = numbers(offsets)?
        .into_iter()
        .map(|offset| {
            interval
                .start()
                .checked_add(offset)
                .ok_or_else(|| invalid("BED block start overflow"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let sizes = numbers(sizes)?;
    if sizes.len() != starts.len() {
        return Err(invalid("BED12 block lists have different lengths"));
    }
    let ends = sizes
        .into_iter()
        .zip(&starts)
        .map(|(size, start)| {
            start
                .checked_add(size)
                .ok_or_else(|| invalid("BED block end overflow"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let blocks = checked_blocks(interval, number(count)?, starts, ends)?;
    let mut attributes = vec![
        single("Name", text_field(name)?),
        single(THICK_START, thick.start()),
        single(THICK_END, thick.end()),
        single(RGB, item_rgb(rgb)?),
    ];
    attributes.extend(block_attributes(&blocks));
    let strand = Strand::parse(strand)?;
    if strand == Strand::Unknown {
        return Err(invalid("BED12 strand must be '+', '-', or '.'"));
    }
    Ok(Feature {
        contig: token(contig)?.into(),
        interval,
        source: "BED".into(),
        kind: "region".into(),
        strand,
        phase: None,
        score: Some(score as f64),
        attributes,
    })
}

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

fn gene_pred_frame_evidence(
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

/// Serialize block annotations as BED12, retaining any imported thick bounds and color.
pub fn write_bed12(feature: &Feature, mut output: impl Write) -> Result<(), Error> {
    let blocks = block_intervals(
        feature.interval,
        feature.values(BLOCK_START).map(Ok),
        feature.values(BLOCK_END).map(Ok),
    )?
    .ok_or_else(|| invalid("BED12 output requires explicit block coordinates"))?;
    let start = feature.interval.start();
    let end = feature.interval.end();
    let sizes = blocks
        .iter()
        .map(|block| block.len().to_string())
        .collect::<Vec<_>>()
        .join(",");
    let starts = blocks
        .iter()
        .map(|block| (block.start() - start).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let name = feature
        .values("Name")
        .next()
        .or(feature.id())
        .unwrap_or(".");
    let score = feature.score.unwrap_or(0.0);
    if !score.is_finite()
        || !(0.0..=1000.0).contains(&score)
        || score.fract() != 0.0
        || feature.strand == Strand::Unknown
    {
        return Err(invalid(
            "feature score or strand cannot be represented in BED12",
        ));
    }
    let thick_start = feature
        .values(THICK_START)
        .next()
        .map(number)
        .transpose()?
        .unwrap_or(start);
    let thick_end = feature
        .values(THICK_END)
        .next()
        .map(number)
        .transpose()?
        .unwrap_or(start);
    if thick_start < start || thick_start > thick_end || thick_end > end {
        return Err(invalid(
            "feature thick bounds cannot be represented in BED12",
        ));
    }
    let rgb = item_rgb(feature.values(RGB).next().unwrap_or("0"))?;
    writeln!(
        output,
        "{}\t{start}\t{end}\t{}\t{score}\t{}\t{thick_start}\t{thick_end}\t{rgb}\t{}\t{sizes}\t{starts}",
        token(&feature.contig)?,
        text_field(name)?,
        feature.strand.symbol(),
        blocks.len(),
    )?;
    Ok(())
}

fn gtf_gene_for_transcript<'a>(
    db: &'a ReferenceDb,
    transcript: FeatureRef<'a>,
) -> Result<&'a str, Error> {
    let parents = direct_owners(db, transcript.id, OwnerKind::Gene)?;
    let Some(&gene) = parents.first() else {
        return Err(invalid(format!(
            "transcript {} requires one logical gene parent for GTF export",
            transcript.id.0
        )));
    };
    let identity = owner_identity(gene)?;
    let gene_id = owner_label(gene, OwnerKind::Gene, false)?;
    for &part in &parents[1..] {
        if owner_identity(part)? != identity
            || owner_label(part, OwnerKind::Gene, false)? != gene_id
        {
            return Err(invalid(format!(
                "transcript {} requires one logical gene parent for GTF export",
                transcript.id.0
            )));
        }
    }
    if individual_group(transcript, "gene_id")?.is_some_and(|given| given != gene_id) {
        return Err(invalid(format!(
            "transcript {} gene_id disagrees with its gene parent",
            transcript.id.0
        )));
    }
    Ok(gene_id)
}

/// Reusable graph-aware writer. Its bounded cache remembers stop conversions
/// for recently used transcripts, without changing physical output row order.
pub struct AnnotationExport<'db> {
    db: &'db ReferenceDb,
    conversions: ConversionCache<'db>,
}

impl<'db> AnnotationExport<'db> {
    pub fn new(db: &'db ReferenceDb) -> Self {
        Self::with_cache_budget(db, crate::cds_interchange::DEFAULT_CACHE_BYTES)
    }

    /// Retain recent conversion plans within an estimated byte budget.
    /// A zero budget keeps only the conversion plan for the current row.
    pub fn with_cache_budget(db: &'db ReferenceDb, bytes: usize) -> Self {
        Self {
            db,
            conversions: ConversionCache::new(db, bytes),
        }
    }

    /// Reject a change in stop convention when the coding boundary is unresolved.
    pub fn require_resolved_stop_conversion(&mut self) {
        self.conversions.require_resolved = true;
    }

    /// Write one physical row as GFF3 using the database's reference policy.
    pub fn write_gff3(
        &mut self,
        row: FeatureRef<'db>,
        mut output: impl Write,
    ) -> Result<(), Error> {
        row.require_origin(self.db)?;
        let db = self.db;
        if !crate::validation::is_cds(row.kind) {
            return row.to_owned()?.write_gff3(output);
        }
        if db
            .genetic_code_resolver()?
            .may_convert_stop_conventions(StopConvention::Included)
        {
            let mut owner = None;
            for parent in db.parents(row.id)? {
                let part = db.feature(parent?)?;
                if !crate::is_transcript(part.kind) {
                    return self
                        .conversions
                        .passthrough(row, StopConvention::Included, true)?
                        .write_gff3(output);
                }
                let identity = owner_identity(part)?;
                if owner.is_some_and(|(_, previous)| previous != identity) {
                    return self
                        .conversions
                        .passthrough(row, StopConvention::Included, true)?
                        .write_gff3(output);
                }
                owner = Some((part, identity));
            }
            if let Some((owner, _)) = owner {
                for feature in self
                    .conversions
                    .convert(row, owner, StopConvention::Included)?
                {
                    feature.write_gff3(&mut output)?;
                }
                return Ok(());
            }
            return self
                .conversions
                .passthrough(row, StopConvention::Included, true)?
                .write_gff3(output);
        }
        self.conversions
            .passthrough(row, StopConvention::Included, false)?
            .write_gff3(output)
    }

    /// Write one physical row as GTF, projecting shared parents to groups.
    pub fn write_gtf(&mut self, row: FeatureRef<'db>, output: impl Write) -> Result<(), Error> {
        row.require_origin(self.db)?;
        write_gtf_with_cache(self.db, &mut self.conversions, row, output)
    }
}

/// Write one reference record in GFF3, incorporating proven GTF stop spans.
/// Reuse an [AnnotationExport] across rows to share conversion plans.
pub fn write_gff3_from_reference(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    output: impl Write,
) -> Result<(), Error> {
    AnnotationExport::new(db).write_gff3(row, output)
}

/// Project the structural parent graph to GTF groups.
/// A feature shared by several transcripts yields one row per transcript.
pub fn write_gtf_from_reference(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    output: impl Write,
) -> Result<(), Error> {
    AnnotationExport::new(db).write_gtf(row, output)
}

fn write_gtf_with_cache<'db>(
    db: &'db ReferenceDb,
    conversions: &mut ConversionCache<'db>,
    row: FeatureRef<'db>,
    mut output: impl Write,
) -> Result<(), Error> {
    let mut pairs = BTreeSet::new();
    let mut conversion_owners = BTreeMap::new();
    let mut codon_model = None;
    if crate::is_gene(row.kind) {
        if db.parents(row.id)?.next().transpose()?.is_some() {
            return Err(invalid("GTF gene rows cannot represent structural parents"));
        }
        if individual_group(row, "transcript_id")?.is_some() {
            return Err(invalid("GTF gene row cannot carry a transcript_id"));
        }
        pairs.insert((owner_label(row, OwnerKind::Gene, false)?, None));
    } else if crate::is_transcript(row.kind) {
        pairs.insert((
            gtf_gene_for_transcript(db, row)?,
            Some(owner_label(row, OwnerKind::Transcript, false)?),
        ));
    } else {
        let mut transcript_owners = BTreeMap::new();
        let owners = if matches!(
            crate::classify(row.kind),
            crate::FeatureClass::StartCodon | crate::FeatureClass::StopCodon
        ) {
            let mut owners = Vec::new();
            for parent in db.parents(row.id)? {
                let part = db.feature(parent?)?;
                if crate::validation::is_cds(part.kind) {
                    let id = crate::transcripts::coding_identifier(part)?
                        .ok_or_else(|| invalid("codon parent requires a CDS identifier"))?;
                    if codon_model.replace(id).is_some_and(|old| old != id) {
                        return Err(invalid("multiple CDS owners for one GTF codon"));
                    }
                    owners.extend(direct_owners(db, part.id, OwnerKind::Transcript)?);
                } else if crate::is_transcript(part.kind) {
                    owners.push(part);
                } else {
                    return Err(invalid("unsupported GTF codon owner"));
                }
            }
            owners
        } else {
            direct_owners(db, row.id, OwnerKind::Transcript)?
        };
        for transcript in owners {
            let tx = owner_label(transcript, OwnerKind::Transcript, false)?;
            let gene = gtf_gene_for_transcript(db, transcript)?;
            let identity = owner_identity(transcript)?;
            if transcript_owners
                .insert(tx, (identity, gene))
                .is_some_and(|previous| previous != (identity, gene))
            {
                return Err(invalid(format!(
                    "feature {} has multiple parent records with transcript_id {tx}",
                    row.id.0
                )));
            }
            pairs.insert((gene, Some(tx)));
            conversion_owners.insert(tx, transcript);
        }
        if pairs.is_empty() {
            return Err(invalid(format!(
                "feature {} requires a transcript parent for GTF export",
                row.id.0
            )));
        }
        let given_gene = individual_group(row, "gene_id")?;
        let given_tx = individual_group(row, "transcript_id")?;
        if !pairs.iter().any(|&(gene, tx)| {
            given_gene.is_none_or(|given| given == gene)
                && given_tx.is_none_or(|given| Some(given) == tx)
        }) {
            return Err(invalid(format!(
                "feature {} group attributes disagree with its parent graph",
                row.id.0
            )));
        }
    }

    for (gene, tx) in pairs {
        let features = if crate::validation::is_cds(row.kind)
            && let Some(owner) = tx.and_then(|tx| conversion_owners.get(tx))
        {
            conversions.convert(row, *owner, StopConvention::Separate)?
        } else {
            vec![row.to_owned()?]
        };
        for mut feature in features {
            if let Some(id) = codon_model {
                feature
                    .attributes
                    .retain(|a| a.key != crate::cds_interchange::CODON_MODEL);
                feature
                    .attributes
                    .push(single(crate::cds_interchange::CODON_MODEL, id));
            }
            // Preserve non-group attributes and their ordering, including repeated values.
            feature.attributes.retain(|attr| {
                !matches!(attr.key.as_str(), "Parent" | "gene_id" | "transcript_id")
            });
            if crate::is_gene(row.kind) {
                if crate::classify(row.kind) == crate::FeatureClass::Pseudogene
                    && !feature.values("pseudo").any(|value| value == "true")
                {
                    feature.attributes.push(single("pseudo", "true"));
                }
                feature.kind = "gene".into();
            }
            if (crate::is_gene(row.kind) || crate::is_transcript(row.kind))
                && logical_parts(db, row)?.len() > 1
                && let Some(id) = individual_group(row, "ID")?
            {
                feature
                    .attributes
                    .retain(|attr| attr.key != MULTIPART_OWNER_ATTRIBUTE);
                feature
                    .attributes
                    .push(single(MULTIPART_OWNER_ATTRIBUTE, id));
            }
            feature.attributes.insert(0, single("gene_id", gene));
            if let Some(tx) = tx {
                feature.attributes.insert(1, single("transcript_id", tx));
            }
            write_gtf(&feature, &mut output)?;
        }
    }
    Ok(())
}

/// Write one GTF record with existing GTF identifiers and attributes.
pub fn write_gtf(feature: &Feature, mut output: impl Write) -> Result<(), Error> {
    if feature.values("Parent").nth(1).is_some() {
        return Err(invalid("multiple GTF parents require graph-aware export"));
    }
    if feature.interval.is_empty() || feature.strand == Strand::Unknown {
        return Err(invalid(
            "feature interval or strand cannot be represented in GTF",
        ));
    }
    if feature.values("gene_id").next().is_none_or(str::is_empty)
        || (!crate::is_gene(&feature.kind)
            && feature
                .values("transcript_id")
                .next()
                .is_none_or(str::is_empty))
    {
        return Err(invalid(
            "GTF export requires gene_id and, for non-gene rows, transcript_id",
        ));
    }
    let phase = match feature.phase {
        None => '.',
        Some(phase @ 0..=2) => char::from(b'0' + phase),
        _ => return Err(invalid("invalid feature phase")),
    };
    writeln!(
        output,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{phase}\t{}",
        token(&feature.contig)?,
        text_field(&feature.source)?,
        text_field(&feature.kind)?,
        feature.interval.start() + 1,
        feature.interval.end(),
        feature.score.map_or(".".into(), |score| score.to_string()),
        feature.strand.symbol(),
        gtf_attributes(feature)?,
    )?;
    Ok(())
}

fn gtf_attributes(feature: &Feature) -> Result<String, Error> {
    let mut output = String::new();
    let mut append = |key: &str, value: &str| -> Result<(), Error> {
        let key = token(key)?;
        if key.contains(['=', ';', '"']) {
            return Err(invalid("attribute key cannot be represented in GTF"));
        }
        if value.chars().any(char::is_control) {
            return Err(invalid("attribute value cannot be represented in GTF"));
        }
        if !output.is_empty() {
            output.push(' ');
        }
        output.push_str(key);
        output.push_str(" \"");
        for symbol in value.chars() {
            if matches!(symbol, '\\' | '"') {
                output.push('\\');
            }
            output.push(symbol);
        }
        output.push_str("\";");
        Ok(())
    };

    let mut add_model_id = None;
    if crate::validation::is_cds(&feature.kind) {
        let model_id = |key: &'static str| -> Result<Option<&str>, Error> {
            let mut values = feature.values(key);
            let first = values.next();
            if let Some(id) = first
                && (id.is_empty() || values.any(|value| value != id))
            {
                return Err(invalid(
                    "conflicting or empty CDS model identifier in GTF export",
                ));
            }
            Ok(first)
        };
        let structural = model_id("ID")?;
        let preserved = model_id(CDS_MODEL_ATTRIBUTE)?;
        match (structural, preserved) {
            (Some(id), Some(other)) if id != other => {
                return Err(invalid(
                    "CDS ID disagrees with its preserved GTF model identifier",
                ));
            }
            (Some(id), None) => add_model_id = Some(id),
            (None, None) => {
                model_id("protein_id")?;
            }
            _ => {}
        }
    }
    for item in &feature.attributes {
        if matches!(item.key.as_str(), "ID" | "Parent") {
            continue;
        }
        for value in &item.values {
            append(&item.key, value)?;
        }
    }
    if let Some(id) = add_model_id {
        append(CDS_MODEL_ATTRIBUTE, id)?;
    }
    Ok(output)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceDictionaryEntry {
    pub name: String,
    pub length: u64,
    pub tags: BTreeMap<String, String>,
}

fn sam_name(value: &str) -> Result<&str, Error> {
    const ALLOWED: &[u8] = b"!#$%&+./:;?@^_|~=-*";
    if value.starts_with(['*', '='])
        || token(value)?
            .bytes()
            .any(|byte| !byte.is_ascii_alphanumeric() && !ALLOWED.contains(&byte))
    {
        return Err(invalid("invalid SAM reference sequence name"));
    }
    Ok(value)
}

/// Read the ordered @SQ records from a SAM dictionary.
pub fn read_sam_dictionary(input: impl BufRead) -> Result<Vec<SequenceDictionaryEntry>, Error> {
    let mut entries = Vec::new();
    let mut names = BTreeSet::new();
    for line in input.lines() {
        let line = line?;
        let Some(fields) = line.strip_prefix("@SQ\t") else {
            if line.is_empty()
                || ["@HD\t", "@RG\t", "@PG\t", "@CO\t"]
                    .iter()
                    .any(|header| line.starts_with(header))
            {
                continue;
            }
            return Err(invalid("invalid SAM dictionary header record"));
        };
        let mut tags = BTreeMap::new();
        for field in fields.split('\t') {
            let (key, value) = field
                .split_once(':')
                .ok_or_else(|| invalid("missing SAM dictionary tag delimiter"))?;
            if key.len() != 2
                || !key.as_bytes()[0].is_ascii_alphabetic()
                || !key.as_bytes()[1].is_ascii_alphanumeric()
                || text_field(value).is_err()
                || tags.insert(key.to_owned(), value.to_owned()).is_some()
            {
                return Err(invalid("invalid or repeated SAM dictionary tag"));
            }
        }
        let name = tags
            .remove("SN")
            .ok_or_else(|| invalid("missing SAM dictionary SN"))?;
        if !names.insert(sam_name(&name)?.to_owned()) {
            return Err(invalid("duplicate SAM reference name"));
        }
        let length = number(
            &tags
                .remove("LN")
                .ok_or_else(|| invalid("missing SAM dictionary LN"))?,
        )?;
        if !(1..=i32::MAX as u64).contains(&length) {
            return Err(invalid("SAM reference length outside 1..2147483647"));
        }
        if let Some(aliases) = tags.get("AN") {
            for alias in aliases.split(',') {
                if !names.insert(sam_name(alias)?.to_owned()) {
                    return Err(invalid("duplicate SAM reference name or alias"));
                }
            }
        }
        if let Some(digest) = tags.get("M5")
            && (digest.len() != 32 || !digest.bytes().all(|byte| byte.is_ascii_hexdigit()))
        {
            return Err(invalid("SAM dictionary M5 requires 32 hexadecimal digits"));
        }
        entries.push(SequenceDictionaryEntry { name, length, tags });
    }
    if entries.is_empty() {
        return Err(invalid("SAM dictionary contains no sequence records"));
    }
    Ok(entries)
}

/// Export the original FASTA dictionary from a checksummed KREF manifest.
/// Use semantic verification separately to audit the sequence payload.
pub fn write_reference_dictionary(db: &ReferenceDb, mut output: impl Write) -> Result<(), Error> {
    let manifest = db.manifest_view()?;
    let mut lengths = BTreeMap::new();
    for row in db.contigs() {
        let (name, length) = row?;
        if let Some(length) = length
            && lengths.insert(name, length).is_some()
        {
            return Err(invalid("duplicate KREF dictionary entry"));
        }
    }
    if lengths.is_empty() {
        return Err(invalid("missing FASTA dictionary in KREF"));
    }
    for item in manifest.rows()? {
        let item = item?;
        let name = sam_name(item.name.as_ref())?;
        let length = lengths
            .remove(name)
            .ok_or_else(|| invalid("duplicate or unknown manifest sequence"))?;
        let m5 = &item.m5;
        if !(1..=i32::MAX as u64).contains(&length)
            || item.length != length
            || m5.len() != 32
            || !m5.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err(invalid(format!("invalid sequence identity for {name}")));
        }
    }
    if !lengths.is_empty() {
        return Err(invalid("incomplete KREF dictionary"));
    }
    writeln!(output, "@HD\tVN:1.6\tSO:unsorted")?;
    for item in manifest.rows()? {
        let item = item?;
        let (name, length, m5) = (item.name, item.length, item.m5);
        writeln!(output, "@SQ\tSN:{name}\tLN:{length}\tM5:{m5}")?;
    }
    Ok(())
}

/// Write a minimal SAM sequence dictionary in the caller's supplied order.
pub fn write_sam_dictionary<'a>(
    contigs: impl IntoIterator<Item = (&'a str, u64)>,
    mut output: impl Write,
) -> Result<(), Error> {
    let mut names = BTreeSet::new();
    writeln!(output, "@HD\tVN:1.6\tSO:unsorted")?;
    for (name, length) in contigs {
        if !names.insert(sam_name(name)?) || !(1..=i32::MAX as u64).contains(&length) {
            return Err(invalid(
                "duplicate SAM name or unrepresentable reference length",
            ));
        }
        writeln!(output, "@SQ\tSN:{name}\tLN:{length}")?;
    }
    if names.is_empty() {
        return Err(invalid("reference contains no sequence lengths"));
    }
    Ok(())
}

/// Required agreement between an external SAM dictionary and the reference.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum DictionaryMode {
    /// Validate the supplied subset by name and length.
    #[default]
    Subset,
    /// Require the complete set, regardless of order.
    Exact,
    /// Require the complete set in original FASTA order.
    Ordered,
    /// Require the complete set and an M5 digest for each entry.
    Sequence,
}

impl DictionaryMode {
    pub const fn checks(self) -> &'static str {
        match self {
            Self::Subset => "subset names and lengths",
            Self::Exact => "complete names and lengths",
            Self::Ordered => "complete names, lengths and FASTA order",
            Self::Sequence => "complete names, lengths and M5 digests",
        }
    }
}

/// Compare each dictionary entry with the reference using name and length.
pub fn check_sam_dictionary(
    db: &ReferenceDb,
    entries: &[SequenceDictionaryEntry],
) -> Result<(), Error> {
    let names = crate::interop::ReferenceNames::from_reference(db)?;
    map_sam_dictionary(db, &names, entries, DictionaryMode::Subset)?;
    Ok(())
}

/// Validate the dictionary and return canonical names in external reference ID order.
pub fn map_sam_dictionary<'a>(
    db: &ReferenceDb,
    names: &'a crate::interop::ReferenceNames,
    entries: &[SequenceDictionaryEntry],
    mode: DictionaryMode,
) -> Result<Vec<&'a str>, Error> {
    if !std::sync::Arc::ptr_eq(&db.origin, &names.origin) {
        return Err(invalid("contig names belong to a different reference"));
    }
    let mapping =
        names.map_dictionary(entries.iter().map(|row| (row.name.as_str(), row.length)))?;
    if mode == DictionaryMode::Subset {
        return Ok(mapping);
    }
    let mut remaining = db
        .contigs()
        .filter_map(|result| {
            result
                .map(|(name, length)| length.map(|n| (name, n)))
                .transpose()
        })
        .collect::<Result<BTreeMap<_, _>, _>>()?;
    for (name, entry) in mapping.iter().zip(entries) {
        if remaining.remove(name) != Some(entry.length) {
            return Err(invalid(format!(
                "dictionary contig {name} disagrees with reference"
            )));
        }
    }
    if let Some((name, _)) = remaining.first_key_value() {
        return Err(invalid(format!(
            "dictionary is missing reference contig {name}"
        )));
    }
    match mode {
        DictionaryMode::Subset | DictionaryMode::Exact => {}
        DictionaryMode::Ordered | DictionaryMode::Sequence => {
            let mut missing: BTreeMap<_, _> = mapping.iter().copied().zip(entries).collect();
            for (index, row) in db.manifest_view()?.rows()?.enumerate() {
                let row = row?;
                let name = row.name.as_ref();
                let entry = missing
                    .remove(name)
                    .ok_or_else(|| invalid("duplicate or unknown manifest sequence"))?;
                if mode == DictionaryMode::Ordered {
                    if mapping.get(index).copied() != Some(name) {
                        return Err(invalid(format!("dictionary order disagrees at {name}")));
                    }
                } else {
                    let actual = entry.tags.get("M5").ok_or_else(|| {
                        invalid(format!("missing dictionary M5 for {}", entry.name))
                    })?;
                    if row.length != entry.length || !row.m5.eq_ignore_ascii_case(actual) {
                        return Err(invalid(format!(
                            "dictionary M5 or length disagrees at {name}"
                        )));
                    }
                }
            }
            if !missing.is_empty() || entries.is_empty() {
                return Err(invalid("missing or incomplete FASTA identity manifest"));
            }
        }
    }
    Ok(mapping)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblySequence {
    pub sequence_name: String,
    pub role: String,
    pub assigned_molecule: Option<String>,
    pub molecule_type: Option<String>,
    pub genbank: Option<String>,
    pub relationship: String,
    pub refseq: Option<String>,
    pub assembly_unit: String,
    pub length: u64,
    pub ucsc_name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyReport {
    pub metadata: BTreeMap<String, String>,
    pub sequences: Vec<AssemblySequence>,
}

fn report_value(value: &str) -> Option<String> {
    (!value.is_empty() && !value.eq_ignore_ascii_case("na")).then(|| value.into())
}

/// Read a ten-column NCBI assembly report without conflating differing GenBank and RefSeq records.
pub fn read_assembly_report(input: impl BufRead) -> Result<AssemblyReport, Error> {
    let mut report = AssemblyReport {
        metadata: BTreeMap::new(),
        sequences: Vec::new(),
    };
    for line in input.lines() {
        let line = line?;
        if let Some(comment) = line.strip_prefix('#') {
            if let Some((key, value)) = comment.trim().split_once(": ") {
                report
                    .metadata
                    .insert(key.trim().into(), value.trim().into());
            }
        } else if !line.trim().is_empty() {
            let fields = line.split('\t').collect::<Vec<_>>();
            let [
                sequence,
                role,
                molecule,
                molecule_type,
                genbank,
                relationship,
                refseq,
                unit,
                length,
                ucsc,
            ] = fields.as_slice()
            else {
                return Err(invalid("NCBI assembly report requires ten fields"));
            };
            let length = number(length)?;
            if length == 0 {
                return Err(invalid("NCBI assembly sequence length must be positive"));
            }
            report.sequences.push(AssemblySequence {
                sequence_name: token(sequence)?.into(),
                role: token(role)?.into(),
                assigned_molecule: report_value(molecule),
                molecule_type: report_value(molecule_type),
                genbank: report_value(genbank),
                relationship: token(relationship)?.into(),
                refseq: report_value(refseq),
                assembly_unit: text_field(unit)?.into(),
                length,
                ucsc_name: report_value(ucsc),
            });
        }
    }
    if report.sequences.is_empty() {
        return Err(invalid("NCBI assembly report contains no sequence rows"));
    }
    Ok(report)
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
