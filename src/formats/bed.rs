//! BED block and coordinate interchange.

use super::*;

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

pub(super) fn item_rgb(value: &str) -> Result<&str, Error> {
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
