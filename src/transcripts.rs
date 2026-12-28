//! Strand-aware transcript and coding sequence extraction from human reference annotations.

use crate::{
    Error, FeatureId, FeatureRef, Interval, ReferenceDb,
    annotation::Strand,
    invalid,
    projection::TranscriptProjection,
    validation::{SequenceAlphabet, cds_phase, contains, is_cds, is_exon},
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum GeneticCode {
    #[default]
    Standard,
    VertebrateMitochondrial,
}

impl TryFrom<u8> for GeneticCode {
    type Error = Error;

    fn try_from(code: u8) -> Result<Self, Error> {
        match code {
            1 => Ok(Self::Standard),
            2 => Ok(Self::VertebrateMitochondrial),
            _ => Err(invalid(format!(
                "unsupported genetic code {code}; supported codes are 1 and 2"
            ))),
        }
    }
}

impl GeneticCode {
    pub(crate) fn amino_acid(self, codon: [u8; 3]) -> u8 {
        let first = codon[0].to_ascii_uppercase();
        let second = codon[1].to_ascii_uppercase();
        let third = codon[2].to_ascii_uppercase();
        let index = |base| b"TCAG".iter().position(|&symbol| symbol == base);
        if let (Some(a), Some(b), Some(c)) = (index(first), index(second), index(third)) {
            // The NCBI tables enumerate codons with T, C, A and G in each position.
            let table = match self {
                Self::Standard => {
                    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
                }
                Self::VertebrateMitochondrial => {
                    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"
                }
            };
            table[a * 16 + b * 4 + c]
        } else {
            b'X'
        }
    }

    pub(crate) fn is_start(self, codon: [u8; 3]) -> bool {
        let codon = codon.map(|base| base.to_ascii_uppercase());
        match self {
            Self::Standard => matches!(&codon, b"ATG" | b"CTG" | b"TTG"),
            Self::VertebrateMitochondrial => {
                matches!(&codon, b"ATT" | b"ATC" | b"ATA" | b"ATG" | b"GTG")
            }
        }
    }
}

/// Spliced DNA in the order of transcription, with lowercase masking retained.
pub fn transcript_sequence(db: &ReferenceDb, transcript: FeatureId) -> Result<Vec<u8>, Error> {
    let projection = TranscriptProjection::from_reference(db, transcript)?;
    let segments = projection.transcript_to_genomic(Interval::new(0, projection.len())?)?;
    let mut sequence = Vec::new();
    for segment in segments {
        append_span(
            db,
            projection.contig,
            segment.genomic,
            projection.strand,
            &mut sequence,
        )?;
    }
    Ok(sequence)
}

#[derive(Debug)]
pub struct CodingSequence {
    /// CDS segments in transcript order, including any leading or trailing partial codon.
    pub bases: Vec<u8>,
    /// Number of leading bases before the first complete codon.
    pub phase: u8,
    /// Genetic code from the annotation, if supplied.
    pub genetic_code: Option<GeneticCode>,
    /// Partial or otherwise incomplete CDS annotation.
    pub partial: bool,
    pub completeness: CdsCompleteness,
    recoding: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TranslationOptions {
    pub code: Option<GeneticCode>,
    pub allow_partial: bool,
}

/// Locations where CDS completeness is uncertain or explicitly partial.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct CdsCompleteness {
    pub five_prime_partial: bool,
    pub three_prime_partial: bool,
    pub internal_gap: bool,
    pub unspecified_partial: bool,
}

impl CdsCompleteness {
    fn is_partial(self) -> bool {
        self.five_prime_partial
            || self.three_prime_partial
            || self.internal_gap
            || self.unspecified_partial
    }

    fn add_cds(&mut self, row: FeatureRef<'_>, first: bool, last: bool) -> Result<(), Error> {
        let lower = row.values("start_range").next().transpose()?.is_some();
        let upper = row.values("end_range").next().transpose()?.is_some();
        let (five, three) = if row.strand == Strand::Reverse {
            (upper, lower)
        } else {
            (lower, upper)
        };
        self.five_prime_partial |= first && five;
        self.three_prime_partial |= last && three;
        self.internal_gap |= (five && !first) || (three && !last);
        let generic = row.values("partial").next().transpose()? == Some("true");
        self.unspecified_partial |= generic;
        self.add_tags(row)
    }

    fn add_tags(&mut self, row: FeatureRef<'_>) -> Result<(), Error> {
        for value in row.values("tag") {
            match value? {
                "cds_start_NF" => self.five_prime_partial = true,
                "cds_end_NF" => self.three_prime_partial = true,
                _ => {}
            }
        }
        Ok(())
    }
}

fn recoding(row: FeatureRef<'_>) -> Result<bool, Error> {
    for name in ["transl_except", "exception"] {
        if row.values(name).next().transpose()?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

fn annotated_code(row: FeatureRef<'_>, current: &mut Option<GeneticCode>) -> Result<(), Error> {
    for value in row.values("transl_table") {
        let id = value?
            .parse::<u8>()
            .map_err(|_| invalid("invalid transl_table attribute"))?;
        let code = GeneticCode::try_from(id)?;
        if current.is_some_and(|previous| previous != code) {
            return Err(invalid("conflicting transl_table annotations"));
        }
        *current = Some(code);
    }
    Ok(())
}

/// One annotated coding model within a transcript, in transcription order.
pub struct CodingModel<'a> {
    /// Structural CDS ID, preserved GTF model ID, or protein identifier.
    pub id: Option<&'a str>,
    /// Segments in transcription order.
    pub segments: Vec<FeatureRef<'a>>,
}

fn coding_identifier(row: FeatureRef<'_>) -> Result<Option<&str>, Error> {
    let identifier = |attribute: &'static str| -> Result<Option<&str>, Error> {
        let mut ids = row.values(attribute);
        let first = ids.next().transpose()?;
        if let Some(id) = first
            && (id.is_empty() || ids.any(|value| !matches!(value, Ok(other) if other == id)))
        {
            return Err(invalid("CDS segment has an ambiguous model identifier"));
        }
        Ok(first)
    };
    let structural = identifier("ID")?;
    let preserved = identifier(crate::annotation::CDS_MODEL_ATTRIBUTE)?;
    if let (Some(id), Some(other)) = (structural, preserved)
        && id != other
    {
        return Err(invalid(
            "CDS ID disagrees with its preserved GTF model identifier",
        ));
    }
    match structural.or(preserved) {
        Some(id) => Ok(Some(id)),
        None => identifier("protein_id"),
    }
}

/// Resolve direct CDS children into independent models.
/// Unidentified segments form one model when the transcript has no identified segments.
pub fn coding_models<'a>(
    db: &'a ReferenceDb,
    transcript: FeatureRef<'a>,
) -> Result<Vec<CodingModel<'a>>, Error> {
    let mut grouped = BTreeMap::<_, Vec<_>>::new();
    for id in db.children(transcript.id)? {
        let row = db.feature(id?)?;
        if is_cds(row.kind) {
            grouped
                .entry(coding_identifier(row)?)
                .or_default()
                .push(row);
        }
    }
    if grouped.len() > 1 && grouped.contains_key(&None) {
        return Err(invalid(
            "cannot assign unidentified CDS segments alongside identified coding models",
        ));
    }
    Ok(grouped
        .into_iter()
        .map(|(id, mut segments)| {
            segments.sort_unstable_by_key(|row| row.interval);
            if transcript.strand == Strand::Reverse {
                segments.reverse();
            }
            CodingModel { id, segments }
        })
        .collect())
}

fn select_model<'a>(
    models: Vec<CodingModel<'a>>,
    model_id: Option<&str>,
) -> Result<CodingModel<'a>, Error> {
    if let Some(id) = model_id {
        return models
            .into_iter()
            .find(|model| model.id == Some(id))
            .ok_or_else(|| invalid(format!("no coding model with identifier {id}")));
    }
    match models.len() {
        0 => Err(invalid("transcript has no direct CDS segments")),
        1 => Ok(models.into_iter().next().unwrap()),
        _ => {
            let names: Vec<_> = models.iter().filter_map(|model| model.id).collect();
            Err(invalid(format!(
                "transcript has multiple coding models ({}); select one explicitly",
                names.join(", ")
            )))
        }
    }
}

/// Reconstruct the single unambiguous CDS of an annotated transcript.
pub fn coding_sequence(db: &ReferenceDb, id: FeatureId) -> Result<CodingSequence, Error> {
    coding_sequence_for(db, id, None)
}

/// Reconstruct the selected CDS of an annotated transcript.
pub fn coding_sequence_for(
    db: &ReferenceDb,
    id: FeatureId,
    model_id: Option<&str>,
) -> Result<CodingSequence, Error> {
    let transcript = db.feature(id)?;
    if !crate::is_transcript(transcript.kind)
        || !matches!(transcript.strand, Strand::Forward | Strand::Reverse)
    {
        return Err(invalid(
            "CDS extraction requires a transcript with a known strand",
        ));
    }
    let models = coding_models(db, transcript)?;
    if models.is_empty()
        && model_id.is_none()
        && let Some(spans) = crate::formats::gene_pred_coding_spans(transcript)?
    {
        if spans.is_empty() {
            return Err(invalid("genePred/refFlat transcript is noncoding"));
        }
        let mut bases = Vec::new();
        for span in spans {
            append_span(db, transcript.contig, span, transcript.strand, &mut bases)?;
        }
        let mut genetic_code = None;
        annotated_code(transcript, &mut genetic_code)?;
        let mut completeness = CdsCompleteness::default();
        completeness.add_tags(transcript)?;
        return Ok(CodingSequence {
            bases,
            phase: 0,
            genetic_code,
            partial: completeness.is_partial(),
            completeness,
            recoding: recoding(transcript)?,
        });
    }
    let model = select_model(models, model_id)?;
    sequence_for_model(db, transcript, model)
}

pub(crate) fn sequence_for_model(
    db: &ReferenceDb,
    transcript: FeatureRef<'_>,
    model: CodingModel<'_>,
) -> Result<CodingSequence, Error> {
    let id = transcript.id;
    let rows = model.segments;
    let phase = cds_phase(&rows)?.ok_or_else(|| invalid("coding model has no segments"))?;
    let mut genetic_code = None;
    annotated_code(transcript, &mut genetic_code)?;
    let mut completeness = CdsCompleteness {
        five_prime_partial: phase != 0,
        ..Default::default()
    };
    completeness.add_tags(transcript)?;
    let mut has_recoding = recoding(transcript)?;
    let mut has_exons = false;
    for child in db.children(id)? {
        let row = db.feature(child?)?;
        has_exons |= is_exon(row.kind);
        has_recoding |= matches!(row.kind, "Selenocysteine" | "selenocysteine" | "SO:0001455");
    }
    let projection = if has_exons {
        Some(TranscriptProjection::from_reference(db, id)?)
    } else {
        None
    };
    let mut sequence = Vec::new();
    let mut previous: Option<Interval> = None;
    let segment_count = rows.len();
    for (index, row) in rows.into_iter().enumerate() {
        if !contains(transcript, row) || transcript.strand != row.strand {
            return Err(invalid(
                "CDS segment falls outside the transcript locus or strand",
            ));
        }
        if previous.is_some_and(|interval| interval.overlaps(row.interval)) {
            return Err(invalid(
                "overlapping CDS segments require biological reconciliation",
            ));
        }
        if projection.as_ref().is_some_and(|projection| {
            projection
                .genomic_to_transcript(row.interval)
                .iter()
                .map(|segment| segment.genomic.len())
                .sum::<u64>()
                != row.interval.len()
        }) {
            return Err(invalid(
                "CDS segment includes bases outside its transcript exons",
            ));
        }
        annotated_code(row, &mut genetic_code)?;
        completeness.add_cds(row, index == 0, index + 1 == segment_count)?;
        has_recoding |= recoding(row)?;
        append_span(db, row.contig, row.interval, row.strand, &mut sequence)?;
        previous = Some(row.interval);
    }
    // NCBI may repeat partial=true across all segments, with ranges at the affected boundaries.
    if completeness.five_prime_partial
        || completeness.three_prime_partial
        || completeness.internal_gap
    {
        completeness.unspecified_partial = false;
    }
    Ok(CodingSequence {
        bases: sequence,
        phase,
        genetic_code,
        partial: completeness.is_partial(),
        completeness,
        recoding: has_recoding,
    })
}

impl CodingSequence {
    pub(crate) fn has_recoding(&self) -> bool {
        self.recoding
    }

    /// Translate complete triplets. Stops are represented by '*', ambiguous
    /// codons by 'X'. A separately annotated GTF stop codon is not appended.
    pub fn translate(&self, options: TranslationOptions) -> Result<Vec<u8>, Error> {
        if self.recoding {
            return Err(invalid(
                "annotated recoding exception requires a dedicated interpreter",
            ));
        }
        if options
            .code
            .zip(self.genetic_code)
            .is_some_and(|(a, b)| a != b)
        {
            return Err(invalid("selected genetic code disagrees with transl_table"));
        }
        let code = options.code.or(self.genetic_code).unwrap_or_default();
        let coding = self
            .bases
            .get(usize::from(self.phase)..)
            .ok_or_else(|| invalid("CDS is shorter than its initial phase"))?;
        if coding.len() < 3 {
            return Err(invalid("CDS contains no complete codon"));
        }
        if self.completeness.internal_gap {
            return Err(invalid("internal CDS gap prevents reliable translation"));
        }
        let complete_start = !self.completeness.five_prime_partial
            && !self.completeness.unspecified_partial
            && self.phase == 0;
        if !options.allow_partial && (self.partial || !coding.len().is_multiple_of(3)) {
            return Err(invalid("partial CDS requires explicit allow_partial"));
        }
        let mut protein = Vec::with_capacity(coding.len() / 3);
        for (index, &codon) in coding.as_chunks::<3>().0.iter().enumerate() {
            let amino_acid = if index == 0 && complete_start {
                if !code.is_start(codon) {
                    return Err(invalid(
                        "complete CDS does not begin with a supported start codon",
                    ));
                }
                b'M'
            } else {
                code.amino_acid(codon)
            };
            protein.push(amino_acid);
        }
        if protein[..protein.len() - 1].contains(&b'*') {
            return Err(invalid("CDS translation contains an internal stop codon"));
        }
        Ok(protein)
    }
}

pub(crate) fn append_span(
    db: &ReferenceDb,
    contig: &str,
    span: Interval,
    strand: Strand,
    output: &mut Vec<u8>,
) -> Result<(), Error> {
    let mut buf = Vec::new();
    db.copy_sequence(contig, span, &mut buf)?;
    let bases = buf.as_slice();
    if bases
        .iter()
        .any(|&base| !SequenceAlphabet::Dna.accepts(base))
    {
        return Err(invalid(
            "transcript extraction requires an IUPAC DNA reference",
        ));
    }
    output
        .try_reserve(bases.len())
        .map_err(|_| invalid("cannot allocate spliced sequence"))?;
    if strand == Strand::Reverse {
        for &base in bases.iter().rev() {
            output.push(complement(base)?);
        }
    } else {
        output.extend_from_slice(bases);
    }
    Ok(())
}

fn complement(base: u8) -> Result<u8, Error> {
    let symbol = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        b'N' => b'N',
        _ => return Err(invalid("unsupported DNA symbol in transcript")),
    };
    Ok(if base.is_ascii_lowercase() {
        symbol.to_ascii_lowercase()
    } else {
        symbol
    })
}
