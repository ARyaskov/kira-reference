//! Collect model-specific exception evidence.

use super::*;

pub(super) fn collect_cds_selenocysteine(
    db: &ReferenceDb,
    segments: &[FeatureRef<'_>],
    evidence: &mut Vec<FeatureId>,
) -> Result<(), Error> {
    for segment in segments {
        for child in db.children(segment.id)? {
            let row = db.feature(child?)?;
            if classify(row.kind) == FeatureClass::Selenocysteine {
                evidence.push(row.id);
            }
        }
    }
    Ok(())
}

pub(super) fn coding_exceptions<'a>(
    db: &ReferenceDb,
    rows: impl Iterator<Item = FeatureRef<'a>>,
    selenocysteine: Vec<FeatureId>,
) -> Result<ExceptionAnnotations, Error> {
    use CodingException::*;
    let mut exceptions = ExceptionAnnotations::default();
    for id in selenocysteine {
        exceptions.insert(Selenocysteine, id);
        let row = db.feature(id)?;
        exceptions.recoding.sec_features.push(SecFragment {
            id: row.values("ID").next().transpose()?.map(str::to_owned),
            contig: row.contig.to_owned(),
            span: row.interval,
            strand: row.strand,
        });
        exceptions.recoding.unmatched_sec = true;
    }
    for row in rows {
        for value in row.values("exception") {
            let value = value?;
            if value.is_empty() || value == "false" {
                continue;
            }
            let kind = match value {
                "ribosomal slippage" => RibosomalSlippage,
                "rearrangement required for product" => Rearrangement,
                "unclassified transcription discrepancy" => TranscriptionDiscrepancy,
                "unclassified translation discrepancy" => TranslationDiscrepancy,
                "annotated by transcript or proteomic data" => ProductEvidence,
                _ => Unknown,
            };
            exceptions.insert(kind, row.id);
        }
        if is_pseudogenic(row)? {
            exceptions.insert(Pseudogene, row.id);
        }
        for value in row.values("transl_except") {
            let kind = if classify(row.kind) == FeatureClass::Cds {
                CodonOverride
            } else {
                MisplacedCodonOverride
            };
            exceptions.insert(kind, row.id);
            exceptions.recoding.collect(row, value?);
        }
    }
    Ok(exceptions)
}

/// Position-specific annotation applied to a complete codon.
#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub struct CodonOverrideEvidence {
    /// One-based position in the translated product, including terminal stops.
    pub codon: usize,
    /// One-based genomic positions in transcription order.
    pub genomic_positions: Vec<u64>,
    pub amino_acid: char,
    pub annotation_rows: Vec<u64>,
}

impl CodonOverrideEvidence {
    pub(crate) fn accepts(&self, triplet: [u8; 3]) -> bool {
        match self.amino_acid {
            'U' => triplet.eq_ignore_ascii_case(b"TGA"),
            'O' => triplet.eq_ignore_ascii_case(b"TAG"),
            _ => true,
        }
    }
}

#[derive(Debug)]
struct ParsedOverride {
    genomic_positions: Vec<u64>,
    strand: Strand,
    amino_acid: char,
    row: FeatureId,
}

#[derive(Debug)]
pub(crate) struct CodonOverrideIssue {
    pub(crate) row: FeatureId,
    pub(crate) message: &'static str,
}

#[derive(Debug)]
struct SecFragment {
    id: Option<String>,
    contig: String,
    span: Interval,
    strand: Strand,
}

#[derive(Debug, Default)]
pub(crate) struct CodonOverrides {
    parsed: Vec<ParsedOverride>,
    sec_features: Vec<SecFragment>,
    unmatched_sec: bool,
    pub(crate) resolved: BTreeMap<usize, CodonOverrideEvidence>,
    pub(crate) issues: Vec<CodonOverrideIssue>,
}

impl CodonOverrides {
    fn collect(&mut self, row: FeatureRef<'_>, text: &str) {
        let parsed = if classify(row.kind) == FeatureClass::Cds {
            parse_override(text, row.id)
        } else {
            Err("transl_except is only supported on a CDS row")
        };
        match parsed {
            Ok(parsed) => self.parsed.push(parsed),
            Err(message) => self.issues.push(CodonOverrideIssue {
                row: row.id,
                message,
            }),
        }
    }

    /// Count an attribute whose syntax is valid but geometry remains unchecked.
    pub(crate) fn pending(&self) -> usize {
        self.parsed.len()
    }

    pub(crate) fn resolve(&mut self, coding: &CodingModel<'_>, phase: u8) {
        let mut conflicts = BTreeSet::new();
        for parsed in std::mem::take(&mut self.parsed) {
            let row = parsed.row;
            let Some(index) = codon_index(&parsed, coding, phase) else {
                self.issues.push(CodonOverrideIssue {
                    row,
                    message: "transl_except must cover exactly one in-frame codon of the CDS on its strand",
                });
                continue;
            };
            if conflicts.contains(&index) {
                self.issues.push(CodonOverrideIssue {
                    row,
                    message: "conflicting transl_except replacements for one codon",
                });
                continue;
            }
            match self.resolved.entry(index) {
                std::collections::btree_map::Entry::Vacant(slot) => {
                    slot.insert(CodonOverrideEvidence {
                        codon: index + 1,
                        genomic_positions: parsed.genomic_positions,
                        amino_acid: parsed.amino_acid,
                        annotation_rows: vec![row.0],
                    });
                }
                std::collections::btree_map::Entry::Occupied(mut slot)
                    if slot.get().amino_acid == parsed.amino_acid =>
                {
                    let rows = &mut slot.get_mut().annotation_rows;
                    if let Err(index) = rows.binary_search(&row.0) {
                        rows.insert(index, row.0);
                    }
                }
                std::collections::btree_map::Entry::Occupied(slot) => {
                    slot.remove();
                    conflicts.insert(index);
                    self.issues.push(CodonOverrideIssue {
                        row,
                        message: "conflicting transl_except replacements for one codon",
                    });
                }
            }
        }
        let fragments = std::mem::take(&mut self.sec_features);
        self.unmatched_sec = !sec_fragments_match(&fragments, coding, &self.resolved);
    }
}

fn sec_fragments_match(
    fragments: &[SecFragment],
    coding: &CodingModel<'_>,
    overrides: &BTreeMap<usize, CodonOverrideEvidence>,
) -> bool {
    if fragments.is_empty() {
        return true;
    }
    let Some(anchor) = coding.segments.first() else {
        return false;
    };
    // Use the GFF3 ID when available. Anonymous fragments can only group
    // within the same projected codon.
    let mut identified = BTreeMap::new();
    let mut anonymous = BTreeMap::new();
    for fragment in fragments {
        if fragment.contig != anchor.contig || fragment.strand != anchor.strand {
            return false;
        }
        let length = fragment.span.len();
        if !(1..=3).contains(&length) {
            return false;
        }
        let Some((codon, mask)) = overrides
            .values()
            .filter(|evidence| evidence.amino_acid == 'U')
            .find_map(|evidence| {
                let mut mask = 0u8;
                for (index, &position) in evidence.genomic_positions.iter().enumerate() {
                    if fragment.span.start() < position && position <= fragment.span.end() {
                        mask |= 1 << index;
                    }
                }
                (u64::from(mask.count_ones()) == length).then_some((evidence.codon, mask))
            })
        else {
            return false;
        };
        if let Some(id) = &fragment.id {
            let (assigned, covered) = identified.entry(id).or_insert((codon, 0u8));
            if *assigned != codon {
                return false;
            }
            *covered |= mask;
        } else {
            *anonymous.entry(codon).or_insert(0u8) |= mask;
        }
    }
    identified.values().all(|&(_, mask)| mask == 0b111)
        && anonymous.values().all(|&mask| mask == 0b111)
}

fn parse_override(text: &str, row: FeatureId) -> Result<ParsedOverride, &'static str> {
    let (location, amino_acid) = text
        .trim()
        .strip_prefix("(pos:")
        .and_then(|text| text.strip_suffix(')'))
        .and_then(|text| text.rsplit_once(",aa:"))
        .ok_or("invalid transl_except syntax, expected (pos:location,aa:amino_acid)")?;
    let amino_acid = match amino_acid.trim() {
        "Ala" => 'A',
        "Arg" => 'R',
        "Asn" => 'N',
        "Asp" => 'D',
        "Cys" => 'C',
        "Gln" => 'Q',
        "Glu" => 'E',
        "Gly" => 'G',
        "His" => 'H',
        "Ile" => 'I',
        "Leu" => 'L',
        "Lys" => 'K',
        "Met" => 'M',
        "Phe" => 'F',
        "Pro" => 'P',
        "Ser" => 'S',
        "Thr" => 'T',
        "Trp" => 'W',
        "Tyr" => 'Y',
        "Val" => 'V',
        "Sec" => 'U',
        "Pyl" => 'O',
        "OTHER" => 'X',
        "TERM" => '*',
        _ => return Err("unsupported transl_except amino acid"),
    };
    // A short TERM is resolved against the last in-frame genomic fragment.
    // Do not invent coordinates for the untemplated adenines.
    let mut positions = [(0, Strand::Unknown); 3];
    let mut used = 0;
    parse_location(location, &mut positions, &mut used, 0)
        .ok_or("invalid or unsupported transl_except genomic location")?;
    let strand = positions[0].1;
    if used == 0
        || (used != 3 && amino_acid != '*')
        || positions[..used]
            .iter()
            .any(|&(_, actual)| actual != strand)
    {
        return Err("transl_except has an invalid length or strand");
    }
    Ok(ParsedOverride {
        genomic_positions: positions[..used].iter().map(|x| x.0).collect(),
        strand,
        amino_acid,
        row,
    })
}

fn parse_location(
    text: &str,
    positions: &mut [(u64, Strand); 3],
    used: &mut usize,
    depth: u8,
) -> Option<()> {
    if depth > 4 {
        return None;
    }
    let text = text.trim();
    if let Some(inner) = text
        .strip_prefix("complement(")
        .and_then(|text| text.strip_suffix(')'))
    {
        let start = *used;
        parse_location(inner, positions, used, depth + 1)?;
        positions[start..*used].reverse();
        for (_, strand) in &mut positions[start..*used] {
            *strand = if *strand == Strand::Forward {
                Strand::Reverse
            } else {
                Strand::Forward
            };
        }
        return Some(());
    }
    if let Some(inner) = text
        .strip_prefix("join(")
        .and_then(|text| text.strip_suffix(')'))
    {
        let mut start = 0;
        let mut nesting = 0u8;
        for (index, byte) in inner.bytes().enumerate() {
            match byte {
                b'(' => nesting = nesting.checked_add(1)?,
                b')' => nesting = nesting.checked_sub(1)?,
                b',' if nesting == 0 => {
                    parse_location(&inner[start..index], positions, used, depth + 1)?;
                    start = index + 1;
                }
                _ => {}
            }
        }
        if nesting != 0 || start == 0 {
            return None;
        }
        return parse_location(&inner[start..], positions, used, depth + 1);
    }
    let coordinate = |value: &str| {
        (!value.is_empty() && value.bytes().all(|b| b.is_ascii_digit()))
            .then(|| value.parse::<u64>().ok())
            .flatten()
            .filter(|&value| value > 0)
    };
    let (start, end) = if let Some((start, end)) = text.split_once("..") {
        (coordinate(start)?, coordinate(end)?)
    } else {
        let position = coordinate(text)?;
        (position, position)
    };
    if end.checked_sub(start)? >= (positions.len() - *used) as u64 {
        return None;
    }
    for position in start..=end {
        positions[*used] = (position, Strand::Forward);
        *used += 1;
    }
    Some(())
}

/// Project all three genomic positions into the same spliced coding axis used
/// by sequence extraction. The CDS segments are already in transcript order.
fn codon_index(parsed: &ParsedOverride, coding: &CodingModel<'_>, phase: u8) -> Option<usize> {
    let mut offsets = [None; 3];
    let mut cumulative = 0u64;
    for segment in &coding.segments {
        if segment.strand != parsed.strand {
            return None;
        }
        let interval = segment.interval;
        for (offset, pos) in offsets
            .iter_mut()
            .zip(parsed.genomic_positions.iter().copied())
        {
            if pos > interval.start() && pos <= interval.end() {
                if offset.is_some() {
                    return None;
                }
                let local = if parsed.strand == Strand::Reverse {
                    interval.end() - pos
                } else {
                    pos - interval.start() - 1
                };
                *offset = Some(cumulative.checked_add(local)?);
            }
        }
        cumulative = cumulative.checked_add(interval.len())?;
    }
    let first = offsets[0]?;
    let width = parsed.genomic_positions.len();
    for (i, position) in offsets[..width].iter().enumerate() {
        if first.checked_add(i as u64)? != (*position)? {
            return None;
        }
    }
    if width < 3 && first.checked_add(width as u64)? != cumulative {
        return None;
    }
    let offset = first.checked_sub(u64::from(phase))?;
    offset
        .is_multiple_of(3)
        .then(|| usize::try_from(offset / 3).ok())
        .flatten()
}

impl CodingSequence {
    pub(crate) fn has_uninterpreted_exceptions(&self) -> bool {
        self.exceptions
            .kinds
            .iter()
            .any(|exception| match exception {
                CodingException::CodonOverride | CodingException::MisplacedCodonOverride => false,
                CodingException::Selenocysteine => self.exceptions.recoding.unmatched_sec,
                _ => true,
            })
    }

    pub(crate) fn codon_overrides(&self) -> &BTreeMap<usize, CodonOverrideEvidence> {
        &self.exceptions.recoding.resolved
    }

    pub(crate) fn matches_override(
        &self,
        evidence: &CodonOverrideEvidence,
        codons: &[[u8; 3]],
        remainder: &[u8],
        code: GeneticCode,
    ) -> bool {
        if evidence.genomic_positions.len() == 3 {
            return codons
                .get(evidence.codon - 1)
                .is_some_and(|&triplet| evidence.accepts(triplet));
        }
        evidence.codon == codons.len() + 1
            && evidence.amino_acid == '*'
            && self.stop_convention == StopConvention::Included
            && code == GeneticCode::VertebrateMitochondrial
            && evidence.genomic_positions.len() == remainder.len()
            && (remainder.eq_ignore_ascii_case(b"T") || remainder.eq_ignore_ascii_case(b"TA"))
    }

    pub(crate) fn check_codon_overrides(
        &self,
        codons: &[[u8; 3]],
        remainder: &[u8],
        code: GeneticCode,
    ) -> Result<(), Error> {
        if let Some(issue) = self.exceptions.recoding.issues.first() {
            return Err(crate::BiologicalError::InvalidCodonOverride.error(format!(
                "{} (annotation row {})",
                issue.message, issue.row.0
            )));
        }
        for evidence in self.codon_overrides().values() {
            if !self.matches_override(evidence, codons, remainder, code) {
                return Err(crate::BiologicalError::InvalidCodonOverride.error(format!(
                    "transl_except at codon {} disagrees with the reference triplet",
                    evidence.codon
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn codon_override(&self, index: usize, triplet: [u8; 3]) -> Option<u8> {
        let evidence = self.codon_overrides().get(&index)?;
        evidence
            .accepts(triplet)
            .then_some(evidence.amino_acid as u8)
    }
}
