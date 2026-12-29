//! Codon tables, ambiguity and source genetic code policy.

use super::*;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum GeneticCode {
    #[default]
    Standard,
    VertebrateMitochondrial,
    MoldMitochondrial,
    Bacterial,
}

impl TryFrom<u8> for GeneticCode {
    type Error = Error;

    fn try_from(code: u8) -> Result<Self, Error> {
        match code {
            1 => Ok(Self::Standard),
            2 => Ok(Self::VertebrateMitochondrial),
            4 => Ok(Self::MoldMitochondrial),
            11 => Ok(Self::Bacterial),
            _ => Err(crate::BiologicalError::UnsupportedCode.error(format!(
                "unsupported genetic code {code}; supported codes are 1, 2, 4 and 11"
            ))),
        }
    }
}

impl GeneticCode {
    /// The NCBI translation table identifier.
    pub const fn ncbi_id(self) -> u8 {
        match self {
            Self::Standard => 1,
            Self::VertebrateMitochondrial => 2,
            Self::MoldMitochondrial => 4,
            Self::Bacterial => 11,
        }
    }
}
/// The set of translations of an IUPAC triplet under one genetic code.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CodonOutcome {
    AminoAcid(u8),
    Stop,
    PossibleStop,
    Unknown,
}

fn base_mask(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'T' => 1,
        b'C' => 2,
        b'A' => 4,
        b'G' => 8,
        b'Y' => 3,
        b'W' => 5,
        b'M' => 6,
        b'H' => 7,
        b'K' => 9,
        b'S' => 10,
        b'B' => 11,
        b'R' => 12,
        b'D' => 13,
        b'V' => 14,
        b'N' => 15,
        _ => 0,
    }
}

const fn expand(table: &[u8; 64]) -> [CodonOutcome; 4096] {
    use CodonOutcome::*;
    let mut out = [Unknown; 4096];
    let mut index = 0usize;
    while index < out.len() {
        let a = index >> 8;
        let b = (index >> 4) & 15;
        let c = index & 15;
        if a != 0 && b != 0 && c != 0 {
            // Split one ambiguous position into two previously computed subproblems.
            let split = if !a.is_power_of_two() {
                a << 8
            } else if !b.is_power_of_two() {
                b << 4
            } else if !c.is_power_of_two() {
                c
            } else {
                0
            };
            out[index] = if split == 0 {
                let symbol = table[(a.trailing_zeros() * 16
                    + b.trailing_zeros() * 4
                    + c.trailing_zeros()) as usize];
                if symbol == b'*' {
                    Stop
                } else {
                    AminoAcid(symbol)
                }
            } else {
                let bit = split.isolate_lowest_one();
                match (out[index - bit], out[index - split + bit]) {
                    (Stop, Stop) => Stop,
                    (PossibleStop | Stop, _) | (_, PossibleStop | Stop) => PossibleStop,
                    (AminoAcid(x), AminoAcid(y)) if x == y => AminoAcid(x),
                    _ => Unknown,
                }
            };
        }
        index += 1;
    }
    out
}

impl GeneticCode {
    pub fn classify_codon(self, codon: [u8; 3]) -> CodonOutcome {
        static STANDARD: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG");
        static MITO: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG");
        static MOLD_MITO: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG");
        let [a, b, c] = codon.map(base_mask);
        let table = match self {
            Self::Standard | Self::Bacterial => &STANDARD,
            Self::VertebrateMitochondrial => &MITO,
            Self::MoldMitochondrial => &MOLD_MITO,
        };
        table[a * 256 + b * 16 + c]
    }

    pub(crate) fn amino_acid(self, codon: [u8; 3]) -> u8 {
        match self.classify_codon(codon) {
            CodonOutcome::AminoAcid(symbol) => symbol,
            CodonOutcome::Stop => b'*',
            _ => b'X',
        }
    }
    /// True only when every concrete expansion is a supported initiator.
    pub fn is_start(self, codon: [u8; 3]) -> bool {
        let [first, second, third] = codon.map(base_mask);
        if second != 1 || first == 0 || third == 0 {
            return false;
        }
        match self {
            // T, C or A followed by TG.
            Self::Standard => first & !7 == 0 && third == 8,
            // ATN, GTG, and mixtures in which every triplet is a start.
            Self::VertebrateMitochondrial => first == 4 || (first & !12 == 0 && third == 8),
            // NCBI table 4 permits TTA in addition to the table 11 initiators.
            Self::MoldMitochondrial => {
                first == 4 || third == 8 || (first & !5 == 0 && third & !12 == 0)
            }
            Self::Bacterial => first == 4 || third == 8,
        }
    }
}

/// Terminal stop convention for complete three-prime genePredExt boundaries.
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    Eq,
    PartialEq,
    serde::Deserialize,
    serde::Serialize,
    clap::ValueEnum,
)]
#[serde(rename_all = "snake_case")]
pub enum GenePredStopPolicy {
    /// UCSC includes the terminal stop within the coding bounds.
    #[default]
    Included,
    /// The source excludes the terminal stop from the coding bounds.
    Separate,
}

/// Explicit translation table defaults keyed by exact reference contig name.
#[derive(Debug, Default)]
pub struct GeneticCodeResolver {
    pub(super) contigs: BTreeMap<String, GeneticCode>,
    legacy_stop_convention: StopConvention,
    stop_dialects: [bool; 2],
    pub(super) gene_pred_stop_policy: GenePredStopPolicy,
    annotation_rows: Option<Vec<crate::annotation::AnnotationRows>>,
}

impl GeneticCodeResolver {
    pub(crate) fn from_manifest(input: &str) -> Result<Self, Error> {
        #[derive(serde::Deserialize)]
        struct Manifest<'a> {
            #[serde(default)]
            contig_genetic_codes: BTreeMap<String, u8>,
            #[serde(default)]
            #[serde(borrow)]
            sources: Option<&'a serde_json::value::RawValue>,
            #[serde(default)]
            gene_pred_stop_policy: GenePredStopPolicy,
            annotation_rows: Option<Vec<crate::annotation::AnnotationRows>>,
        }

        #[derive(serde::Deserialize)]
        struct Source {
            format: String,
        }

        let manifest: Manifest = serde_json::from_str(input)
            .map_err(|err| invalid(format!("invalid genetic code policy in manifest: {err}")))?;
        let contigs = manifest
            .contig_genetic_codes
            .into_iter()
            .map(|(contig, id)| Ok((contig, GeneticCode::try_from(id)?)))
            .collect::<Result<_, Error>>()?;
        let mut legacy = None;
        if let Some(sources) = manifest.sources {
            for source in crate::identity::identity_rows::<Source>(sources)? {
                let next = match source?.format.as_str() {
                    "Fasta" => continue,
                    "Gff3" => StopConvention::Included,
                    "Gtf" => StopConvention::Separate,
                    _ => StopConvention::Unknown,
                };
                legacy = Some(match legacy {
                    Some(previous) if previous != next => StopConvention::Unknown,
                    _ => next,
                });
            }
        }
        let stop_convention = legacy.unwrap_or_default();
        if let Some(rows) = &manifest.annotation_rows
            && (rows.iter().any(|source| source.start >= source.end)
                || rows.windows(2).any(|pair| pair[0].end > pair[1].start))
        {
            return Err(invalid("invalid annotation source row ranges"));
        }
        let stop_dialects = match &manifest.annotation_rows {
            Some(ranges) => {
                use crate::annotation::Format;
                let mut present = [false; 2];
                for range in ranges {
                    match range.format {
                        Format::Gff3 => present[0] = true,
                        Format::Gtf => present[1] = true,
                        _ => {}
                    }
                }
                present
            }
            None => [
                stop_convention == StopConvention::Included,
                stop_convention == StopConvention::Separate,
            ],
        };
        Ok(Self {
            contigs,
            stop_dialects,
            gene_pred_stop_policy: manifest.gene_pred_stop_policy,
            legacy_stop_convention: stop_convention,
            annotation_rows: manifest.annotation_rows,
        })
    }

    pub(crate) fn check_annotation_rows(&self, feature_count: u64) -> Result<(), Error> {
        if self
            .annotation_rows
            .as_ref()
            .and_then(|rows| rows.last())
            .is_some_and(|rows| rows.end > feature_count)
        {
            return Err(invalid(
                "annotation source row range exceeds the feature table",
            ));
        }
        Ok(())
    }

    pub(crate) fn stop_convention(&self, id: FeatureId) -> StopConvention {
        use crate::annotation::Format;
        let Some(rows) = &self.annotation_rows else {
            return self.legacy_stop_convention;
        };
        rows.get(rows.partition_point(|source| source.end <= id.0))
            .filter(|source| source.start <= id.0)
            .map_or(StopConvention::Unknown, |source| match source.format {
                Format::Gff3 => StopConvention::Included,
                Format::Gtf => StopConvention::Separate,
                _ => StopConvention::Unknown,
            })
    }

    pub(crate) fn may_convert_stop_conventions(&self, target: StopConvention) -> bool {
        match target {
            StopConvention::Included => self.stop_dialects[1],
            StopConvention::Separate => self.stop_dialects[0],
            _ => self.stop_dialects.iter().any(|present| *present),
        }
    }

    pub(crate) fn contig_names(&self) -> impl Iterator<Item = &str> {
        self.contigs.keys().map(String::as_str)
    }

    /// Resolve an explicit annotation or a contig default. Conflicting
    /// declarations require review.
    pub fn resolve(
        &self,
        contig: &str,
        annotated: Option<GeneticCode>,
    ) -> Result<Option<GeneticCode>, Error> {
        let configured = self.contigs.get(contig).copied();
        if annotated
            .zip(configured)
            .is_some_and(|(left, right)| left != right)
        {
            return Err(crate::BiologicalError::UnsupportedCode.error(format!(
                "transl_table disagrees with the configured genetic code for {contig}"
            )));
        }
        Ok(annotated.or(configured))
    }
}
