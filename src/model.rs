//! Biological classification keeps the original type and identifiers intact.
use crate::{Error, FeatureRef, ReferenceDb, invalid};
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum FeatureClass {
    Gene,
    Pseudogene,
    Transcript,
    MessengerRna,
    NonCodingRna,
    Exon,
    Cds,
    StartCodon,
    StopCodon,
    Selenocysteine,
    Utr,
    Regulatory,
    Other,
}

/// Version of the supported Sequence Ontology term and alias subset.
pub const CLASSIFICATION_VERSION: &str = "so-subset-3";
pub fn classify(kind: &str) -> FeatureClass {
    use FeatureClass::*;
    match kind {
        "gene" | "SO:0000704" | "ncRNA_gene" | "protein_coding_gene" => Gene,
        "pseudogene" | "SO:0000336" => Pseudogene,
        "transcript" | "SO:0000673" | "primary_transcript" | "pseudogenic_transcript" => Transcript,
        "mRNA" | "SO:0000234" => MessengerRna,
        "piRNA" | "SO:0001035" | "siRNA" | "guide_RNA" | "lnc_RNA" | "lncRNA" | "lincRNA"
        | "ncRNA" | "miRNA" | "pre_miRNA" | "tRNA" | "rRNA" | "snRNA" | "snoRNA" | "scRNA"
        | "misc_RNA" | "miscRNA" | "tmRNA" | "SRP_RNA" | "antisense_RNA" | "RNase_P_RNA"
        | "RNase_MRP_RNA" | "telomerase_RNA" | "vault_RNA" | "Y_RNA" | "SO:0000655"
        | "SO:0001877" | "SO:0000253" | "SO:0000252" | "SO:0000276" | "SO:0000274"
        | "SO:0000275" => NonCodingRna,
        "exon" | "SO:0000147" => Exon,
        "CDS" | "SO:0000316" => Cds,
        "start_codon" | "SO:0000318" => StartCodon,
        "stop_codon" | "SO:0000319" => StopCodon,
        "selenocysteine" | "Selenocysteine" | "SO:0001455" => Selenocysteine,
        "UTR" | "three_prime_UTR" | "five_prime_UTR" | "5UTR" | "3UTR" => Utr,
        "regulatory_region" | "promoter" | "enhancer" => Regulatory,
        _ => Other,
    }
}
pub fn is_gene(kind: &str) -> bool {
    matches!(
        classify(kind),
        FeatureClass::Gene | FeatureClass::Pseudogene
    )
}
pub fn is_transcript(kind: &str) -> bool {
    matches!(
        classify(kind),
        FeatureClass::Transcript | FeatureClass::MessengerRna | FeatureClass::NonCodingRna
    )
}

#[derive(Default, Debug)]
pub struct GeneMap<'a> {
    pub pairs: BTreeSet<(&'a str, &'a str)>,
    pub transcripts: usize,
    pub mapped: usize,
    pub renamed_transcripts: usize,
    pub missing: usize,
    pub ambiguous: usize,
    pub unknown_rna_types: BTreeSet<&'a str>,
    pub excluded_types: BTreeSet<&'a str>,
}

fn identifier<'a>(row: FeatureRef<'a>, key: &'a str) -> Result<&'a str, Error> {
    let mut values = row.values(key);
    let value = values
        .next()
        .transpose()?
        .ok_or_else(|| invalid(format!("missing {key} at row {}", row.id.0)))?;
    if value.is_empty() || value.contains(['\t', '\r', '\n']) || values.next().is_some() {
        return Err(invalid(format!(
            "invalid or ambiguous {key} at row {}",
            row.id.0
        )));
    }
    Ok(value)
}

impl ReferenceDb {
    pub fn gene_map<'a>(
        &'a self,
        transcript_key: &'a str,
        gene_key: &'a str,
    ) -> Result<GeneMap<'a>, Error> {
        self.build_map(Some(transcript_key), Some(gene_key))
    }

    /// Prefer source keys and fall back to structural IDs when absent.
    pub fn source_gene_map(&self) -> Result<GeneMap<'_>, Error> {
        self.build_map(None, None)
    }

    fn build_map<'a>(
        &'a self,
        transcript_key: Option<&'a str>,
        gene_key: Option<&'a str>,
    ) -> Result<GeneMap<'a>, Error> {
        let select = |row: FeatureRef<'a>, key: Option<&'a str>, default: &'static str| {
            if let Some(key) = key {
                return identifier(row, key);
            }
            if row.values(default).next().transpose()?.is_some() {
                identifier(row, default)
            } else {
                identifier(row, "ID")
            }
        };
        let mut map = GeneMap::default();
        for (kind, _) in self.type_ranges()? {
            if !is_transcript(kind) {
                map.excluded_types.insert(kind);
                if classify(kind) == FeatureClass::Other
                    && (kind.to_ascii_lowercase().ends_with("rna") || kind.contains("transcript"))
                {
                    map.unknown_rna_types.insert(kind);
                }
            }
        }
        for row in self.classified(is_transcript)? {
            let feature = self.feature(row)?;
            map.transcripts += 1;
            let id = select(feature, transcript_key, "transcript_id")?;
            if feature
                .values("ID")
                .next()
                .transpose()?
                .is_some_and(|structural| structural != id)
            {
                map.renamed_transcripts += 1;
            }
            let mut genes = BTreeSet::new();
            for parent in self.parents(row)? {
                let parent = self.feature(parent?)?;
                if is_gene(parent.kind) {
                    genes.insert(select(parent, gene_key, "gene_id")?);
                }
            }
            if genes.is_empty() {
                map.missing += 1;
                continue;
            }
            map.mapped += 1;
            map.pairs.extend(genes.into_iter().map(|g| (id, g)));
        }
        let mut prev = None;
        let mut counted = false;
        for &(tx, _) in &map.pairs {
            if prev == Some(tx) {
                if !counted {
                    map.ambiguous += 1;
                    counted = true;
                }
            } else {
                counted = false;
            }
            prev = Some(tx);
        }
        Ok(map)
    }
}
