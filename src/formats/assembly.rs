//! NCBI assembly report parsing.

use super::*;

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
