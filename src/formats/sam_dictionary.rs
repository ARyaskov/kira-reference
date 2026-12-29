//! SAM dictionary validation and reference mapping.

use super::*;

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
