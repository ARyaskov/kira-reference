//! Resolve GTF gene labels before emitting immutable structural postings.
use crate::{
    Error, Interval,
    annotation::{Entry, Feature, Format, Reader},
    invalid,
};
use std::{collections::HashMap, io::BufRead};

#[derive(Default)]
pub(crate) struct Loci(HashMap<String, Vec<Locus>>);

struct Locus {
    contig: String,
    strand: char,
    span: Interval,
    id: String,
}

impl Loci {
    pub fn scan(input: impl BufRead, budget: usize) -> Result<Self, Error> {
        let mut reader = Reader::new(input, Format::Gtf)?;
        // Union all parts of the same transcript first, including introns.
        let mut spans = HashMap::new();
        let mut cost = 0usize;
        while let Some(entry) = reader.next_entry()? {
            let Entry::Feature(row) = entry else { continue };
            let Some(gene) = row.values("gene_id").next() else {
                continue;
            };
            // Distinct gene-only rows must not silently bridge distant loci.
            let tx = row.values("transcript_id").next();
            let key = (
                gene.to_owned(),
                row.contig.clone(),
                row.strand.symbol(),
                tx.map(str::to_owned),
                tx.is_none()
                    .then_some((row.interval.start(), row.interval.end())),
            );
            let interval: &mut Interval = spans.entry(key).or_insert_with(|| {
                cost = cost
                    .saturating_add(256 + gene.len() + row.contig.len() + tx.map_or(0, str::len));
                row.interval
            });
            if cost > budget {
                return Err(invalid("GTF locus staging exceeds the metadata budget"));
            }
            *interval = Interval::new(
                interval.start().min(row.interval.start()),
                interval.end().max(row.interval.end()),
            )?;
        }
        let mut rows: Vec<_> = spans
            .into_iter()
            .map(|((gene, contig, strand, _, _), span)| (gene, contig, strand, span))
            .collect();
        rows.sort_unstable();
        let mut loci = Self::default();
        for (gene, contig, strand, span) in rows {
            let list = loci.0.entry(gene).or_default();
            if let Some(prev) = list.last_mut()
                && prev.contig == contig
                && prev.strand == strand
                && prev.span.overlaps(span)
            {
                prev.span = Interval::new(prev.span.start(), prev.span.end().max(span.end()))?;
            } else {
                list.push(Locus {
                    contig,
                    strand,
                    span,
                    id: String::new(),
                });
            }
        }
        loci.0.retain(|_, list| list.len() > 1);
        for (gene, list) in &mut loci.0 {
            for loc in list {
                loc.id = format!(
                    "locus:{}:{gene}:{}:{}:{}:{}-{}",
                    gene.len(),
                    loc.contig.len(),
                    loc.contig,
                    loc.strand,
                    loc.span.start(),
                    loc.span.end()
                );
            }
        }
        Ok(loci)
    }

    pub fn split_counts(&self) -> (usize, usize) {
        (self.0.len(), self.0.values().map(Vec::len).sum())
    }

    pub fn resolve(&self, row: &Feature) -> Result<Option<String>, Error> {
        let Some(gene) = row.values("gene_id").next() else {
            return Ok(None);
        };
        let Some(list) = self.0.get(gene) else {
            return Ok(Some(gene.into()));
        };
        let key = (
            row.contig.as_str(),
            row.strand.symbol(),
            row.interval.start(),
        );
        let i =
            list.partition_point(|loc| (loc.contig.as_str(), loc.strand, loc.span.start()) <= key);
        let loc = i
            .checked_sub(1)
            .and_then(|idx| list.get(idx))
            .filter(|loc| {
                loc.contig == row.contig
                    && loc.strand == row.strand.symbol()
                    && loc.span.end() >= row.interval.end()
            })
            .ok_or_else(|| invalid("GTF locus was not found in the input snapshot"))?;
        Ok(Some(loc.id.clone()))
    }
}
