//! Plan structural identifiers before emitting immutable GTF postings.
use crate::{
    Error, Interval,
    annotation::{Entry, Feature, Format, MULTIPART_OWNER_ATTRIBUTE, Reader},
    invalid,
    staging::Sorter,
};
use std::{
    borrow::Borrow,
    collections::{BTreeMap, BTreeSet},
    io::BufRead,
    path::Path,
    rc::Rc,
};

/// Policy for repeated source gene labels within an annotation scope.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum GtfLocusPolicy {
    /// Construct connected components from overlapping transcript and gene spans.
    #[default]
    Components,
    /// Combine all spans with the same label, contig and strand.
    ContigStrand,
    /// Reject any source gene or transcript identifier that requires splitting.
    Strict,
}

impl GtfLocusPolicy {
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Components => "components",
            Self::ContigStrand => "contig-strand",
            Self::Strict => "strict",
        }
    }
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct SourceGeneId(Rc<str>);

impl Borrow<str> for SourceGeneId {
    fn borrow(&self) -> &str {
        &self.0
    }
}

#[derive(Default)]
pub(crate) struct Loci {
    genes: BTreeMap<SourceGeneId, Vec<Locus>>,
    transcripts: BTreeMap<String, Vec<TranscriptSite>>,
    labels: BTreeSet<String>,
    split_transcript_labels: usize,
    split_transcript_instances: usize,
}

#[derive(Debug)]
pub(crate) struct LocusId(pub(crate) String);

#[derive(Debug)]
pub(crate) struct TranscriptId(pub(crate) String);

struct TranscriptSite {
    contig: String,
    strand: char,
    span: Interval,
    gene: Option<SourceGeneId>,
    id: TranscriptId,
}

struct Locus {
    contig: String,
    strand: char,
    span: Interval,
    id: LocusId,
}

#[derive(Default)]
struct Evidence {
    gene: Option<SourceGeneId>,
    missing_gene: bool,
    extent: Option<Interval>,
    declarations: Vec<Interval>,
    multipart: BTreeMap<String, Interval>,
}

struct TranscriptContext {
    contig: String,
    strand: char,
    gene: Option<SourceGeneId>,
    missing_gene: bool,
    spans: Vec<Interval>,
}

pub(crate) struct ResolvedGtf {
    pub(crate) source_gene: Option<String>,
    pub(crate) gene: Option<LocusId>,
    pub(crate) transcript: Option<TranscriptId>,
}

fn union(a: Interval, b: Interval) -> Result<Interval, Error> {
    Interval::new(a.start().min(b.start()), a.end().max(b.end()))
}

fn reserve_id(
    labels: &BTreeSet<String>,
    used: &mut BTreeSet<String>,
    mut candidate: String,
) -> String {
    while labels.contains(&candidate) || !used.insert(candidate.clone()) {
        candidate.push('#');
    }
    candidate
}

impl Loci {
    pub fn scan(
        input: impl BufRead,
        budget: usize,
        policy: GtfLocusPolicy,
        directory: Option<&Path>,
    ) -> Result<Self, Error> {
        let mut reader = Reader::new(input, Format::Gtf)?;
        let mut plans = Self::default();
        let mut evidence = BTreeMap::<(String, String, char), Evidence>::new();
        let span_budget = (budget / 32).min(2 << 20);
        let budget = budget.saturating_sub(span_budget);
        let mut names = BTreeSet::<Rc<str>>::new();
        let mut locations = BTreeMap::new();
        let mut gene_spans = Sorter::new(span_budget, directory.map(Path::to_owned));
        let mut stage =
            |gene: SourceGeneId, contig: String, strand: char, span: Interval, cost: &mut usize| {
                let next = locations.len() as u64;
                let bytes = 128 + contig.len();
                let location = *locations.entry((gene, contig, strand)).or_insert_with(|| {
                    *cost = cost.saturating_add(bytes);
                    next
                });
                gene_spans.push([location, span.start(), span.end()], |row| *row)
            };
        let mut multipart_genes = BTreeMap::new();
        let mut cost = 0usize;
        while let Some(entry) = reader.next_entry()? {
            let Entry::Feature(row) = entry else { continue };
            let gene = row.values("gene_id").next().map(|v| {
                if let Some(name) = names.get(v) {
                    return SourceGeneId(name.clone());
                }
                cost = cost.saturating_add(160 + 2 * v.len());
                let name: Rc<str> = v.into();
                names.insert(name.clone());
                plans.labels.insert(v.to_owned());
                SourceGeneId(name)
            });
            let transcript = match row.kind.as_str() {
                kind if crate::is_gene(kind) => None,
                _ => row.values("transcript_id").next(),
            };
            let strand = row.strand.symbol();
            let multipart = row.values(MULTIPART_OWNER_ATTRIBUTE).next();
            if let Some(tx) = transcript {
                if !plans.labels.contains(tx) {
                    plans.labels.insert(tx.into());
                    cost = cost.saturating_add(96 + tx.len());
                }
                let key = (tx.to_owned(), row.contig.clone(), strand);
                let entry = evidence.entry(key).or_insert_with(|| {
                    cost = cost.saturating_add(256 + tx.len() + row.contig.len());
                    Evidence::default()
                });
                if let Some(gene) = gene {
                    match &entry.gene {
                        Some(previous) if previous != &gene => {
                            return Err(invalid(format!(
                                "conflicting GTF gene assignments for {tx} on {} {strand}",
                                row.contig
                            )));
                        }
                        None => {
                            cost = cost.saturating_add(gene.0.len());
                            entry.gene = Some(gene);
                        }
                        _ => {}
                    }
                } else {
                    entry.missing_gene = true;
                }
                entry.extent = Some(
                    entry
                        .extent
                        .map_or(Ok(row.interval), |old| union(old, row.interval))?,
                );
                if crate::is_transcript(&row.kind) {
                    if let Some(part_id) = multipart {
                        let span = entry
                            .multipart
                            .entry(part_id.to_owned())
                            .or_insert_with(|| {
                                cost = cost.saturating_add(112 + part_id.len());
                                row.interval
                            });
                        *span = union(*span, row.interval)?;
                    } else {
                        cost = cost.saturating_add(32);
                        entry.declarations.push(row.interval);
                    }
                }
            } else if let Some(gene) = gene {
                if crate::is_gene(&row.kind)
                    && let Some(part_id) = multipart
                {
                    let size = 192 + gene.0.len() + row.contig.len() + part_id.len();
                    let span = multipart_genes
                        .entry((gene.clone(), row.contig.clone(), strand, part_id.to_owned()))
                        .or_insert_with(|| {
                            cost = cost.saturating_add(size);
                            row.interval
                        });
                    *span = union(*span, row.interval)?;
                }
                stage(gene, row.contig, strand, row.interval, &mut cost)?;
            }
            if cost > budget {
                return Err(invalid("GTF locus staging exceeds the metadata budget"));
            }
        }

        drop(names);
        for ((gene, contig, strand, _), span) in multipart_genes {
            stage(gene, contig, strand, span, &mut cost)?;
        }
        let mut contexts = BTreeMap::<String, Vec<TranscriptContext>>::new();
        for ((id, contig, strand), mut entry) in evidence {
            entry.declarations.extend(entry.multipart.into_values());
            let spans = if entry.declarations.len() > 1 {
                entry.declarations.sort_unstable();
                if entry.declarations.windows(2).any(|p| p[0].overlaps(p[1])) {
                    return Err(invalid(format!(
                        "ambiguous overlapping GTF declarations for {id} on {contig} {strand}"
                    )));
                }
                entry.declarations
            } else {
                // With a unique declaration, keep the observed envelope. The
                // biological validator independently checks contained children.
                entry.extent.into_iter().collect()
            };
            if let Some(gene) = &entry.gene {
                for &span in &spans {
                    stage(gene.clone(), contig.clone(), strand, span, &mut cost)?;
                }
            }
            contexts.entry(id).or_default().push(TranscriptContext {
                contig,
                strand,
                gene: entry.gene,
                missing_gene: entry.missing_gene,
                spans,
            });
        }

        let mut locations: Vec<_> = locations.into_iter().collect();
        locations.sort_unstable_by_key(|entry| entry.1);
        gene_spans.consume_sorted(
            |row| *row,
            |[index, start, end]| {
                let (gene, contig, strand) = &locations[index as usize].0;
                let span = Interval::new(start, end)?;
                let list = plans.genes.entry(gene.clone()).or_default();
                if let Some(previous) = list.last_mut()
                    && previous.contig == *contig
                    && previous.strand == *strand
                    && (policy == GtfLocusPolicy::ContigStrand || previous.span.overlaps(span))
                {
                    previous.span = union(previous.span, span)?;
                } else {
                    cost = cost.saturating_add(96 + contig.len());
                    if cost > budget {
                        return Err(invalid("GTF locus components exceed the metadata budget"));
                    }
                    list.push(Locus {
                        contig: contig.clone(),
                        strand: *strand,
                        span,
                        id: LocusId(String::new()),
                    });
                }
                Ok(())
            },
        )?;
        drop(locations);
        let mut used = BTreeSet::new();
        for (gene, sites) in &mut plans.genes {
            sites.sort_unstable_by(|a, b| {
                (&a.contig, a.strand, a.span).cmp(&(&b.contig, b.strand, b.span))
            });
            if sites.len() <= 1 {
                continue;
            }
            if policy == GtfLocusPolicy::Strict {
                return Err(invalid(format!(
                    "GTF gene {} occupies multiple loci",
                    gene.0
                )));
            }
            for site in sites {
                site.id = LocusId(reserve_id(
                    &plans.labels,
                    &mut used,
                    format!(
                        "locus:{}:{}:{}:{}:{}:{}-{}",
                        gene.0.len(),
                        gene.0,
                        site.contig.len(),
                        site.contig,
                        site.strand,
                        site.span.start(),
                        site.span.end(),
                    ),
                ));
            }
        }
        for (tx, regions) in contexts {
            let count = regions
                .iter()
                .map(|region| region.spans.len())
                .sum::<usize>();
            if count > 1 {
                if policy == GtfLocusPolicy::Strict {
                    return Err(invalid(format!(
                        "GTF transcript {tx} occupies multiple loci"
                    )));
                }
                plans.split_transcript_labels += 1;
                plans.split_transcript_instances += count;
            }
            let gene_id_collision = plans.genes.contains_key(tx.as_str());
            if count == 1 && !gene_id_collision && regions.iter().all(|region| !region.missing_gene)
            {
                continue;
            }
            let mut sites = Vec::new();
            for region in regions {
                for span in region.spans {
                    let id = if count > 1 {
                        reserve_id(
                            &plans.labels,
                            &mut used,
                            format!(
                                "transcript-locus:{}:{tx}:{}:{}:{}:{}-{}",
                                tx.len(),
                                region.contig.len(),
                                region.contig,
                                region.strand,
                                span.start(),
                                span.end(),
                            ),
                        )
                    } else if gene_id_collision {
                        reserve_id(&plans.labels, &mut used, format!("transcript:{tx}"))
                    } else {
                        tx.clone()
                    };
                    sites.push(TranscriptSite {
                        contig: region.contig.clone(),
                        strand: region.strand,
                        span,
                        gene: region.gene.clone(),
                        id: TranscriptId(id),
                    });
                }
            }
            plans.transcripts.insert(tx, sites);
        }
        plans.genes.retain(|_, sites| sites.len() > 1);
        for id in used {
            cost = cost.saturating_add(128 + 2 * id.len());
            if cost > budget {
                return Err(invalid(
                    "GTF generated identifiers exceed the metadata budget",
                ));
            }
        }
        Ok(plans)
    }

    pub fn split_counts(&self) -> (usize, usize) {
        (self.genes.len(), self.genes.values().map(Vec::len).sum())
    }

    pub fn transcript_split_counts(&self) -> (usize, usize) {
        (
            self.split_transcript_labels,
            self.split_transcript_instances,
        )
    }

    pub fn release_labels(&mut self) {
        self.labels.clear();
    }

    pub fn labels(&self) -> impl Iterator<Item = &str> {
        self.labels.iter().map(String::as_str)
    }

    pub fn resolve(&self, row: &Feature) -> Result<ResolvedGtf, Error> {
        let mut gene = row.values("gene_id").next();
        let mut transcript = None;
        if !crate::is_gene(&row.kind)
            && let Some(tx) = row.values("transcript_id").next()
        {
            if let Some(sites) = self.transcripts.get(tx) {
                let mut candidates = sites.iter().filter(|site| {
                    site.contig == row.contig
                        && site.strand == row.strand.symbol()
                        && site.span.start() <= row.interval.start()
                        && row.interval.end() <= site.span.end()
                });
                let site = candidates.next().ok_or_else(|| {
                    invalid(format!(
                        "cannot assign GTF transcript {tx} on {}:{}-{} to a unique declaration",
                        row.contig,
                        row.interval.start() + 1,
                        row.interval.end()
                    ))
                })?;
                if candidates.next().is_some() {
                    return Err(invalid(format!(
                        "ambiguous GTF transcript assignment for {tx}"
                    )));
                }
                gene = gene.or(site.gene.as_ref().map(|id| id.0.as_ref()));
                transcript = Some(TranscriptId(site.id.0.clone()));
            } else {
                transcript = Some(TranscriptId(tx.into()));
            }
        }
        let locus = gene.map(|gene| self.resolve_gene(row, gene)).transpose()?;
        Ok(ResolvedGtf {
            source_gene: gene.map(str::to_owned),
            gene: locus,
            transcript,
        })
    }

    fn resolve_gene(&self, row: &Feature, gene: &str) -> Result<LocusId, Error> {
        let Some(list) = self.genes.get(gene) else {
            return Ok(LocusId(gene.into()));
        };
        let key = (
            row.contig.as_str(),
            row.strand.symbol(),
            row.interval.start(),
        );
        let index =
            list.partition_point(|loc| (loc.contig.as_str(), loc.strand, loc.span.start()) <= key);
        let locus = index
            .checked_sub(1)
            .and_then(|index| list.get(index))
            .filter(|loc| {
                loc.contig == row.contig
                    && loc.strand == row.strand.symbol()
                    && loc.span.end() >= row.interval.end()
            })
            .ok_or_else(|| {
                invalid(format!(
                    "GTF locus for {gene} was not found in the input snapshot"
                ))
            })?;
        Ok(LocusId(locus.id.0.clone()))
    }
}
