# Transcript sequence, CDS and translation

Select an exact identifier that resolves to one transcript in a reference
built with FASTA. The output is FASTA. Both DNA commands preserve soft masking.

```sh
kira-reference transcript-sequence reference.kref --id transcript1
kira-reference cds reference.kref --id transcript1
kira-reference translate reference.kref --id transcript1
```

Transcript sequence joins the direct exons in transcription order and uses
reverse complement on the reverse strand. It uses the same disjoint exon model
as `project`. CDS extraction joins the direct coding segments in transcription
order, checks their phases and verifies their exonic coverage when exons are
present. It retains the original bases even at annotated partial ends.

GFF3 segments sharing a CDS ID belong to one model. GTF export preserves
this identity in the custom attribute kref_cds_id without changing
protein_id. On import, kref_cds_id takes precedence over protein_id.
Consumers that ignore the custom attribute may be unable to distinguish
CDS models of the same transcript.
If every segment lacks a model identifier, they form a single model.
A transcript with multiple identified models requires `--cds-id` for
`cds` or `translate`. The selected identifier becomes the FASTA label.
Mixing unidentified and identified segments is rejected because their model
membership cannot be resolved.

Translation skips initial phase bases once and retains the codons split across
internal segment boundaries. It checks the initiation codon for a complete model.
All IUPAC expansions that agree yield their shared amino acid or stop (`*`). Mixed outcomes yield X. The validator flags possible internal stops separately.
It rejects internal stops, including a stop followed by an incomplete codon. A separately annotated GTF stop codon is omitted
from CDS and protein output. `--allow-partial` permits annotated partial models
and incomplete edge codons, emitting the complete codons. Explicit positional
exceptions follow the [codon override rules](CDS_BOUNDARIES.md).
Overlapping CDS segments and unsupported exceptions return errors.

The supported [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)
are standard (1), vertebrate mitochondrial (2), mold mitochondrial and
related organisms (4), and bacterial, archaeal and plastid (11).
Translation uses the annotated `transl_table` when present; otherwise it
uses the selected `--genetic-code` or the standard code. Code disagreements
between the CLI and annotation return an error. Use code 2 explicitly for
vertebrate mitochondrial models that lack a genetic-code attribute.
`--require-explicit-code` rejects translation relying on the standard default.

CDS completeness tracks each end in transcription order. The genomic
`start_range` and `end_range` attributes are interpreted according to the strand.
`cds_start_NF` and `cds_end_NF` explicitly describe coding boundaries. A
partial transcript alone does not indicate that its CDS is incomplete.
A 3'-partial CDS can still initiate at a supported start codon and produce
an initial methionine. Internal CDS gaps prevent translation.

`translate --json` reports the protein, phase source, genetic code source,
partial status, unresolved codon count and one-based positions of possible
internal stops. `--reject-possible-internal-stop` turns those positions into
a typed error. Unsupported tables and unresolved annotation exceptions return
typed errors and no protein.

For basic genePred and refFlat imports, CDS bounds are intersected with
exon blocks and read in transcription order. A transcript with equal CDS
bounds is noncoding. Basic formats lack explicit CDS phase and completeness
fields, so the coding boundary is used as the frame origin. Translation
retains the same checks on initiation and codon length.
`--require-annotated-phase` rejects the phase-zero assumption for basic files.

[UCSC genePredExt](https://genome.ucsc.edu/FAQ/FAQformat.html#format9) supplies
the strand-aware CDS start and end statuses and an exon frame for each
genomically ordered exon. On the reverse strand, the exons and their
frames are traversed in reverse. UCSC frames describe codon carryover.
They are converted to the corresponding GFF phase and checked for continuity.
An unknown CDS status is treated as partial. If only the three-prime end
is unknown, partial translation still uses initiator rules at a confirmed
five-prime start. BED12 thick bounds
are display metadata and do not establish a coding model.

The transcript model collects direct exon, CDS and codon children in one
traversal. Projection, reconstruction and validation share its exon chain.
Each CDS row must fit within one exon when an exon chain is available.
Adjacent annotated exons remain separate even when there is no genomic gap.

`build --contig-genetic-code MT=2` saves an explicit table assignment in the
v1 identity manifest. The exact contig name is required and the option may be
repeated for distinct contigs. Use the same option on `validate` to check the
source annotation with the same assignments. An annotation, configured contig
code and `translate --genetic-code` must agree wherever they are all declared.
Unassigned contigs default to the standard code. Earlier manifests without
these assignments retain that default.

Consecutive CDS rows must abut in transcript coordinates when the exon chain
is known. An intervening genomic intron is normal. Unannotated bases between
CDS rows inside the spliced sequence indicate a discontinuity. Such models
require explicit biological reconciliation before extraction or translation.

Both direct and transcript-owned coding models reconcile translation tables
on their CDS rows, compatible structural gene parents, transcript parts and
reference contig policy. Conflicting declarations require review. A JSON
translation reports the physical rows that supplied a table, whether a
contig policy also supplied it, and the five-prime and three-prime statuses.

Translation classifies coding exceptions before emitting a protein.
Gene and transcript exceptions carry their source row in diagnostics.
A codon-specific override applies only to the model containing its CDS row.
An override on another feature type is reported as misplaced and requires
review before ordinary translation. Use the
retained annotation to interpret discrepancies, programmed rearrangements
and recoded codons. `--allow-partial` permits partial CDS ends and does not
apply to these exceptions.

Pseudogenic status is recognized from the Sequence Ontology pseudogene type
or accession, the pseudogenic transcript type, `pseudo=true`, and a
`pseudogene` qualifier. For `gene_type` and `gene_biotype`, the values
`pseudogene` and values ending in `_pseudogene` indicate a pseudogene.
A transcript inherits the status from its gene. GTF export records
`pseudo "true";` when normalizing a pseudogene type to a gene row.

An ambiguous start is accepted only when every expansion is a supported
initiator for the selected table. For example, ATN always initiates under
table 2. [Terminal boundaries](CDS_BOUNDARIES.md) describe how a known
GFF3 end differs from a separate GTF stop. The validation profile also
checks CDS groups with a gene parent or no parent. Transcript sequence
and translation commands still require a transcript ID.

Rust callers can match `Error::Biological { code, .. }` and serialize
`BiologicalError` to a stable snake_case category. Diagnostic text remains
intended for human readers.

A genePredExt model with a complete three-prime boundary uses the
[UCSC included-stop convention](https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/lib/genePred.c).
A complete integral CDS without a terminal stop is rejected for translation
and reported during biological validation. If the producing annotation
explicitly excludes the stop from its coding bounds, the separate policy
permits that geometry and checks each CDS triplet as internal. It does not
infer a stop outside the declared coding interval. The alternate policy is
stored in the v1 manifest and can be set with
`ReferenceBuilder::set_gene_pred_stop_policy`.

Reports distinguish boundary evidence from the policy used to interpret the
codons. Basic genePred and refFlat normally report unknown observed statuses,
while the effective five-prime status retains the historical start-codon
check. For each end, `cds_end_evidence` identifies the source and the effective
status. Requiring annotated completeness demands explicit known values at
both ends. It is independent of the option to accept annotated partial CDS.

Coding geometry first establishes strand, locus, exon membership and phase.
Validation retains individual diagnostics from that step. Reconstruction and
export consume the resolved boundary facts. Reconstruction combines those
facts with the table assignment and scoped exceptions before extracting
bases. The validator and translator inspect the same partition into a
leading phase, complete triplets, internal triplets and trailing bases.
