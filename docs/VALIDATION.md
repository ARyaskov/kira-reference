# Annotation validation

`validate` defaults to structural validation. It runs the assembly builder
against a private temporary destination to check syntax, coordinate bounds,
duplicate identifiers, parent resolution and directed cycles. Supply `--fasta`
to check the coordinates against a matching reference.

```sh
kira-reference validate annotation.gff3 --profile biological \
    --fasta reference.fa --alphabet dna --report diagnostics.json
```

| Profile | Checks |
| --- | --- |
| `syntax` | Records and FASTA lexical structure without graph construction |
| `structural` | Parser and builder checks |
| `gff3-strict` | Structural checks, GFF3 version declaration and required CDS phase |
| `biological` | CDS phase, CDS continuity, overlaps and compatible loci for transcript and exon or CDS relationships |
| `gencode` | Biological checks, GTF format, known strands and selected required GENCODE fields |
| `ensembl` | Biological checks for GTF or GFF3, with known strands on GTF loci carrying a gene identifier |
| `ncbi` | Biological checks for GFF3 with rule-specific warnings for supported annotation exceptions |

The checks cover selected invariants of the provider formats. They do not
certify the annotation or repair its records. The default FASTA alphabet
allows ASCII letters, `*`, `-` and `.`. Select `dna`, `rna`, `protein` or
`aligned-dna` to constrain it. DNA and RNA use IUPAC ambiguity codes and
accept lowercase symbols. The aligned DNA profile also accepts gaps.

`--report -` writes one JSON object to stdout, including for invalid input.
A named report creates a new file. Reports include severity, codes, total
error and warning counts by code, samples of up to 100 errors and 100 warnings
independently, and the omitted count. Add `--diagnostics-jsonl all.jsonl` to
stream every diagnostic to a separate new file, including on validation
failure. Feature entries include source, contig, kind, zero-based half-open
`start0` and `end0`, and available model identifiers. Input failures can
precede feature creation and have no coordinates.
A structural build may stop upon the first input error. A nonzero exit
status indicates an error.

The checks follow the applicable parts of the
[GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md),
[GENCODE GTF format](https://www.gencodegenes.org/pages/data_format.html) and
[NCBI GFF3 conventions](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).

## Stored database

`verify DB --level checksum` validates section checksums. Structural verification
also checks table references, bounds, group and index ordering and reverse edges.
The CLI defaults to semantic verification, which checks expected postings,
Parent links, acyclicity and the sequence block checksums. The Rust method
`verify()` retains structural semantics. Select `verify_with_level` for other scopes.
Use `--fasta` separately to compare an external reference with the stored manifest.

Biological profiles report per-rule counts in the JSON `checks` object.
They check exon overlaps, CDS membership in annotated exons, and phase
continuity within each coding model. With FASTA, they flag incomplete
edge codons, unsupported initiation, internal stops, and unexpected bases
in annotated start or stop codons. Annotated codon boundaries are
compared in spliced coordinates when the transcript has one coding
model and a usable exon map. Sequence checks omitted due to missing
FASTA appear as `coding_models_without_sequence`.

Partial codons and unusual sequence patterns are warnings because they
can be intentional. A gap or recoding exception is also reported as a
warning and requires a separate interpreter. The report does not certify
annotations without diagnostics.

Codon placement is checked in transcript coordinates even when the reference
bases are unavailable. The report keeps the existing `checks` totals and adds
`rule_coverage` counters for checks performed, checks skipped because a
prerequisite is absent or invalid, and rules that do not apply. For example,
a transcript with a misplaced start codon and no FASTA has a geometry
diagnostic and a skipped codon-sequence check.

The NCBI profile permits phase discrepancies on annotated pseudogenes,
ribosomal slippage and translation discrepancies. It permits CDS overlaps
with slippage or a translation discrepancy. Annotated rearrangement,
slippage and product discrepancies can demote a spliced gap to a warning.
A boolean attribute with value `false` and a partial coding boundary never
relax an internal geometry rule. Explicit codon changes such as
`transl_except`, selenocysteine and unknown exceptions are reported as
requiring interpretation. They leave geometry diagnostics in force.

Semantic verification checks ordered source ranges, the inferred owner suffix
and declared source dialects. Earlier v1 manifests without range metadata
use the legacy source policy. Library consumers can call
`verify_sequence_identities_for` for selected exact contig names.
