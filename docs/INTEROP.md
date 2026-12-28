# Kira reference adapters

To count GTF or GFF3 exon intervals by gene using KREF as the annotation source:

```sh
kira-reference export-saf genes.kref --output genes.saf
kira-count count --bam reads.bam --annotation genes.saf --format saf
```

SAF uses one-based inclusive coordinates. `--type` selects the exact annotation
type, and `--group-by` accepts an attribute, `Parent`, `gene_locus`, `gene_id`, or
`transcript_id`. For gene and transcript grouping the default
policy, `--owner-policy strict`, compares explicit group labels to
all resolved biological owners. An explicit label is accepted when the
feature has no parent links, and repeated paths to the same group are
deduplicated. Where explicit and graph-derived groups disagree, the export
reports an error. Other policies are available for deliberate reconciliation.

| Policy | Resolution |
| --- | --- |
| `strict` | Require matching evidence when both sources are present |
| `graph` | Follow all parent paths to biological owners |
| `attribute` | Prefer the first explicit label along each path |
| `all-parents` | Use all graph owners plus the feature's explicit label |

These policies apply to `gene_id` and `transcript_id`. `gene_locus` always
uses structural gene ancestry. The API offers the same policy through
`visit_grouped_spans_with_policy` and `write_saf_with_policy`.

GTF export needs direct gene-transcript paths. A shared feature can
carry the labels of one path and still be serialized once for each
path. This preserves the full graph and the exported groups are explicit
on separate rows. Consumer counting rules such as fragment assignment
and strandedness remain in kira-count.

`interop::ReferenceNames` maps ordered external dictionaries by exact name and
length. Explicit alias tables have two tab-delimited columns giving the
external name followed by the KREF name. Dictionary order may differ from
KREF order. Length checks do not establish reference sequence identity.

`interop::SequenceProvider` reads from all database opening modes. The
zero-based, half-open method serves interval-based consumers. The one-based
position and length method supplies the coordinate convention used by
kira-bio-tools. Case policies support soft-masked BAM reference reads,
uppercased reads and the kira-ls-aligner DNA alphabet. Consumer applications
must opt into the library API to use these adapters in process.

Use `gene_locus` to group by the structural ID of the gene ancestor,
including when the exon has its own gene_id. Use `gene_id` to combine
loci sharing the input label. Both the SAF writer and the in-process
`visit_grouped_spans` API use this rule. The callback receives zero-based
half-open intervals. SAF serialization converts them to one-based coordinates.

Use `dict --db reference.kref` to export SN, LN and M5 in original FASTA
order. The dictionary reader verifies metadata and lengths. Run semantic
verification first to check all stored bases. The `--fai` alternative
exports only SN and LN because a FASTA index carries no sequence digest.

Use `nearest --circular` for the shorter physical distance across a declared
origin. The default stays linear. Semantic verification checks circular
landmarks, fragment pairs, geometry, parent identifiers and CDS phase.

For a wrapped query such as `MT:13-5`, `nearest --circular` compares both
physical spans, returns all minimum-distance ties and emits a row only once.

Only GFF3 Is_circular declarations establish topology. A GTF attribute with
the same spelling stays opaque. Imported KREF circular fragments must pair
correctly before the builder publishes the database.
