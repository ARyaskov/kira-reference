# Kira reference adapters

To count GTF or GFF3 exon intervals by gene using KREF as the annotation source:

```sh
kira-reference export-saf genes.kref --output genes.saf
kira-count count --bam reads.bam --annotation genes.saf --format saf
```

SAF uses one-based inclusive coordinates. `--type` selects the exact annotation
type, and `--group-by` accepts an attribute, `Parent`, `gene_locus`, `gene_id`, or
`transcript_id`. For gene and transcript grouping, the adapter follows the
structural graph when the current row lacks the requested identifier. A shared
exon with two paths to the same gene emits one row for that gene. Consumer
counting rules such as fragment assignment and strandedness remain in kira-count.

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
