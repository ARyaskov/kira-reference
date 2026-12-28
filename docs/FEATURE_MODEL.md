# Feature model

`FeatureId` identifies a physical database row. It is local to its immutable
generation. Identifier lookups return every physical segment of one biological
ID. Type terms are retained as strings, including unfamiliar ontology terms.
Attributes keep their order, repeated keys, and multiple values.

Structural `Parent` edges form a directed acyclic graph. Forward references and
multiple parents are supported. `Derives_from` is retained as an attribute.
GFF3 records sharing an ID must have compatible contig, type, and strand and
distinct coordinates. This is a conservative multipart policy. Alias
lookups return every matching row, and symbols can be non-unique. Version
suffixes remain part of exact IDs.

Each annotation input has its own ID scope. The default `--id-scope strict`
rejects collisions and links between files. Select `shared` for shards of one
annotation or `namespaced` to prefix identifiers with the one-based input number.
UCSC GTF rows with identical gene and transcript labels use a structural
`transcript:` prefix on the transcript while retaining the input attributes.

The default gene-map source mode prefers transcript_id and gene_id with
an ID fallback. Structural mode returns graph IDs. Supplying attribute keys
selects explicit mode, with ID used for an unspecified column.

GTF import snapshots each input in the temporary directory and resolves
gene labels before indexing. Within a label, contig and strand, overlapping
transcript spans form connected components. Exons of one transcript span
its introns. An explicit gene span can connect disjoint transcript spans.
Separate components receive length-delimited structural IDs including their
zero-based half-open coordinates. A single locus retains its gene ID.
This grouping is a coordinate heuristic, not an assertion of gene identity.
The original gene_id and transcript_id remain available even in namespaced
mode. Use `gene-map --mode structural` or `export-saf --group-by gene_locus`
for separate loci. Grouping by gene_id intentionally pools the source label.

The v1 identity manifest records classification, grouping, normalization
and coding policy revisions. Transformation counts include input feature
rows, rows outside the supported classification, inferred records,
structurally prefixed transcripts, and namespaced structural values.
Split labels and their component counts are summed over GTF inputs.
An unclassified row is preserved. A split label is a grouping decision,
not an error. Hardware, file locations, temporary space and thread count
are excluded from the identity.

Select the grouping policy with `--locus-policy`. The default `components`
keeps disconnected gene spans separate. `contig-strand` merges them only
within a single contig and strand. `strict` refuses a repeated label
requiring multiple structural loci.

A transcript label reused on different contigs or strands has one structural
identifier per placement. Disjoint explicit transcript declarations within
one contig and strand also receive separate identifiers. A child must fit
exactly one of the declarations when there is more than one. Overlapping
declarations and inconsistent gene labels for the same transcript within
one contig and strand are errors. Distinct placements keep their original
gene and transcript labels, even when the source gene map collapses repeated
identical transcript-gene pairs. The structural map lists all placements.

With `--id-scope shared`, the builder plans GTF loci across all GTF shards
before publishing features. The manifest retains each shard's original
source hash. In a mixed-format shared build, GTF rows follow the other
annotation rows. Independently scoped inputs resolve GTF loci separately.
