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
