# Annotation dialects

GFF3 accepts UTF-8 records, percent-encoded text, multivalued attributes,
forward references, comments, directives, sequence regions, and embedded
FASTA. Comments and directives remain accessible as an ordered side list.
Their adjacency to individual features and original field spelling are
outside the normalized representation.

GTF accepts quoted attributes, escaped quotes and backslashes, repeated
keys, a single bare token where widely used, and an optional last semicolon.
The builder assigns structural relationships from `gene_id` and
`transcript_id`. If explicit rows are missing, it infers gene and transcript
spans from their children. GTF normalization infers those spans by default. Use `--streaming` to
convert records independently. See [normalization modes](NORMALIZATION.md).

BED input covers columns 3 through 6. The parser rejects extra columns to
avoid losing block geometry. The CLI detects format through extensions
`.gff3`, `.gtf`, and `.bed` with an optional compression suffix. Provider
certification, GFF2, BED12, genePred, refFlat, and complete strict and permissive
policies are pending.
