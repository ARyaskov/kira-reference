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

BED accepts 3 to 6 columns or 12 columns with explicit blocks. See
[format coverage](FORMATS.md) for genePred, refFlat and conversion limits.
The CLI recognizes .gff3, .gtf, .bed, .genePred and .refFlat with optional
compression suffixes. Use --input-format to override detection.
[Validation profiles](VALIDATION.md) check selected provider constraints.
GFF2 and complete provider certification remain outside this scope.
