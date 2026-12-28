# Coordinates

Library intervals, TSV, BED, JSONL, and projection coordinates use 64-bit
zero-based half-open spans. GFF3 and GTF ordinary feature records use one-based
inclusive start and end positions. A single-base feature at position 9 maps
to `[8, 9)`. Adjacent intervals share no bases. The CLI region spelling
`chr1:9-10` selects `[8, 10)`.

GFF3 types `insertion_site` and `SO:0000366` with equal start and end mark a
boundary immediately after that base. Empty intervals have no overlaps. The
normalized writer exports an empty span only when the declared type and a
positive boundary make this convention explicit.

Contigs are exact strings. No coordinate transformation is inferred from
assembly or chromosome spelling. The projection API accepts disjoint direct
exons on a known strand and returns blocks in transcript order. Reverse-strand
genomic coordinates remain ascending within each block.

A full GFF3 landmark spanning positions 1 through the contig length declares
circular geometry with `Is_circular=true`. The landmark can precede or follow its
features and must agree with the FASTA and sequence-region lengths when supplied.
An origin-spanning row uses a virtual end beyond the landmark length. KREF v1
stores its two physical segments with a shared source ID when an ID is present
and a `kref_circular_origin` attribute for transcript ordering. Anonymous
rows receive a `kref_circular_group` attribute to link their physical parts.
A split CDS
retains the phase of its first segment in transcription order and computes the
phase of its second segment from the number of bases carried across the origin.
Circular GFF3 export emits these segments within physical contig bounds.

The `region`, `region-blocks`, `query`, and `sequence` commands accept a
start greater than the end on a declared circular contig. For example,
`MT:13-5` selects positions 13 through the end of MT, followed by positions 1
through 5. Annotation queries deduplicate physical rows shared by the two
windows and emit both parts of a split row. Nearest distances use the linear
coordinate space. Wrapping alignment or pre-blocked features require an
explicit split in the input.

For nonempty intervals, `nearest --distance` adds a seventh TSV column.
The default `--distance-policy gap` counts intervening bases and ties
overlapping and adjacent features at zero. The `bedtools` policy returns
zero for an overlap, one for adjacency and gap plus one for separated
intervals. All ties are returned in coordinate order. This covers the
unsigned distance convention of [closest -d](https://bedtools.readthedocs.io/en/latest/content/tools/closest.html).
An absent contig yields no rows. No placeholder feature is emitted.

A structural identifier can describe several physical rows on one contig and
strand. Transcript extraction combines the direct children of its parts, with
shared child rows counted once. Graph-aware GTF export uses
`kref_multipart_id` on multipart gene and transcript declarations to preserve
their grouping on reimport.
