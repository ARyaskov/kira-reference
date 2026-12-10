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
genomic coordinates remain ascending within each block. Origin wrapping and
circular overlap queries are pending.
