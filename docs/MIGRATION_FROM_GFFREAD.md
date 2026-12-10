# From gffread

Use `normalize input.gtf` for normalized GFF3 output and `validate input.gff3`
for parser and hierarchy checks. These preserve the native parser's feature
semantics and do not reproduce gffread's default feature selection.

Contiguous genomic spans can be retrieved with `sequence` or `faidx`.
gffread flags and transcript, CDS, and protein output are unavailable.
The pinned release for a future comparison is
[gffread 0.12.9](https://github.com/gpertea/gffread/releases/tag/v0.12.9).
