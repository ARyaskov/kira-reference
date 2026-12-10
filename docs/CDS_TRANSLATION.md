# CDS and translation

The feature model preserves CDS rows and their supplied phase, with
`0`, `1`, `2`, and missing phase represented explicitly. Phase is available
as annotation metadata. The current coordinate projection operates on
direct exon children.

Coding sequence reconstruction, genetic code selection, translation,
phase reconciliation, partial coding regions, and biological exceptions
remain outside the implemented command and library surface. See the
[GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
for the annotation phase field.
