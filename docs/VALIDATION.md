# Validation

`validate` accepts an annotation file, runs the same parser and graph
validation as the builder, and removes its temporary database. Most parse
errors include the source line. A failed input poisons the builder so a
partial generation cannot be published.

The builder checks duplicate identifiers and multipart compatibility,
unresolved structural parents, cycles, conflicting GTF groups, duplicate
FASTA names, FASTA alphabet, and FASTA and declared sequence-region bounds.
`verify` checks database checksums, directory bounds, coordinate order,
individual feature references, content of string references, and both
directions of each graph edge. A CRC detects accidental damage. Authenticity
requires independently verified source and file identity.

Provider-specific checks, ontology validation, comprehensive biological
validation, and a machine-readable multi-error report are pending.
