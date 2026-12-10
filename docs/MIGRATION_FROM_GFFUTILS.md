# From gffutils

Build a KREF from the source GFF3 or GTF with `create`. Translate
`FeatureDB[id]` to `get --id`, immediate relationships to `parents` and
`children`, and recursive relationships to `ancestors` and `descendants`.
Use `region --region chr1:1-50` for overlap and `query --attribute KEY=VALUE`
for an exact decoded attribute match.

Existing SQLite files and Python callbacks are unavailable in KREF.
Query outputs represent physical rows and have deterministic ordering.
See [compatibility checks](COMPATIBILITY.md) for the tested comparisons.
