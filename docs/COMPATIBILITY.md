# Compatibility

## Supported interface

| Area | Commands and behavior |
| --- | --- |
| Database | `build`, `create`, `inspect`, `identity`, `verify` |
| Queries | `get`, `region`, `region-blocks`, `parents`, `children`, `ancestors`, `descendants`, `aliases`, `query`, `explain`, `nearest` |
| Enumeration | `features` or `export`, `genes`, `transcripts`, `stats`, `gene-map` |
| Direct annotation | `validate`, `normalize` or `convert` |
| Coordinate and reference access | `project`, `sequence`, `index`, `faidx`, `tabix` |
| Spliced sequences | `transcript-sequence`, `cds`, `translate` |
| Interchange | `export-saf`, `dict`, `check-dict`, `assembly-report` |

Annotation queries accept positional database paths or `--db`, an optional
`--type`, and `--format tsv|gff3|gtf|bed|bed12|jsonl`. Bed output projects to BED3.
TSV emits contig, start, end, type, strand, and ID. JSON Lines includes
ordered attribute entries and source metadata. `get --version-insensitive`
reports multiple distinct ID matches as an error. `query --attribute KEY=VALUE`
can be repeated. `build` accepts repeated inputs and an exact
`--input-format gff3|gtf|bed|gene-pred|ref-flat` override.
See [format limits](FORMATS.md) and [nearest distance conventions](COORDINATES.md).

No exact output compatibility with the listed annotation tools is claimed.
A normalized GFF3 output contains parsed fields and attributes in order and
can differ in encoding, headers, and inferred records from the source.

## Reference implementations

- gffutils 0.13 matched ten expected identifier sets through public CLI queries
  for GFF3. Version 0.14 is also checked locally and pinned in CI. SQLite import and export are absent.
  [gffutils](https://github.com/daler/gffutils)
- gffread 0.12.9 provides a release reference for future flag-level work.
  No gffread flag or command is accepted as a compatibility alias.
  [gffread release](https://github.com/gpertea/gffread/releases/tag/v0.12.9)
- AGAT 1.7.0 is a release reference. KREF normalization and physical feature
  counts have related use cases. Script-level differential results are pending.
  [AGAT release](https://github.com/NBISweden/AGAT/releases/tag/v1.7.0)
- pyfaidx 0.9.5 matched FAI bytes and three contiguous reference spans.
- pysam 0.24.1 matched BGZF FAI bytes, five sequence spans and four tabix
  queries. See [the measured coverage](ENGINEERING_REPORT.md) for kira-count
  and the real-data reference comparisons.
- GFFx indexes GFF3 annotations for ID and interval extraction. KREF supports
  a distinct database format with optional reference sequence and persistent
  attribute and relationship indexes. A matched GFFx runtime comparison is
  pending. [GFFx project](https://github.com/Baohua-Chen/GFFx)

Machine-readable coverage is in [compatibility.json](compatibility.json).
