# Changelog

## 0.1.0 (unreleased)

- Read common UTF-8 GFF3, GTF, BED3 through BED6, BED12, genePred, refFlat and FASTA inputs.
- Finalize the development KREF v1 layout with compact postings, interval
  maxima, reference digests and buffered sequence verification.
- Spill build tables and merge sorted runs with deterministic output.
- Validate annotation profiles, CDS phases and FASTA alphabets.
- Reconstruct transcript and coding sequences and translate genetic codes 1 and 2.
- Add grouped SAF export, BGZF reference access, sequence dictionaries and assembly reports.
- Use standard AVX2 and NEON intrinsics with a scalar fallback.
- Build deterministic KREF databases with physical record, relationship,
  identifier, overlap, and attribute indexes.
- Verify KREF checksums and inspect database headers independently of payloads.
- Read known immutable databases through a file mapping or use an owned
  snapshot with checksum verification.
- Build five-column plain FASTA indexes and copy coordinate spans using FAI.
- Project genomic and transcript intervals through annotated exons.
- Find tied nearest features and export direct transcript-to-gene mappings.
- Compare indexed annotation queries with gffutils on a shared fixture.
