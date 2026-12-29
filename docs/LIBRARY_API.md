# Library API

```rust
use kira_reference::{BuildOptions, Lookup, ReferenceBuilder, ReferenceDb};
use kira_reference::annotation::Format;
use std::io::Cursor;

fn build_and_query(path: &std::path::Path) -> Result<(), kira_reference::Error> {
    let mut builder = ReferenceBuilder::new(BuildOptions::default())?;
    builder.add_annotation(
        Cursor::new(b"chr1\tfixture\tgene\t5\t7\t.\t+\t.\tID=g1\n"),
        Format::Gff3,
    )?;
    builder.finish(path)?;
    let db = ReferenceDb::open(path)?;
    for id in db.lookup(Lookup::Id("g1"))? {
        assert_eq!(db.feature(id?)?.interval.start(), 4);
    }
    Ok(())
}
```

`ReferenceDb` owns the backing bytes. `FeatureRef`, the attribute value
iterator, and sequence slices borrow from it. An immutable database can
be shared by concurrent callers. `FeatureId` values are generation-local.
Exact lookups use row order. Overlaps use coordinate order. Graph traversal
uses stable physical row order.

Use `input::open` for compressed sequential input,
`fai::IndexedFasta::copy_span` for buffered plain FASTA spans, and
`projection::TranscriptProjection` for coordinate mapping. Library errors
are returned to the caller.

## Buffered sequence reads

Use `copy_sequences` to append reference spans to one writer in request
order. A batch reuses its read buffer across overlapping blocks. For repeated
reads of a file generation that will remain immutable, configure a bounded
block cache with `ReferenceDb::with_sequence_cache`. Its budget covers the
retained sequence payload. Concurrent reads can additionally retain active
blocks and their working buffers. The default buffered reader checks the
file blocks on each call. Full checksum verification always reads the file.

## Streaming identities and database ownership

Use `ReferenceDb::sequence_identities()` for FASTA order and
`ReferenceDb::source_identities()` for input order. Both return fallible
iterators. Consume every item to check all row shapes. They decode one
record at a time, including escaped identifiers. The sequence row requires
the canonical v1 fields `name`, `length`, `M5`, `sha256` and `sha512t24u`.
The typed adapters reject missing or additional sequence fields.
`identity_json()` checks JSON syntax and borrows the original manifest.
Use `verify` for semantic checks or `verify_fasta` to check source bases.

Create `ReferenceNames` from the same open database used by
`map_sam_dictionary`. The check also applies in subset mode. Export each
`FeatureRef` through an `AnnotationExport` bound to that database. A second
open of the same path creates a separate reader identity.

`ReferenceScope::Postings` supports exact ID, type and attribute lookups.
It skips features, attributes and the contig dictionary. Open
`ReferenceScope::Identifier` when the caller also needs the feature rows.
