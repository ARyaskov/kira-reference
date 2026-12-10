# Architecture

The parser emits records and annotations of source text. The builder interns
strings and resolves structural references after all records are available.
It stages metadata and indexes in memory and spools sequence bytes to disk.
The publication step writes a new database in the destination directory and
makes it visible after writing the checksummed directory.

The database reader works from owned bytes or an immutable file mapping.
Fixed-width tables and string offsets enable borrowed views. Opening a mapped
database reads the header, directory, and assembly label. Accessors validate
individual references as they are used. Full verification additionally reads
all payload sections.

`projection::TranscriptProjection` builds an exon map on demand from structural
children. The library owns parsing and query semantics. The executable owns
arguments, diagnostics, output encodings, and exit status. Query execution
has no network path or implicit reference acquisition.
