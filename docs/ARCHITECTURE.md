# Architecture

The parser emits records and annotations of source text. The builder interns
strings and resolves structural references after all records are available.
The builder spools sequence bytes, spills feature and attribute rows, and
merges sorted coordinate and lookup runs under a staging budget. GTF input uses
a temporary snapshot for locus inference. Dictionaries
and inferred identifiers still need resident memory.
The publication step writes a new database in the destination directory and
makes it visible after writing the checksummed directory.

The reader supports owned snapshots, buffered sequence blocks, and immutable
file mappings. Use copy_sequence for portable access across all three modes.
Fixed-width tables and string offsets enable borrowed views. Opening a mapped
database reads the header, directory, and assembly label. Accessors validate
individual references as they are used. Full verification additionally reads
all payload sections.

`projection::TranscriptProjection` builds an exon map on demand from structural
children. The library owns parsing and query semantics. The executable owns
arguments, diagnostics, output encodings, and exit status. Query execution
has no network path or implicit reference acquisition.

The CLI separates argument definitions, validation, and output encoders.
The reader delegates integrity checks to db/verify.rs. Model queries use
type posting ranges, preserving physical row order across synonyms.
TraversalDirection selects ancestor or descendant walks explicitly.

Sequence, identity and dictionary commands open only their required tables.
Automatic opening uses private temporary snapshots for tables that exceed the
resident allocation budget. The operating system pages these snapshots.
Temporary disk capacity and the operating system page cache are separate from
the resident allocation budget. Only explicit immutable mapping uses the
original file as a mapping.

The builder stages unresolved parent claims as fixed-width rows and resolves
them against the identifier dictionary. It externally sorts and deduplicates
both directions of the graph before checking for cycles. The cycle check
can page its indegree and worklist arrays from a private temporary file.
The builder writes the backing storage before mapping to detect short writes.
The string pool, identifier lookup, GTF inference state and strict source
identifier sets remain resident.
