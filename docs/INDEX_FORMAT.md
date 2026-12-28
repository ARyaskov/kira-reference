# KREF format version 1

The 320-byte header starts with `KREF\r\n\x1a\n`. The header contains the
little-endian version, a little-endian marker of 1, a width marker of 8, the
section count, flags, a CRC-32, and the complete file length. Flag bit 0 means
annotation input was present. Flag bit 1 means FASTA input was present.
Flag bit 2 selects a separate metadata string pool.
The header CRC is computed with its own four bytes set to zero.

The directory has twelve implicit, fixed-order section entries. Each entry
contains a 64-bit absolute offset, a 64-bit byte length, a 32-bit CRC, and
32 reserved zero bits. Sections begin on eight-byte boundaries, do not
overlap, and lie inside the declared file length. All row words are unsigned
little-endian 64-bit values. Text references are byte offset and length
pairs into a UTF-8 string pool.

| Section | Contents |
| --- | --- |
| Strings | Interned UTF-8 annotation strings |
| Features | Contig, source and type text pairs, start, end, strand byte, phase, score bits, attribute row start and count |
| Attributes | Packed key, packed value, group number |
| Lookup | Tagged row ID, packed key, packed value, sorted by decoded keys |
| Coordinates | Contig pair, start, end, row ID |
| Graph | Tagged owner row, adjacent row |
| Contigs | Contig pair, sequence offset and sequence length |
| Sequences | Flat, case-preserved sequence bytes |
| Metadata | Assembly and JSON manifest text pairs followed by metadata strings when flag bit 2 is set |
| Comments | Encounter-ordered text reference pairs |
| Sequence checksums | One little-endian CRC-32 per 64 KiB sequence block, including the final partial block |
| Interval maxima | Complete binary max-end tree over 32-row blocks of the coordinate table |

With flag bit 2 set, the assembly, manifest, and all contig text pairs
refer to the string pool after the 32-byte metadata prefix. Source, type,
attribute, lookup, and comment strings refer to the Strings section.
Earlier v1 files have a 32-byte Metadata section and reference the
Strings section for all text pairs. The reader accepts both layouts.
New files keep format version 1 and require a reader that recognizes bit 2.

Packed text uses 39 high offset bits and 25 low length bits. The top two
posting ID bits encode the category. The top graph owner bit encodes direction.
Coordinates retain their full 64-bit range. Early development snapshots
with different directories must be rebuilt from source inputs.

The interval tree is empty when there are no coordinate rows. Otherwise its
leaf count is the smallest power of two covering all blocks, with zero-valued
padded leaves. Word zero is reserved and the root is word one. A node at word
`i` has children at `2i` and `2i+1`.

Missing phase is encoded as 3. Missing scores and sequence length use
`u64::MAX`. Lookup categories 0 to 3 represent exact ID, feature type,
attribute pair, and alias. Graph directions 0 and 1 lead to parents and
children respectively.

The reader checks the header CRC, file size, and row widths before any
query. Checked section access prevents out-of-bounds reads from malformed
references. Snapshot opening also verifies section CRCs. Mapped opening
defers section CRCs to explicit verification. Callers of the mapped API
must ensure the backing file cannot change or be truncated for the lifetime
of the handle. A mapping is read-only from the process's perspective.

The builder writes a temporary file, synchronizes its contents, and publishes
it without replacing an existing destination. Full power-failure durability
and extensible version migration are pending. Version 1 is an unreleased
format and can change before a public compatibility guarantee.
