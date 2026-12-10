# Reference identity

An assembly label is stored as user-provided text. Sequence names and lengths
can be enumerated. In a combined build a contig with annotation coordinates
must appear in FASTA, and annotated positions and declared bounds must fit
the supplied sequence. Different assemblies can share the same names and
lengths. Pair pinned assembly and annotation inputs before building.

The database's section CRCs serve as corruption checks. Accession metadata,
per-source cryptographic digests, refget identifiers, assembly aliases,
provenance manifests, and automatic matching of separately acquired releases
remain pending.
