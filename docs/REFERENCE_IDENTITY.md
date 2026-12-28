# Reference identity

Supply `build --assembly NAME --assembly-accession ACCESSION --annotation-release RELEASE`.
The `identity` command returns the manifest. Labels are user assertions.
Source SHA-256 hashes cover decompressed input bytes including headers and line
endings. Each sequence has an exact SHA-256 preserving case, SAM M5 and
sha512t24u computed on uppercase unwrapped bytes. Sequence order follows FASTA,
independent of the sorted search dictionary. The latter two fields support
interchange on DNA sequences. They do not capture masking.

`verify DB --fasta GENOME` compares all contigs in input order including names,
lengths, bases and masking. Descriptions and wrapping may differ. Verify the
source manifest against a trusted release before relying on it.

Use `verify DB --level semantic --fasta GENOME` to check the complete chain.
The semantic scan recomputes the stored sequences' digests by contig name
and range. The FASTA comparison separately checks the external source
against the manifest. Algorithm revisions and input transformation counts
are described in the [feature model](FEATURE_MODEL.md).
