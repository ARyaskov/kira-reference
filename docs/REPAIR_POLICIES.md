# Repair policies

GTF inference adds missing gene and transcript rows using the minimum child
start and maximum child end. Inferred rows carry the source
`kira-reference` and applicable identifier attributes. Incompatible loci and
conflicting inferred gene assignments produce errors. Present rows are
preserved. Use `normalize --streaming` to transform field syntax without adding rows.

The current CLI provides no repair command. Trimming, clipping, swapping
coordinates, merging overlaps, rewriting identifiers, and fixing CDS phases
require separately specified biological policies and validation.
