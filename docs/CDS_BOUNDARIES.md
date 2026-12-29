# Terminal CDS boundaries

Translation uses the coding model's source formats and completeness
annotations. A GFF3 CDS with a complete 3' boundary and an integral codon
count must end at an included stop. The biological validation profiles
report a missing stop as a warning. Adding unrelated BED or GTF rows does
not change this policy. A CDS assembled from segments with conflicting
source conventions receives a specific diagnostic. Translation and
graph-aware conversion reject that model pending review.

KREF v1 records source formats as physical row ranges in the optional
`annotation_rows` manifest field, without adding exported attributes.
Earlier KREF v1 files use their database-wide source format fallback.

A uniquely associated three-base stop annotation immediately following a GTF
CDS makes every full triplet inside the CDS internal, including the last one.
Validation and translation use the same boundary calculation. When no
terminal annotation proves a separate stop, the final integral coding
triplet retains its previous terminal interpretation.

Graph-aware GTF to GFF3 export incorporates a separately annotated
three-base stop when the transcript geometry puts it immediately after
the CDS and the spliced coding length after the initial phase is a multiple
of three. It does not duplicate a stop already in the CDS. When sequence
is available, the stop must also be valid under the model's genetic code.
If sequence contradicts the stop annotation or the source lacks a
resolvable stop, the CDS geometry is preserved and
`kref_cds_stop_unknown` records that the conversion could not establish
the terminal convention. Streaming normalization does not resolve
relationships or change CDS geometry.

Graph-aware GFF3 to GTF export moves the final three bases from the CDS
to separate `stop_codon` rows when the stop is confirmed by reference
sequence or existing codon features. Both exports preserve exon splits
and strand order, including adjacent exons with no intervening bases. Exported stop rows may carry `kref_codon_cds_id` to
identify the coding model when a transcript has multiple products.
Incomplete and exception-marked models are not repaired by export.

Reconstruction, validation, and export share the geometry and completeness
rules. Export preserves the existing CDS coordinates when the model fails
those checks. An annotated codon with unresolved coding model ownership
cannot establish an export boundary.


For bulk library export, reuse a single `formats::AnnotationExport` for the
reference. The default cache retains an estimated 64 KiB of conversion plans.
`with_cache_budget` adjusts the allowance for different workloads. A plan
stores whole-model decisions and the small set of terminal segment edits.
The budget applies to retained plans. The current model and its temporary
conversion state also use memory while a plan is being built.

When a complete GFF3 model cannot be converted to a separate stop, GTF
output records `kref_cds_stop_included=true` on the CDS. Reimport preserves
the included-stop requirement rather than treating the unresolved boundary as
a GTF CDS ending before the stop. To reject unresolved stop conversions
during graph-aware export, enable `AnnotationExport::require_resolved_stop_conversion`.

Existing stop pieces can partition the final three bases differently from the
physical CDS segments. Export compares their spliced coverage and preserves
the pieces exactly once. A conflicting or ambiguously owned stop annotation
prevents automatic conversion even when the FASTA contains a stop at the
coding boundary.

Use `translate --require-resolved-stop` or `CodingSequence::require_resolved_stop`
to reject unresolved geometry. A GTF stop must cover exactly the terminal
triplet or the following triplet without conflicting or extra pieces.
The placement check establishes geometry only, independently of base validation.

## Position-specific translation exceptions

[NCBI GFF3](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/)
uses `transl_except` on CDS records to specify how a genomic codon should be
translated. KREF supports complete local codons in the
[INSDC coordinate notation](https://www.insdc.org/submitting-standards/feature-table/),
including split and reverse-strand locations. A location must cover three
consecutive spliced bases, in transcription order, on a codon boundary after
the initial CDS phase. Identical declarations for the same model and codon
are combined. A conflicting declaration, a misplaced attribute or an invalid
location produces an `invalid_codon_override` diagnostic.

An explicit Met override can establish a nonstandard initiating codon. Sec
and Pyl require reference TGA and TAG respectively. An explicit TERM replaces
a complete codon with a stop and OTHER represents an unresolved amino acid
(`X`). Translation reports include the applied codon positions, genomic
positions and physical source rows. Validation continues to check the other
codons for independent problems.

For table 2 with an included stop, a one- or two-base TERM must be the
entire final in-frame remainder and match T or TA. The translated product
then ends in a stop. Evidence lists only genomic positions. The genomic
end remains incomplete while the translation can be complete. The genomic
CDS and stored sequence are unchanged. A redundant Sec feature must cover
all three genomic positions of an explicit Sec replacement in the same
coding model, contig and strand. Fragments with a shared GFF3 ID can cover
a codon split by an intron. Anonymous fragments can form a codon when they
cover the same override. Distinct feature IDs cannot complete one another.

Remote locations and
standalone exception features without a valid `transl_except` are outside
this translation policy. Format conversion remains conservative about
exception-marked CDS boundaries. A stop-like triplet alone provides no
evidence of a recoding exception.
