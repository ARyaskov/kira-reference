# Reference interchange formats

| Format | Read or validate | Write |
| --- | --- | --- |
| BED12 | Build or create from `.bed` | `features --format bed12` |
| UCSC genePred, genePredExt and refFlat | Build or create from `.genePred`, `.genePredExt` or `.refFlat` | Export supported block geometry as BED12 |
| GTF | Build or create from `.gtf` | `features --format gtf` for representable gene and transcript hierarchies |
| SAM sequence dictionary | `check-dict db.kref --dict reference.dict` | `dict --fai reference.fa.fai` |
| NCBI assembly report | `assembly-report assembly_report.txt` | Ordered JSON sequence records |
| BGZF FASTA and GZI | `faidx --fasta ref.fa.gz --fai ref.fa.gz.fai --gzi ref.fa.gz.gzi --region chr1:1-10` | `index --bgzf` writes FAI. `bgzip -r` generates a GZI separately. |
| Indexed GFF3 | `tabix genes.gff3.gz --region chr1:1-10` | Prepare input and a TBI or CSI with HTSlib tabix |

`region` searches the enclosing interval. `region-blocks` searches explicit blocks
where available and the enclosing interval for other rows. Each matching
row appears once. `project --id` projects genePred and refFlat transcripts
through their stored blocks when there are no direct exon rows. genePred
accepts the ten-column form and refFlat accepts its eleven-column form.
refFlat gene names remain display names.

GTF export resolves gene and transcript groups from the parent graph,
using their original group identifiers when present and structural IDs
otherwise. A shared feature yields one record per transcript group.
Existing group attributes must describe at least one of those paths.
Unrepresentable hierarchies or conflicting identifiers produce an error.
Repeated non-group attributes and their escaping are preserved.

`check-dict --mode subset` validates the names and lengths supplied, while
`exact` requires a complete set and `ordered` also requires FASTA order.
`sequence` checks the complete set and requires an M5 digest on every entry
to match the reference manifest. The default subset check does not establish
sequence identity. Use `--aliases` for an explicit external-to-KREF name
mapping. Each external reference ID must resolve to a distinct canonical
contig. Use semantic verification to check the stored sequence against the
manifest.

The FAI specifies offsets in the uncompressed byte stream. The GZI supplies
matching compressed block offsets. Sequence reads preserve case and support
CRLF. Indexes must be built for the exact input bytes. Tabix requires an
installed HTSlib executable and accepts local files with their corresponding
indexes. Its output and interval semantics follow tabix.

Dictionary export follows the original FAI order.
Assembly report output preserves GenBank and RefSeq accession fields separately,
including their stated relationship. It does not apply implicit chromosome aliases.

[UCSC formats](https://genome.ucsc.edu/FAQ/FAQformat.html) | [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf) | [BGZF and GZI](https://www.htslib.org/doc/bgzip.html) | [Tabix](https://www.htslib.org/doc/tabix.html)

For an indexed `faidx --check-fai` request with BGZF and GZI, one streaming
pass verifies the FAI geometry and every compressed and uncompressed
offset in the GZI. Verification consumes the full BGZF stream before
emitting the requested sequence. The default path checks the offsets
encountered when seeking to the requested span.

FASTA reads stream fragments independently of line length. FAI construction
still requires consistent wrapping within each sequence and records its raw
line width, including LF or CRLF. An unwrapped chromosome and a final line
without a terminator are supported. FASTA header lengths remain bounded.

### Scoped query verification

Buffered single-operation readers verify the checksums of the sections they
consume. Identifier queries skip coordinate and graph indexes. Interval
queries skip identifier and graph indexes. Graph queries add relationships
to identifier access, and translation also checks the sequence blocks read.
A request for an unavailable index returns an error. Mixed queries and
annotation conversions use complete readers. Run `verify --level semantic`
to check the entire reference, including sections skipped by a single query.

For genePredExt, model validation checks annotated CDS ends against the spliced
coding length and initial exon frame. Coding interpretation rejects conflicting
end statuses even with partial translation enabled. A noncoding record can carry
unknown or non-applicable end evidence.

### Unresolved stop conversions and text export

When a target format requires a change in stop convention that cannot
be established, ordinary export keeps the original CDS coordinates.
The `kref_cds_stop_unresolved` attribute records the source convention
and reason alongside the v1 stop marker. Strict export with
`--require-resolved-stop-conversion` rejects unresolved changes, including
unsupported owners. A streaming failure can follow successfully written
records. Check the exit status before using a redirected output file.

BED3 and BED12 reject contig tokens containing ASCII whitespace or
control bytes after decoding. GFF3 normalization emits one version header,
keeps other double-hash directives and hash-bang pragmas in encounter
order, and rejects embedded FASTA. Ordinary comments are omitted.
