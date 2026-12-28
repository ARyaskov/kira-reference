# Reference interchange formats

| Format | Read or validate | Write |
| --- | --- | --- |
| BED12 | Build or create from `.bed` | `features --format bed12` |
| UCSC genePred and refFlat | Build or create from `.genePred` or `.refFlat` | Export supported block geometry as BED12 |
| GTF | Build or create from `.gtf` | `features --format gtf` for records with GTF identifiers |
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

GTF export requires `gene_id` and, for rows other than genes, `transcript_id`.
It preserves repeated attributes and escaping. The KREF structural
attributes `ID` and `Parent` are represented by GTF group identifiers.

The FAI specifies offsets in the uncompressed byte stream. The GZI supplies
matching compressed block offsets. Sequence reads preserve case and support
CRLF. Indexes must be built for the exact input bytes. Tabix requires an
installed HTSlib executable and accepts local files with their corresponding
indexes. Its output and interval semantics follow tabix.

Dictionary export follows the original FAI order. Dictionary checking compares
names and lengths without checking sequence content or reassigning names.
Assembly report output preserves GenBank and RefSeq accession fields separately,
including their stated relationship. It does not apply implicit chromosome aliases.

[UCSC formats](https://genome.ucsc.edu/FAQ/FAQformat.html) | [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf) | [BGZF and GZI](https://www.htslib.org/doc/bgzip.html) | [Tabix](https://www.htslib.org/doc/tabix.html)
