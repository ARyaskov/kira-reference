# Structural normalization and subset export

The default GTF normalization uses the same parent inference as reference
construction. Missing gene and transcript rows appear before their children.
Repeated attributes and original transcript and gene labels are preserved.
When a transcript shares its label with its gene, the structural transcript
identifier is disambiguated in the same way as during reference construction.

```sh
kira-reference normalize exons.gtf > normalized.gff3
kira-reference create normalized.gff3 --out normalized.kref
```

Use `--streaming` for GTF record conversion with no graph construction. It
can produce GFF3 fragments with unresolved parents. GFF3 and BED input
continue to use the streaming converter.

Use `--with-parents` alongside `--format gff3` when exporting filtered
records. The output includes all transitive structural parents of matching
features. Filters choose the matching rows, and then their ancestors are
included regardless of the filter. Each physical record appears once, after
its parents. This mode emits no embedded FASTA.

```sh
kira-reference region normalized.kref --region chr1:1-1000 \
    --type exon --format gff3 --with-parents > selected.gff3
```
