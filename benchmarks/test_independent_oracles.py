"""Controls that distinguish scientific oracle checks from output agreement."""
from collections import Counter
import gzip
from pathlib import Path
import tempfile
import unittest

from check_count_oracle import count_alignments, exon_buckets, verify_count_output
from check_nonoverlap import disjoint, select_genes
from compare_recal import Depths, compare_to_pileup, samtools_depths


def gtf(feature, begin, end, group, chrom="22"):
    return f'{chrom}\tfixture\t{feature}\t{begin}\t{end}\t.\t+\t.\tgene_id "{group}";\n'


def sam(pos, cigar, flag=0, tags=()):
    return "\t".join(("read", str(flag), "22", str(pos), "255", cigar,
                      "*", "0", "0", "*", "*", *tags))


class OracleTests(unittest.TestCase):
    def test_exon_union_by_name_and_sam_filters(self):
        genes, buckets = exon_buckets((
            gtf("exon", 100, 105, "A"), gtf("exon", 100, 105, "A"),
            gtf("exon", 109, 110, "intronic"), gtf("exon", 115, 120, "B"),
            gtf("gene", 100, 120, "ignored"), gtf("exon", 100, 105, "other", "21"),
        ))
        got, status = count_alignments((
            sam(105, "1M8N1M"),    # A; the skipped reference span covers intronic.
            sam(105, "1M8D1M"),    # A; deletion is also not exon coverage.
            sam(105, "1M9N1M"),    # A + B, ambiguous.
            sam(115, "1M", tags=("NH:i:2",)),
            sam(115, "1M", flag=4),
            sam(115, "1M", tags=("NH:i:1",)),
            sam(121, "1M"),        # immediately after B, no feature.
        ), genes, buckets)
        self.assertEqual(got, {"A": 2, "B": 1, "intronic": 0, "other": 0})
        self.assertEqual(status, {"total_units": 7, "total_records": 7, "assigned": 3,
                                  "unassigned": 4, "missing_nh": 4, "multimapping": 1,
                                  "ambiguous": 1, "unmapped": 1, "no_feature": 1})
        verify_count_output("other\t0\nA\t2\nintronic\t0\nB\t1\n", got)
        with self.assertRaisesRegex(ValueError, "2 named counts differ"):
            verify_count_output("A\t1\nB\t2\nintronic\t0\nother\t0\n", got)

    def test_vcf_checks_allele_depths_and_rejects_empty_sites(self):
        expected = dict(samtools_depths((
            b"22\t100\tA\t5\t.,Ccc\tGGGGG\n",
            b"22\t101\tT\t2\t.*\tGG\n",  # Deletion marker excludes this position.
        )))
        self.assertEqual(expected, {("22", 100): ("A", 5, Counter(A=2, C=3))})
        correct = [(("22", 100), Depths("A", ("C",), 5, 5, (2, 3)))]
        self.assertEqual(compare_to_pileup(correct, expected)["snv_sites"], 1)
        with self.assertRaisesRegex(ValueError, "omitted 1 clean sites"):
            compare_to_pileup([], expected)
        with self.assertRaisesRegex(ValueError, "disagrees with SAMtools"):
            compare_to_pileup([(("22", 100), Depths("A", ("C",), 5, 5, (3, 2)))], expected)

    def test_whole_gene_selection_and_closed_window_disjointness(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / "source.gtf.gz"
            out = Path(temp) / "window.gtf"
            whole = gtf("gene", 100, 105, "whole") + gtf("exon", 100, 105, "whole")
            rows = (gtf("gene", 96, 104, "cut") + gtf("exon", 100, 104, "cut")
                    + whole + gtf("gene", 100, 105, "other", "21"))
            with gzip.open(source, "wt") as stream:
                stream.write(rows)
            sample = select_genes(source, out, "22", 100, 105)
            self.assertEqual(sample, {"genes": 1, "rows": 2, "observed_closed_span": [100, 105]})
            self.assertEqual(out.read_text(), whole)
            disjoint(sample, {"observed_closed_span": [106, 200]})
            with self.assertRaisesRegex(ValueError, "spans overlap"):
                disjoint(sample, {"observed_closed_span": [105, 200]})


if __name__ == "__main__":
    unittest.main()
