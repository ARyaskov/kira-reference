# KREF consumer builds

## Using the published reference

The four consumers in [consumers.json](consumers.json) declare
`kira-reference = "=0.1.0"` as an optional crates.io dependency.
Use Rust 1.100.1 or later. Run these commands from a consumer checkout.

```sh
cargo build --release --locked --features kref
cargo tree --locked --features kref -i kira-reference
```

The inverse tree should show one copy of kira-reference. Default builds
leave KREF disabled. The kref feature forwards to the CRAM reader in
kira-count with hts and to the aligner in kira-bio-tools with cli.
Enabling kref alone with `--no-default-features` leaves those optional
adapters disabled.

The pinned consumers are kira-bam 0.6.5, kira-count 0.2.1,
kira-ls-aligner 0.10.4 and kira-bio-tools 0.12.4. Each consumer builds
from its Git revision. Registry checks resolve its dependencies from
crates.io, including kira-bam for the aligner and both kira-bam and
kira-ls-aligner for kira-bio-tools. The consumer itself need not be
published to crates.io.

## Checking the consumer matrix

From the kira-reference checkout, use Python 3.11 or later. To test and
build all four tools against the published reference in a new directory,
place the four consumer checkouts next to kira-reference and run the following.

```sh
export CARGO_TARGET_DIR="$PWD/target"
python3.12 -B integrations/registry.py build "$(mktemp -d)/consumers"
```

This reads the current sources, checks the resolved reference version
and source, exercises the adapters and builds the release binaries
`kira-bam`, `kira-count`, `kira_ls_aligner` and `kira-bt`. Cargo reports
the original registry identifier even when a source mirror is configured.

To test changes in the reference checkout before publishing a new build,
use the local integration checks. These work on temporary copies and do
not change the consumer manifests or their lockfiles.

```sh
python3.12 -B integrations/check.py kira-count --locked-consumers --offline
python3.12 -B integrations/prepare.py target/count-bundle kira-count --bundle
```

The first command checks the pinned revisions, moves the prepared tree,
and runs the feature matrix with local Cargo overrides. The second builds
a relocatable source bundle with relative dependencies. Omit `--offline`
if the Cargo cache is incomplete. Use `--projects DIR` to select another
parent directory. CI needs all pinned commits to be available remotely.

Repeat the matrix without local overrides using the same pinned sources.

```sh
for project in kira-bam kira-count kira-ls-aligner kira-bio-tools; do
    python3 -B integrations/check.py "$project" --locked-consumers
    python3 -B integrations/check.py "$project" --locked-consumers --published
done
```

Both runs require named tests to pass. The 10x Genomics PBMC 1k v3
fixtures cover STARsolo gene assignments from CRAM with FASTA and KREF,
complete hit groups and barcode tags, and molecular support in mpileup
and SOLID. The standalone BAM check requires a KREF-backed CRAM round
trip. An ignored or filtered required test fails the check.

| Reader | Earlier v1 | v1 with the metadata string flag |
| --- | --- | --- |
| Pre-flag reader | Yes | No |
| Current bundled reader | Yes | Yes |

The optional exact ID index is transient. It adds no on-disk flag.

### Independent checks for the pileup adapter

Run `python3 -B integrations/check.py kira-bio-tools --locked-consumers --external-tools`
to require the two depth comparisons and the independent BAM, MD and CRAM
round trip. Missing executables and filtered or ignored cases fail the run.
The runner uses `SAMTOOLS` and `BCFTOOLS` or resolves the names on PATH.
The Linux consumer job builds both tools from checksum-pinned 1.25 archives
using `integrations/build-oracles.sh`. The script requires Bash 5, a C build
environment, curl, shasum, and zlib, bzip2 and liblzma development headers.
A successful local bundle test does not establish remote revision availability.
