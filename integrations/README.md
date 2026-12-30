# KREF consumer builds

## Using the published reference

After publishing kira-reference 0.1.0, run this once from the reference
checkout with Python 3.11 or newer and Rust 1.100.1. Keep the four sibling
checkouts at the revisions listed in [consumers.json](consumers.json).
The command reads local sources including any edits. Use a fresh output
directory and an absolute Cargo target directory to share compiled dependencies.

```sh
export CARGO_TARGET_DIR="$PWD/target"
python3.12 -B integrations/registry.py build "$(mktemp -d)/consumers"
```

The command checks Cargo metadata for a single registry dependency on
`kira-reference = "=0.1.0"`, checks minimal builds, runs adapter tests and
builds release binaries with `--features kref`. The resulting executables
are `target/release/kira-bam`, `target/release/kira-count`,
`target/release/kira_ls_aligner` and `target/release/kira-bt`.
The checkouts stay unchanged. Keep Cargo source replacement disabled to
download from crates.io. Cargo metadata reports the original registry
identifier even when a local mirror supplies the archive.

The published kira-bam 0.6.3 and kira-ls-aligner 0.10.1 lack the kref
feature. This build uses local copies of those two adapters. The count
and bio-tools features forward kref only when the optional adapter is active.

## Permanent registry dependencies

For a permanent switch, run the following in order on clean source
checkouts. The versions below are proposed patch releases. Confirm their
availability before use. Each promote command checks the registry versions,
tests a temporary copy and then updates one working tree. It does not commit,
push or publish. Review the diff, commit and publish each adapter separately
before promoting its dependent package.

```sh
export CARGO_TARGET_DIR="$PWD/target"
python3.12 -B integrations/registry.py promote kira-bam 0.6.4
python3.12 -B integrations/registry.py promote kira-ls-aligner 0.10.2
```

Once the two adapter releases are available from crates.io, run the following.

```sh
python3.12 -B integrations/registry.py promote kira-count 0.1.1 --adapter-version 0.6.4
python3.12 -B integrations/registry.py promote kira-bio-tools 0.12.3 --adapter-version 0.10.2
```

Use `cargo build --release --locked --features kref` in each migrated checkout.
The default features stay unchanged. The source preparation commands below
target the pinned pre-migration revisions.

## Pre-publication source builds

An optional path dependency is resolved even if its feature is disabled.
Until the reference crate is published, each consumer standalone manifest
keeps the integration requirements in package metadata. A normal checkout
needs no sibling directories. To include KREF, use a new directory and a
checkout containing the adapter sources for each requested project.

```sh
python3 integrations/prepare.py target/count-integration kira-count
cargo test --locked --manifest-path target/count-integration/kira-count/Cargo.toml --features kref --test kref
```

Use Python 3.11 or newer. Pass `--projects DIR` to select a different parent
of the consumer checkouts, and `--offline` with an existing Cargo cache.
Generation takes a snapshot of the selected source and tests and seeds
resolution with its existing lockfile. Recreate it in a new directory after
edits. The reference library is linked directly from the current repository.
The generated manifest uses the reference crate's Rust minimum, independently
of the standalone consumer minimum. Generated packages are for local testing.

The integration manifest uses weak forwarding. With the standard `hts`
feature, kira-count prepares local kira-bam with its KREF reference adapter.
With `cli`, kira-bio-tools prepares local kira-ls-aligner for `solid`.
Disabling either optional dependency leaves it disabled. Exercise both paths
with the corresponding integration manifests and these test selections.

* `kira-count` uses `--test indexed_and_cram`.
* `kira-bio-tools` uses `--test solid_depth_windows`.

Both tests include a same-length reference mismatch as a negative control.

## Relocatable consumer builds

Until kira-reference is on crates.io, use the version-checked source bundle
for a regular Cargo feature build without sibling repositories at build time.

```sh
python3 integrations/prepare.py target/count-bundle kira-count --bundle
cd target/count-bundle/kira-count
cargo build --locked --features kref
```

Move the entire bundle together. The optional dependency uses a relative
path and an exact version. Its source and any forwarded adapters are copied
at preparation time. The consumer's original manifest is unchanged.
The bundle is for source builds, not registry publication.

Run `python3 integrations/check.py kira-count` from the reference repository
to check a relocated copy with and without the adapter. Supported projects
are kira-bam, kira-count, kira-ls-aligner and kira-bio-tools. Pass
`--offline` to use a populated Cargo cache. CI tests the Python checks and starts the consumer matrix on pushes to main,
pull requests and reusable workflow runs. The matrix checks out the exact revisions in
`consumers.json`. Missing revisions, local changes and absent adapters fail
the check. Run `python3 -B integrations/check.py kira-count --locked-consumers`
to reproduce that check. Push the tested consumer commits before relying on
remote CI. Update the pins together with each cross-repository validation.
The Rust suite exercises both pre-flag and current KREF v1 metadata.

## Registry manifest rehearsal

Use `--registry-manifests` instead of `--bundle` for a release rehearsal.
Each generated Cargo.toml declares an ordinary optional versioned dependency
and forwards the kref feature to optional consumers. Only the surrounding
`.cargo/config.toml` overrides unpublished packages with local sources.
Run Cargo from within the generated consumer directory to discover the
override. The consumer matrix moves this tree and tests both feature states
and the adapter without default features.

The legacy `--published` check requires the exact pinned adapter versions
to support kref on crates.io. This is unavailable for the pinned count and
bio-tools manifests. Use the registry build above during the transition.
Do not ship a rehearsal lockfile as proof of registry availability.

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
