# Consumer builds with local KREF support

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

The source manifests remain independent until the reference and forwarded
consumer versions are on the registry. After registry publication, use
`python3 -B integrations/check.py kira-count --published --locked-consumers`
or enable the manual CI input `published`. The runner creates a fresh lockfile
without local overrides and checks Cargo metadata for crates.io provenance
of the reference and any forwarded adapter dependency.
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
