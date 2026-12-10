# Releasing

The release workflow starts on a semantic version tag matching the package
version. It gates packaging on the reusable correctness, compatibility, and
security jobs. Archives carry SHA-256 checksums. A CycloneDX dependency
inventory is produced in a separate job. Successful publication to crates.io
precedes creation or completion of a GitHub Release.

Set up the repository's `crates-io` environment and register the
`release.yml` workflow as the crate's trusted publisher. The crate owner must
perform the initial registration if crates.io requires an existing crate.
Restrict the environment and protected tags to the intended release owners.
[Trusted Publishing setup](https://crates.io/docs/trusted-publishing)

Before tagging, run `cargo package --locked` and
`cargo publish --dry-run --locked`. Review the CI matrix results including
actual NEON runtime evidence. The workflow targets GNU and musl Linux on
both architectures, x86_64 Windows, and both macOS architectures. Linux
musl artifact viability and native runs outside this Linux host remain
unverified.

If the crate publishes and release attachment fails, rerun the failed
attachment job. It accepts existing assets only when their bytes match
the supplied artifacts. If a publish attempt has ambiguous status, verify
the registry version and archive checksum before handling the failed job.
The automated workflow remains locally unexecuted and no tags have been
created.

## Additional package formats

The Dockerfile pins a Rust 1.100.1 build image and a Debian 13.8 runtime
image. The runtime uses a numeric unprivileged user. Mount a writable
workspace for build outputs. The OCI image manifests were inspected for
amd64 and arm64. A Docker daemon was unavailable to this task.

The local Bioconda recipe uses the checkout as its source. A channel
submission requires a published source archive and its verified checksum.
The Nextflow and Snakemake examples use the installed executable and stage
their own reference inputs. These integrations have not been executed here.
