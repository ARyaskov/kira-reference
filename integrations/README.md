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
