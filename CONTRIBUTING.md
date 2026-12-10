# Contributing

Use the repository's pinned Rust toolchain and run the following checks before
submitting changes.

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings
cargo test --workspace --all-features --locked
```

Include a test of the observable coordinate, record, or query behavior when
changing annotation semantics. Use explicit synthetic expected values or a
named, versioned reference tool. Document format changes alongside
[the wire format](docs/INDEX_FORMAT.md). Keep code and commit messages in
English and use semantic commit subjects.
