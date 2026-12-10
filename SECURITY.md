# Security

Please report suspected vulnerabilities using the repository's private
vulnerability reporting feature if available. Include the affected revision,
operation, and a minimal description of the input.

For files whose lifetime you cannot control, use the owned snapshot API.
File-backed access requires an immutable backing file during the entire mapping
lifetime. See [KREF format and validation](docs/INDEX_FORMAT.md).

The security workflow audits the Rust lockfile and checks licenses, source
registries, and yanked dependencies. The project uses no advisory exceptions.
The release workflow places registry publication in a dedicated OIDC job.
See [local verification status](docs/ENGINEERING_REPORT.md).
