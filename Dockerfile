FROM rust:1.100.1-slim-trixie@sha256:391b75c3f92c9be38199a8c5b93a4e05394f1b33e288aac99f327706f918a578 AS build
WORKDIR /src
COPY . .
RUN rustc --version && cargo build --release --locked --bin kira-reference

FROM debian:13.8-slim@sha256:8aa5a7bf5a1955bddbe7d74fcdd0b91ab30e74362a8b73af672b0481b35b44a0
COPY --from=build /src/target/release/kira-reference /usr/local/bin/kira-reference
LABEL org.opencontainers.image.source="https://github.com/ARyaskov/kira-reference"
LABEL org.opencontainers.image.licenses="MIT"
USER 65532:65532
WORKDIR /work
ENTRYPOINT ["/usr/local/bin/kira-reference"]
