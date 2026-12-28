#!/usr/bin/env bash
# Only the executable paths go to stdout for use with GITHUB_ENV.
set -euo pipefail
root=${1:?provide an empty build directory}
mkdir -p "$root"
cd "$root"
build_tool() {
    local name=$1 checksum=$2 version=1.25
    local archive="$name-$version.tar.bz2"
    shift 2
    curl -fsSL --retry 3 -o "$archive" "https://github.com/samtools/$name/releases/download/$version/$archive"
    printf '%s  %s\n' "$checksum" "$archive" | shasum -a 256 -c - >&2
    tar -xjf "$archive"
    (
        cd "$name-$version"
        ./configure --disable-libcurl --disable-ref-cache "$@"
        make -j2 "$name"
    ) >&2
    printf '%s=%s/%s-%s/%s\n' "${name^^}" "$PWD" "$name" "$version" "$name"
}
build_tool samtools 8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1 --without-curses
build_tool bcftools f96e583d2315998645bb56756f1c8f230c489512db2655b0f623198ebc8a2d99
