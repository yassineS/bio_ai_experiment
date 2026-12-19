#!/usr/bin/env bash
# Build the last project-pinned samtools with draft CRAM 4 support.
# Keep the active 1.25 submodules and all non-CRAM-4 tests independent.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
checkout_oracle() {
    local tool=$1 revision=$2 dest=$3
    git init -q "$dest"
    git -C "$dest" fetch --quiet --depth 1 "https://github.com/samtools/$tool.git" "$revision"
    git -C "$dest" checkout -q --detach FETCH_HEAD
}
checkout_oracle htslib cdf22929aad8dde719c1b2070ad565ac9dd76c02 "$build/htslib"
checkout_oracle htscodecs 295a940d87eb6f5a9ca8c0fe58fb98a45bca31df "$build/htslib/htscodecs"
checkout_oracle samtools e406d9eb0f7051b04c98a00f9aeb8f3de11b85dc "$build/samtools"
(
    cd "$build/htslib"
    autoreconf -i
    ./configure --disable-libcurl --disable-s3 --disable-gcs
    make -j4 lib-static
)
make -C "$build/samtools" -j4 samtools
mkdir -p bin/cram4
cp "$build/samtools/samtools" bin/cram4/
