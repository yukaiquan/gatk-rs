#!/bin/sh
# Restricted numerical comparison on artificial alleles. No BAM or VCF I/O.
set -eu
if [ "$#" -ne 1 ]; then
    echo "usage: sh scripts/spanning_deletion_map_audit.sh /absolute/path/to/gatk-package-4.7.0.0-local.jar" >&2
    exit 2
fi
jar=$1
case "$jar" in /*) ;; *) jar="$(pwd)/$jar";; esac
expected=882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365
actual=$(sha256sum "$jar")
if [ "${actual%% *}" != "$expected" ]; then
    echo "unexpected Broad GATK JAR checksum" >&2
    exit 1
fi
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
java -cp "$jar" scripts/StarProbe.java > "$tmp/broad"
cargo test --locked --offline --lib spanning_deletion_mapping_matches_broad_probe -- --nocapture > "$tmp/rust.log"
sed -n 's/^broad-span //p' "$tmp/rust.log" > "$tmp/rust"
test "$(wc -l < "$tmp/broad")" -eq 30
diff -u "$tmp/broad" "$tmp/rust"
cat "$tmp/rust"
