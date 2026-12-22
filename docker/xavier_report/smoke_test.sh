#!/usr/bin/env bash
# Smoke test for nciccbr/ccbr_xavier_report.
# Run inside the container from the folder that holds smoke_test.qmd; the
# Dockerfile header shows the docker command. Writes smoke_test.html next to
# this script so the result can be opened in a browser.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# Quarto needs writable cache, data and home directories.
export HOME="$work/home" XDG_CACHE_HOME="$work/cache" XDG_DATA_HOME="$work/data"
mkdir -p "$HOME"

echo "quarto $(quarto --version) | $(R --version | head -1) | $(python3 --version) | $(samtools --version | head -1)"

cp "$here/smoke_test.qmd" "$work/"
(cd "$work" && quarto render smoke_test.qmd --to html --output smoke_test.html)
out="$work/smoke_test.html"

grep -q "SMOKE_TEST_RENDERED: " "$out" || { echo "FAIL: final chunk did not run"; exit 1; }
for marker in plotly datatables bslib-card "data:image/png;base64"; do
    grep -q "$marker" "$out" || { echo "FAIL: '$marker' not found in the report"; exit 1; }
done
if grep -q -E '<(script|link|img)[^>]+(src|href)="https?://' "$out"; then
    echo "FAIL: the report loads remote resources, so it is not self-contained"; exit 1
fi

cp "$out" "$here/smoke_test.html"
echo "PASS: $(grep -o 'SMOKE_TEST_RENDERED: [0-9]* variants' "$out" | head -1); wrote $here/smoke_test.html ($(du -h "$out" | cut -f1))"
