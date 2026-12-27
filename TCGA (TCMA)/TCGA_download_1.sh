#!/bin/bash
#download microbiome + xena TCGA exp

set -u
BASE="https://research.repository.duke.edu/record/152/files"
OUT="tcma_full"
mkdir -p "$OUT"; cd "$OUT" || exit 1

FILES=(
  "taxonomy.txt"
  "metadata.WGS.solid.sample.txt"
  "metadata.WXS.solid.sample.txt"
  "bacteria.WGS.solid.sample.relabund.txt"
  "bacteria.WXS.solid.sample.relabund.txt"
)

get() {  # get <filename>
  local f="$1"
  [ -s "$f" ] && [ "$(wc -c < "$f")" -gt 100000 ] && { echo "have $f"; return 0; }
  for a in $(seq 1 12); do
    wget -q --no-check-certificate -O "$f" "$BASE/$f"
    local sz; sz=$(wc -c < "$f" 2>/dev/null || echo 0)
    if [ "$sz" -gt 100000 ]; then echo "ok   $f  (${sz} bytes)"; return 0; fi
    echo "  staging $f (try $a, got ${sz} bytes) — waiting 15s"; sleep 15
  done
  echo "FAILED $f after retries"; return 1
}

for f in "${FILES[@]}"; do get "$f"; done

cd ..
XENA="HiSeqV2_COADREAD.gz"
[ -s "$XENA" ] || curl -L -o "$XENA" "https://tcga.xenahubs.net/download/TCGA.COADREAD.sampleMap/HiSeqV2.gz"
echo "expression: $XENA ($(wc -c < "$XENA" 2>/dev/null) bytes)"
echo "---"; ls -la "$OUT" "$XENA"
