#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
QUERY_DIR="$ROOT_DIR/data/biomart_queries"
OUT_DIR="$ROOT_DIR/data"
BIOMART_URL="https://www.ensembl.org/biomart/martservice"

mkdir -p "$OUT_DIR"

download_query() {
  local query_file="$1"
  local out_file="$2"

  echo "Downloading $(basename "$out_file") from $(basename "$query_file")"
  curl -fsSL --data-urlencode "query@${query_file}" "$BIOMART_URL" -o "$out_file"

  if [[ ! -s "$out_file" ]]; then
    echo "Download failed or returned empty file: $out_file" >&2
    exit 1
  fi
}

# download_query \
#   "$QUERY_DIR/human_gene_coordinates.xml" \
#   "$OUT_DIR/human_gene_coordinates.tsv"

download_query \
  "$QUERY_DIR/human_gene_go_annotations.xml" \
  "$OUT_DIR/human_gene_go_annotations.tsv"

echo "Done. Files saved in: $OUT_DIR"
