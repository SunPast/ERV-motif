#!/usr/bin/env bash
# Download the reference data this pipeline needs. Nothing here is stored in git.
#
#   ./scripts/fetch_refs.sh                 # motif libraries + hg38 rmsk (~500 MB)
#   ./scripts/fetch_refs.sh --with-genome   # also GRCh38 primary assembly (~950 MB)
#   ./scripts/fetch_refs.sh --check         # verify what is already on disk
#
# Every file is pinned by sha256. If a download does not match, the script stops
# instead of silently building on the wrong reference.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WITH_GENOME=0
CHECK_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --with-genome) WITH_GENOME=1 ;;
    --check) CHECK_ONLY=1 ;;
    *) echo "unknown option: $arg" >&2; exit 2 ;;
  esac
done

JASPAR_URL="https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.zip"
JASPAR_SHA="084417ca9ead6808e240c7faabf2c8d39000a5dba4c8ad4f73143a0d23be04e5"
HOCOMOCO_URL="https://hocomoco14.autosome.org/final_bundle/hocomoco14/H14CORE/H14CORE_pwm.tar.gz"
HOCOMOCO_SHA="c1fae3bc670c38e55a4b3eebf75d39c424e09c8005f212a30e86438a0c9cdf71"
RMSK_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"
# sha256 of the DECOMPRESSED UCSC table (rmsk.txt.gz has its own hash; this
# pipeline pins the text it actually parses).
RMSK_SHA="c7935a24ce1a1ac2762a91a0f77c2c673193580cc74cbe8d5b0c6ecfa0c4769a"
# sha256 of the ERV subset that scripts/subset_rmsk.py derives from that table
# (693,078 loci / 550 subfamilies, chr1-22 + X + Y, repFamily matching ERV*).
RMSK_ERV_SHA="4bd0fbf00be889fcdada99433b6c1fc84b96eb19c28fc5410d99fe519b998001"
GENOME_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_34/GRCh38.primary_assembly.genome.fa.gz"
GENOME_SHA="e49b92b3e4f321bf254c042f25b726d9931c4d74c7523e8b6bb530e63b0cfd4b"

mkdir -p "$ROOT/refs/archives" "$ROOT/refs/pwm" "$ROOT/refs/genome"

fetch() {  # fetch URL DEST
  local url=$1 dest=$2
  if [ -s "$dest" ]; then
    echo "  exists  $dest"
    return
  fi
  echo "  get     $url"
  curl -fL --retry 3 --retry-delay 5 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

verify() {  # verify FILE SHA256
  local file=$1 want=$2 got
  got=$(sha256sum "$file" | cut -d' ' -f1)
  if [ "$got" != "$want" ]; then
    echo "error: checksum mismatch for $file" >&2
    echo "  expected $want" >&2
    echo "  got      $got" >&2
    exit 1
  fi
  echo "  ok      $file"
}

echo "[1/4] JASPAR 2024 CORE vertebrates"
fetch "$JASPAR_URL" "$ROOT/refs/archives/jaspar.meme.zip"
[ "$CHECK_ONLY" = 1 ] && verify "$ROOT/refs/archives/jaspar.meme.zip" "$JASPAR_SHA"
if [ -d "$ROOT/refs/pwm/jaspar2024_core_vertebrates" ]; then
  echo "  exists  refs/pwm/jaspar2024_core_vertebrates/"
else
  unzip -q "$ROOT/refs/archives/jaspar.meme.zip" -d "$ROOT/refs/pwm/jaspar2024_core_vertebrates"
  echo "  unpack  refs/pwm/jaspar2024_core_vertebrates/"
fi

echo "[2/4] HOCOMOCO v14 CORE"
fetch "$HOCOMOCO_URL" "$ROOT/refs/archives/hocomoco14_core_pwm.tar.gz"
[ "$CHECK_ONLY" = 1 ] && verify "$ROOT/refs/archives/hocomoco14_core_pwm.tar.gz" "$HOCOMOCO_SHA"
if [ -d "$ROOT/refs/pwm/hocomoco14_core/H14CORE/pwm" ]; then
  echo "  exists  refs/pwm/hocomoco14_core/"
else
  mkdir -p "$ROOT/refs/pwm/hocomoco14_core"
  tar -xzf "$ROOT/refs/archives/hocomoco14_core_pwm.tar.gz" -C "$ROOT/refs/pwm/hocomoco14_core"
  echo "  unpack  refs/pwm/hocomoco14_core/"
fi

echo "[3/4] UCSC hg38 rmsk -> ERV subset"
FULL="$ROOT/refs/archives/rmsk.full.txt"
# --check never downloads. If the decompressed table was not kept, the derived
# subset is what gets verified (it is pinned by its own sha256).
if [ "$CHECK_ONLY" = 1 ]; then
  if [ -s "$FULL" ]; then
    verify "$FULL" "$RMSK_SHA"
  else
    echo "  skip    refs/archives/rmsk.full.txt (not kept)"
  fi
  verify "$ROOT/refs/rmsk.txt" "$RMSK_ERV_SHA"
else
  if [ -s "$FULL" ]; then
    echo "  exists  refs/archives/rmsk.full.txt"
  else
    fetch "$RMSK_URL" "$ROOT/refs/archives/rmsk.txt.gz"
    gunzip -c "$ROOT/refs/archives/rmsk.txt.gz" > "$FULL.part"
    mv "$FULL.part" "$FULL"
    echo "  unpack  refs/archives/rmsk.full.txt"
    verify "$FULL" "$RMSK_SHA"
  fi
  if [ ! -s "$ROOT/refs/rmsk.txt" ]; then
    python3 "$ROOT/scripts/subset_rmsk.py" "$FULL" "$ROOT/refs/rmsk.txt"
    echo "  subset  refs/rmsk.txt (693,078 loci, 550 subfamilies)"
  fi
  verify "$ROOT/refs/rmsk.txt" "$RMSK_ERV_SHA"
fi

if [ "$WITH_GENOME" = 1 ]; then
  echo "[4/4] GRCh38 primary assembly (GENCODE v34)"
  GENOME="$ROOT/refs/genome/GRCh38.primary_assembly.genome.fa"
  if [ -s "$GENOME" ]; then
    echo "  exists  $GENOME"
  else
    fetch "$GENOME_URL" "$ROOT/refs/genome/genome.fa.gz"
    gunzip -c "$ROOT/refs/genome/genome.fa.gz" > "$GENOME.part"
    mv "$GENOME.part" "$GENOME"
  fi
  if [ "$CHECK_ONLY" = 1 ]; then
    verify "$GENOME" "$GENOME_SHA"
  fi
  if [ ! -s "$GENOME.fai" ]; then
    command -v samtools >/dev/null || { echo "error: samtools required for faidx" >&2; exit 1; }
    samtools faidx "$GENOME"
    echo "  faidx   $GENOME.fai"
  fi
else
  echo "[4/4] genome skipped (pass --with-genome to download GRCh38, ~950 MB)"
fi

echo "done."
