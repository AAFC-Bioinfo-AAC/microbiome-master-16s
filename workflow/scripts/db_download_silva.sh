#echo " "                                                               
#echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
#echo ">>>>>>                                                                                   >>>>>>" 
#echo ">>>>>>                          This is Microbiome Master v.0.2                           >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>"                               
#echo ">>>>>>             Developed by the Microbial Ecology Group (AAFC-Harrow)                >>>>>>"  
#echo ">>>>>>            https://bitbucket.org/product NEED TO UPDATE THIS LINK                 >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>"           
#echo ">>>>>> Suggestions or issues should be sent to Brent Seuradge <brent.seuradge@agr.gc.ca> >>>>>>"
#echo ">>>>>>                                                                                   >>>>>>" 
#echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
#echo " " 

#!/usr/bin/env bash
# Safety Setting
set -euo pipefail

# db_download_silva.sh
# - Version selection: "latest" (auto) or a specific SILVA release >= 128
# - Dataset: SSURef | LSURef
# - Clustering (version-aware):
#     * For modern releases (>=138): allowed -> none, NR99
#     * For legacy QIIME bundles (132 or 128): allowed -> 90, 94, 97, 99 (NRxx accepted)
# --------------------------------------------------------------------------

CONFIG="${CONFIG:-config.yaml}"

# Defaults (env > config > defaults)
SILVA_VERSION_DEFAULT="latest"   # latest | 138.2 | 138.1 | 138 | 132 | 128 | ...
SILVA_DATASET_DEFAULT="SSURef"   # SSURef | LSURef
SILVA_CLUSTERING_DEFAULT="NR99"  # For >=138: none|NR99; for 132/128: 90|94|97|99 (NRxx accepted)

say() { printf "[silva] %s\n" "$*" >&2; }

# Minimal YAML getter for flat keys like databases.silva.version
yaml_get() {
  local file="$1" key="$2" default="${3:-}"
  if [[ -s "$file" ]]; then
    local val
    val="$(awk -F': *' -v k="$key" '
      { gsub(/\r$/, "", $0);
        if ($1 ~ "^[[:space:]]*" k "[[:space:]]*$") {
          sub(/^[[:space:]]*[^:]+:[[:space:]]*/, "", $0);
          gsub(/^["'\''"]|["'\''"]$/, "", $0);
          print $0; exit
        }
      }' "$file" | sed 's/[[:space:]]*$//')"
    [[ -n "$val" ]] && { echo "$val"; return; }
  fi
  echo "$default"
}

# Read settings
SILVA_VERSION="${SILVA_VERSION:-$(yaml_get "$CONFIG" "databases.silva.version" "$SILVA_VERSION_DEFAULT")}"
SILVA_DATASET="${SILVA_DATASET:-$(yaml_get "$CONFIG" "databases.silva.dataset" "$SILVA_DATASET_DEFAULT")}"
SILVA_CLUSTERING_RAW="${SILVA_CLUSTERING:-$(yaml_get "$CONFIG" "databases.silva.clustering" "$SILVA_CLUSTERING_DEFAULT")}"

# Utility: get major number
vernum_major() { echo "$1" | awk -F. '{print $1}'; }

# Normalize clustering tokens:
# - accept: none | NR99 | NR97 | NR94 | NR90 | 99 | 97 | 94 | 90
normalize_clustering() {
  local c="$1"
  case "$c" in
    none) echo "none" ;;
    NR99|99) echo "NR99" ;;
    NR97|97) echo "NR97" ;;
    NR94|94) echo "NR94" ;;
    NR90|90) echo "NR90" ;;
    *) echo "$c" ;;
  esac
}

SILVA_CLUSTERING="$(normalize_clustering "$SILVA_CLUSTERING_RAW")"

get_latest_silva_version() {
  local base="https://ftp.arb-silva.de/"
  curl -fsSL "$base" \
    | sed -n 's/.*href="release_\([0-9][0-9]*\(_[0-9]\+\)\?\)\/".*/\1/p' \
    | tr "_" "." \
    | sort -V | tail -n1
}

# Preliminary validation for dataset and version format (before we know 'latest')
pre_validate_inputs() {
  # Version format
  if [[ "$SILVA_VERSION" != "latest" ]]; then
    if ! [[ "$SILVA_VERSION" =~ ^[0-9]+(\.[0-9]+)?$ ]]; then
      say "ERROR: version must be 'latest' or a number like 138.2, 138.1, 138, 132, 128"; exit 2
    fi
    local major; major="$(vernum_major "$SILVA_VERSION")"
    if (( major < 128 )); then
      say "ERROR: minimum supported SILVA release is 128"; exit 2
    fi
  fi
  # Dataset
  case "$SILVA_DATASET" in
    SSURef|LSURef) ;;
    *) say "ERROR: dataset must be SSURef or LSURef"; exit 2 ;;
  esac
}

resolve_version() {
  if [[ "$SILVA_VERSION" == "latest" ]]; then
    say "Discovering latest SILVA release…"
    SILVA_VERSION="$(get_latest_silva_version)"
    [[ -n "$SILVA_VERSION" ]] || { say "ERROR: could not determine latest"; exit 1; }
  fi
  say "Using SILVA version: $SILVA_VERSION"
  SILVA_RELEASE_DIR="release_${SILVA_VERSION//./_}"
}

# Validate clustering AFTER version is known (version-aware constraints)
validate_clustering_for_version() {
  local major; major="$(vernum_major "$SILVA_VERSION")"
  if (( major >= 138 )); then
    case "$SILVA_CLUSTERING" in
      none|NR99) ;;
      NR97|NR94|NR90)
        say "ERROR: clustering ${SILVA_CLUSTERING} is not available for modern releases (>=138). Use 'none' or 'NR99'."; exit 2 ;;
      *) say "ERROR: clustering must be 'none' or 'NR99' for modern releases (>=138)."; exit 2 ;;
    esac
  elif (( major == 132 )) || (( major == 128 )); then
    case "$SILVA_CLUSTERING" in
      NR99|NR97|NR94|NR90) ;;
      none)
        say "WARNING: 'none' not available in legacy bundles (132/128). Using NR99."; SILVA_CLUSTERING="NR99" ;;
      *) say "ERROR: clustering must be one of 90/94/97/99 (or NR90/NR94/NR97/NR99) for legacy 132/128."; exit 2 ;;
    esac
  else
    # For 129–137 we attempt modern Exports; enforce modern rules to avoid error
    case "$SILVA_CLUSTERING" in
      none|NR99) ;;
      *) say "ERROR: for ${SILVA_VERSION}, only 'none' or 'NR99' are attempted. Use 132/128 for 90/94/97."; exit 2 ;;
    esac
  fi
}

# Build dataset token for modern exports (>=138 and 129–137 attempted)
build_dataset_token() {
  local ds="$SILVA_DATASET" cl="$SILVA_CLUSTERING"
  if [[ "$cl" == "none" ]]; then
    echo "$ds"
  else
    echo "${ds}_${cl}"
  fi
}

download() {
  local url="$1" out="$2"
  if [[ ! -s "$out" ]]; then
    say "Downloading $(basename "$out")"
    curl -fL --retry 3 --retry-delay 2 "$url" -o "$out"
  else
    say "Reusing $(basename "$out")"
  fi
}

md5_check() {
  local file="$1" md5file="$2"
  [[ -s "$md5file" ]] || { say "No md5 published; skipping checksum."; return 0; }
  if grep -qE '^[0-9a-fA-F]{32}' "$md5file"; then
    if grep -q "$(basename "$file")" "$md5file"; then
      (cd "$(dirname "$file")" && md5sum -c "$(basename "$md5file")")
    else
      local local_sum file_sum
      local_sum="$(md5sum "$file" | awk '{print $1}')"
      file_sum="$(head -n1 "$md5file" | awk '{print $1}')"
      [[ "$local_sum" == "$file_sum" ]] || { say "ERROR: md5 mismatch for $(basename "$file")"; exit 3; }
      say "md5 OK for $(basename "$file")"
    fi
  fi
}

# Try ftp first; fall back to archive mirror if the file isn’t accessible (e.g., 403 on 138)
fetch_with_fallback() {
  local rel_dir="$1"   # e.g., "release_138/Exports"
  local file="$2"      # e.g., "SILVA_138_SSURef_tax_silva.fasta.gz"
  local out="$3"

  local ftp_base="https://ftp.arb-silva.de/${rel_dir}"
  local arc_base="https://www.arb-silva.de/archive/${rel_dir}"

  # HEAD on ftp
  if curl -fsI "${ftp_base}/${file}" >/dev/null; then
    download "${ftp_base}/${file}" "$out"
    return 0
  fi

  # Fallback to archive
  if curl -fsI "${arc_base}/${file}" >/dev/null; then
    download "${arc_base}/${file}" "$out"
    return 0
  fi

  say "ERROR: Could not access ${file} at either ${ftp_base} or ${arc_base}"
  return 1
}

# ----------------------
# Main
# ----------------------
pre_validate_inputs
resolve_version
validate_clustering_for_version

# Expose the resolved version for downstream tools (e.g., Snakemake):
mkdir -p ref/qiime2/latest
echo "$SILVA_VERSION" > ref/qiime2/.silva_version
ln -sfn "$SILVA_VERSION" ref/qiime2/latest/

REF_BASE="ref/qiime2/${SILVA_VERSION}"
mkdir -p "$REF_BASE"

major="$(vernum_major "$SILVA_VERSION")"

if (( major >= 138 )); then
  # Modern exports
  token="$(build_dataset_token)"
  REL_DIR="${SILVA_RELEASE_DIR}/Exports"
  SEQ_FILE="SILVA_${SILVA_VERSION}_${token}_tax_silva.fasta.gz"
  SEQ_OUT="${REF_BASE}/${SEQ_FILE}"

  fetch_with_fallback "$REL_DIR" "$SEQ_FILE" "$SEQ_OUT"

  # Try md5 from whichever host works
  curl -fsSL "https://ftp.arb-silva.de/${REL_DIR}/${SEQ_FILE}.md5" -o "${SEQ_OUT}.md5" \
    || curl -fsSL "https://www.arb-silva.de/archive/${REL_DIR}/${SEQ_FILE}.md5" -o "${SEQ_OUT}.md5" \
    || true
  md5_check "$SEQ_OUT" "${SEQ_OUT}.md5" || true

  say "Done. File at: $SEQ_OUT"
  exit 0

elif (( major == 132 )) || (( major == 128 )); then
  # Legacy QIIME bundles — try to support both SSU (16S) and LSU (28S) if present.
  case "$SILVA_CLUSTERING" in
    NR99) rep="99" ;;
    NR97) rep="97" ;;
    NR94) rep="94" ;;
    NR90) rep="90" ;;
  esac

  #CURRENT_LINK="https://www.arb-silva.de/fileadmin/silva_databases/qiime"
  CURRENT_LINK="https://ftp.arb-silva.de/qiime/"

  if (( major == 128 )); then
    BUNDLE_NAME="Silva_${major}_release.tgz"
    BUNDLE_EXT="tgz"
  else  # 132
    BUNDLE_NAME="Silva_${major}_release.zip"
    BUNDLE_EXT="zip"
  fi

  TARGET_DIR="${REF_BASE}/SILVA_${major}_QIIME_release"
  TARGET_ARCHIVE="${REF_BASE}/${BUNDLE_NAME}"

  mkdir -p "$TARGET_DIR"

  # Download/extract bundle if not already present
  if [[ ! -d "$TARGET_DIR/rep_set" ]]; then
    say "Downloading/extracting SILVA ${major} QIIME bundle…"

    curl -fL --retry 3 --retry-delay 2 \
      "${CURRENT_LINK}/${BUNDLE_NAME}" -o "$TARGET_ARCHIVE"

    # Extract according to extension
    if [[ "$BUNDLE_EXT" == "zip" ]]; then
      unzip -q "$TARGET_ARCHIVE" -d "$REF_BASE/"
    else
      tar -xzf "$TARGET_ARCHIVE" -C "$REF_BASE/"
    fi

    rm -f "$TARGET_ARCHIVE"
    rm -rf "$REF_BASE/__MACOSX" \
           "$TARGET_DIR/core_alignment" \
           "$TARGET_DIR/raw_data" \
           "$TARGET_DIR/rep_set_aligned"
  else
    say "Existing QIIME bundle found."
  fi

  # Paths to check
  SSU_DIR="$TARGET_DIR/rep_set/rep_set_16S_only/${rep}"
  LSU_DIR="$TARGET_DIR/rep_set/rep_set_28S_only/${rep}"

  # SSU filenames (canonical)
  if (( major == 128 )); then
    # SILVA 128 uses <rep>_otus_16S.fasta, e.g. 99_otus_16S.fasta
    SSU_FASTA="$SSU_DIR/${rep}_otus_16S.fasta"
  else
    SSU_FASTA="$SSU_DIR/silva_${major}_${rep}_16S.fna"
  fi
  SSU_TAX="$TARGET_DIR/taxonomy/16S_only/${rep}/consensus_taxonomy_7_levels.txt"

  # LSU filenames (canonical, with alt observed occasionally)
  LSU_FASTA1="$LSU_DIR/silva_${major}_${rep}_LSU.fna"
  LSU_FASTA2="$LSU_DIR/silva_${major}_${rep}_16S.fna"
  LSU_TAX="$TARGET_DIR/taxonomy/28S_only/${rep}/consensus_taxonomy_7_levels.txt"

  if [[ "$SILVA_DATASET" == "SSURef" ]]; then
    [[ -s "$SSU_FASTA" ]] || { say "ERROR: SSU FASTA not found at $SSU_FASTA"; exit 4; }
    [[ -s "$SSU_TAX"   ]] || { say "WARNING: SSU taxonomy TSV not found at $SSU_TAX (pipeline can derive taxonomy from headers if needed)"; }
    say "Done. File at: $SSU_FASTA"
    exit 0
  elif [[ "$SILVA_DATASET" == "LSURef" ]]; then
    if   [[ -s "$LSU_FASTA1" ]]; then use_fa="$LSU_FASTA1"
    elif [[ -s "$LSU_FASTA2" ]]; then use_fa="$LSU_FASTA2"
    else
      say "ERROR: LSU FASTA not found. Checked:"
      say "       $LSU_FASTA1"
      say "       $LSU_FASTA2"
      say "       Ensure your QIIME zip includes 28S_only content."; exit 4
    fi
    [[ -s "$LSU_TAX" ]] || { say "WARNING: LSU taxonomy TSV not found at $LSU_TAX (pipeline can derive taxonomy from headers if needed)"; }
    say "Done. File at: $use_fa"
    exit 0
  else
    say "ERROR: dataset must be SSURef or LSURef"; exit 2
  fi

else
  # 129–137: attempt modern-style Exports (enforce none|NR99 above)
  token="$(build_dataset_token)"
  REL_DIR="${SILVA_RELEASE_DIR}/Exports"
  SEQ_FILE="SILVA_${SILVA_VERSION}_${token}_tax_silva.fasta.gz"
  SEQ_OUT="${REF_BASE}/${SEQ_FILE}"

  say "Attempting Exports path for ${SILVA_VERSION}…"
  if fetch_with_fallback "$REL_DIR" "$SEQ_FILE" "$SEQ_OUT"; then
    curl -fsSL "https://ftp.arb-silva.de/${REL_DIR}/${SEQ_FILE}.md5" -o "${SEQ_OUT}.md5" \
      || curl -fsSL "https://www.arb-silva.de/archive/${REL_DIR}/${SEQ_FILE}.md5" -o "${SEQ_OUT}.md5" \
      || true
    md5_check "$SEQ_OUT" "${SEQ_OUT}.md5" || true
    say "Done. File at: $SEQ_OUT"
    exit 0
  else
    say "ERROR: No known download strategy for version ${SILVA_VERSION}. Use 128, 132, or >=138 (or 'latest')."
    exit 4
  fi
fi
