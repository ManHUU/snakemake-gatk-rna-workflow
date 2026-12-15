#!/bin/bash
# =============================================================================
# make_resource_manifest.sh  (reviewer comment G-04)
#
# Records the exact reference resources used by the workflow into a versioned
# manifest: role, assembly/release identifier, source URL, chromosome naming
# convention, and a sha256 checksum of the file actually present. The manuscript
# resource-compatibility table links to this manifest so the example run is
# reproducible and users can tell when a swapped resource is incompatible.
#
# Each row also reports the sha256 PINNED in download_refs.sh (identical to the
# copy archived on Zenodo, DOI 10.5281/zenodo.24636298) and whether the file in
# use matches it, so a run can be shown to have used the archived resources.
#
# Usage:
#   bash workflow/scripts/make_resource_manifest.sh [COPY_TO]
# Output:
#   resources/resource_manifest.tsv            (always; resources/ is gitignored)
#   COPY_TO                                    (optional tracked copy, e.g.
#                                               docs/provenance/resource_manifest_tested_run.tsv)
# =============================================================================

set -uo pipefail
cd "$(cd "$(dirname "$0")/../.." && pwd)"

CFG="config/config.yaml"
OUT="resources/resource_manifest.tsv"
COPY_TO="${1:-}"
PINS="workflow/scripts/download_refs.sh"
mkdir -p resources

pin() {  # pinned sha256 for variable $1 in download_refs.sh
    sed -n "s/^${1}=\"\([0-9a-f]\{64\}\)\"$/\1/p" "$PINS" | head -1
}

sum() {  # sha256 of a file if present, else "absent"
    [ -e "$1" ] && sha256sum "$1" 2>/dev/null | awk '{print $1}' || echo "absent"
}
naming() {  # report chromosome naming of the first record of a FASTA/GTF/BED/VCF
    local f="$1"
    [ -e "$f" ] || { echo "n/a"; return; }
    case "$f" in
        *.fa|*.fasta) awk '/^>/{print ($0 ~ /^>chr/)?"chr-prefixed":"no-chr-prefix"; exit}' "$f" ;;
        *.gtf)        awk '!/^#/{print ($1 ~ /^chr/)?"chr-prefixed":"no-chr-prefix"; exit}' "$f" ;;
        *.bed)        awk '{print ($1 ~ /^chr/)?"chr-prefixed":"no-chr-prefix"; exit}' "$f" ;;
        *.vcf.gz)     { zcat "$f" 2>/dev/null || true; } | awk '!/^#/{print ($1 ~ /^chr/)?"chr-prefixed":"no-chr-prefix"; exit}' ;;
        *.vcf)        awk '!/^#/{print ($1 ~ /^chr/)?"chr-prefixed":"no-chr-prefix"; exit}' "$f" ;;
        *)            echo "unknown" ;;
    esac
}

{
    printf '# resource manifest generated %s on %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$(hostname)"
    printf '# workflow version: %s\n' "$(git describe --tags --always --dirty 2>/dev/null || echo unknown)"
    printf '# zenodo archive: https://doi.org/10.5281/zenodo.24636298\n'
    printf 'resource\trole\tassembly_or_release\tsource_url\tchrom_naming\tfile\tsha256\tpinned_sha256\tmatches_pin\n'
} > "$OUT"

row() {  # row <resource> <role> <assembly/release> <url> <file> <PIN_VAR>
    local actual pinned match
    actual="$(sum "$5")"; pinned="$(pin "$6")"
    if [[ "$actual" == "absent" ]]; then match="absent"
    elif [[ -z "$pinned" ]]; then match="n/a"
    elif [[ "$actual" == "$pinned" ]]; then match="yes"
    else match="NO"; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$1" "$2" "$3" "$4" "$(naming "$5")" "$5" "$actual" "${pinned:-none}" "$match" >> "$OUT"
}

row "Reference FASTA" "STAR index, GATK reference" "GRCh38 primary assembly, GENCODE release 44" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz" \
    "resources/GRCh38.primary_assembly.genome.fa" SHA_FASTA
row "Gene annotation GTF" "STAR splice junctions" "GENCODE release 44 (GRCh38)" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz" \
    "resources/gencode.v44.primary_assembly.annotation.gtf" SHA_GTF
row "dbSNP138" "BQSR known-sites, rsID annotation" "Homo_sapiens_assembly38 (hg38, Broad bundle v0)" \
    "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf" \
    "resources/Homo_sapiens_assembly38.dbsnp138.vcf" SHA_DBSNP
row "Mills & 1000G indels" "BQSR known-sites" "hg38 (Broad bundle v0)" \
    "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
    "resources/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" SHA_MILLS
row "REDIportal editing BED" "RNA-editing exclusion" "REDIportal v2.0 (hg38), TABLE1_hg38_v2" \
    "http://rediportal.cloud.ba.infn.it/download/TABLE1_hg38_v2.txt.gz" \
    "resources/editing_db/known_editing_hg38.bed" SHA_REDI_BED

# SnpEff database: a directory, so record the checksum of its predictor file
# (the archived snpeff_hg38.tar.gz is pinned separately; not comparable here).
SNPEFF_DIR="$(awk '/data_dir:/{gsub(/"/,"",$2); print $2; exit}' "$CFG" 2>/dev/null || echo resources/snpeff_data)"
snpeff_bin="${SNPEFF_DIR}/hg38/snpEffectPredictor.bin"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "SnpEff database" "Functional annotation" "hg38 (SnpEff 5.3.0a database)" \
    "downloaded by snpEff (snpeff.blob.core.windows.net); archive snpeff_hg38.tar.gz on Zenodo" "chr-prefixed" \
    "$snpeff_bin" "$(sum "$snpeff_bin")" "n/a (archive tarball pinned in download_refs.sh)" "n/a" >> "$OUT"

if [[ -n "$COPY_TO" ]]; then
    mkdir -p "$(dirname "$COPY_TO")"
    cp "$OUT" "$COPY_TO"
    echo "Copied manifest to $COPY_TO (commit this file to record the tested run)."
fi

echo "Wrote $OUT:"
column -t -s$'\t' "$OUT" 2>/dev/null || cat "$OUT"
echo
echo "NOTE: run this after download_refs.sh so checksums reflect the files in use."
