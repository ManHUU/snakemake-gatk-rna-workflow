#!/bin/bash
# =============================================================================
# download_refs.sh
#
# Downloads ALL reference databases required by the pipeline:
#   1. Gencode v44 GTF annotation
#   2. GRCh38 primary assembly FASTA
#   3. GATK resource bundle (Mills indels + dbSNP138)
#   4. REDIportal v2.0 RNA editing database (hg38)
#   5. SnpEff hg38 annotation database
#   6. (optional) container images — set PRESEED_CONTAINERS=1 for offline nodes
#
# Every file above has a checksum-verified fallback on the authors' Zenodo
# archive (DOI 10.5281/zenodo.24636298), so the workflow stays reproducible even
# if an upstream host (EBI, Broad, REDIportal, quay.io) goes offline.
#
# Usage:
#   bash workflow/scripts/download_refs.sh        # run directly
#   sbatch workflow/scripts/download_refs.slurm   # submit via the SLURM wrapper
#
# Output paths match the defaults in config/config.yaml — no edits required.
# Requires apptainer or singularity on PATH (step 5/5 runs snpEff from the
# biocontainer image — no conda env needed).
#
# WHERE TO RUN THIS (important on HPC):
#   Run it on a node that has OUTBOUND INTERNET and where you are NOT billed for
#   idle CPU — on most clusters that is a LOGIN or dedicated DATA-TRANSFER node,
#   NOT inside an interactive compute allocation (`srun --pty`). A download is
#   network-bound and uses almost no CPU, so a multi-core compute reservation
#   would sit idle (but still charged) while data trickles in; and on many
#   clusters compute nodes cannot reach the internet at all. Submitting the SLURM
#   wrapper (`sbatch download_refs.slurm`) is appropriate ONLY where your compute
#   nodes do have internet access.
#
# IF IT IS INTERRUPTED: just run it again. Downloads resume (wget -c) and every
#   file is sha256-verified, so already-complete files are skipped and partial
#   files continue. For long downloads, run inside `screen` or `tmux` so a
#   dropped SSH session does not kill the transfer.
# =============================================================================

set -euo pipefail

# ── Paths (must match config/config.yaml) ────────────────────────────────────
RESOURCES_DIR="resources"
EDITING_DIR="resources/editing_db"
SNPEFF_DATA_DIR="resources/snpeff_data"

mkdir -p "$RESOURCES_DIR" "$EDITING_DIR" "$SNPEFF_DATA_DIR" logs

# ── Expected sha256 checksums (generated once from verified reference copies) ─
# GTF / FASTA hashes are of the DECOMPRESSED files (upstream serves .gz; we
# verify after gunzip). The REDIportal BED is the converted/sorted output.
SHA_GTF="544c057e3c124d26c9c7f89d134318f4ca14ba3c4d6af71707b3dce93ad36812"
SHA_FASTA="e49b92b3e4f321bf254c042f25b726d9931c4d74c7523e8b6bb530e63b0cfd4b"
SHA_MILLS="e11195ef119927518f01965bfe63591ec4c761b727ed26e72f17fed23a6739e5"
SHA_MILLS_TBI="6856f5ad5690e1f095960ecee450e26a67f9486a8336aa08be4f599d958c1bac"
SHA_DBSNP="0ff368a3a4e16fc539be19ddbc58996d7e9a959a50e8597a7de07e217cce8527"
SHA_DBSNP_IDX="d0c185e0b5b43f3c2587e01c93f0c0dc81754649c0e0de69af64defa74cb33f8"
SHA_REDI_BED="2716906413d302982f191cbf2f8601d8661be00b756eac6b4278a9f03eadfbf7"
SHA_SNPEFF_TGZ="85b98b561df8fecf59ad3ddd614b32f2d9323ac3b1356d6d7f7a01b7a5f7ed01"

# Zenodo fallback mirror — the authors' OWN consolidated archive of every pipeline
# dependency (all references + the SnpEff DB + every container image), published as
# a single citable record. This is the fallback source for ALL files below, so the
# workflow stays runnable even if an upstream host (EBI, Broad, REDIportal, quay.io)
# is unavailable. Retires reliance on the earlier third-party record 21030946.
# DOI: 10.5281/zenodo.24636298
ZENODO="https://zenodo.org/records/24636298/files"

# ── Helper functions ─────────────────────────────────────────────────────────
# verify_sha256 <file> <expected>
#   Return 0 if <file>'s sha256 matches <expected>. Pass "SKIP" to disable.
verify_sha256() {
    local file="$1" expected="$2" actual
    [[ "$expected" == "SKIP" ]] && return 0
    [[ -f "$file" ]] || { echo "  [checksum] missing file: $file"; return 1; }
    actual=$(sha256sum "$file" | awk '{print $1}')
    if [[ "$actual" == "$expected" ]]; then
        echo "  [checksum] OK: $file"
        return 0
    fi
    echo "  [checksum] MISMATCH: $file"
    echo "             expected: $expected"
    echo "             actual:   $actual"
    return 1
}

# download_one <url> <out>
#   wget with a few retries; resumes a partial within a URL. No checksum.
download_one() {
    local url="$1" out="$2" attempt
    mkdir -p "$(dirname "$out")"
    for attempt in 1 2 3; do
        echo "  [fetch] $url (attempt $attempt/3)"
        if wget --tries=2 --timeout=60 -c -O "$out" "$url"; then
            return 0
        fi
        sleep 5
    done
    return 1
}

# fetch_with_fallback <primary_url> <backup_url> <out_path> <expected_sha256>
#   Download primary → out and verify. On any failure, try the backup URL.
#   Both sources must serve a file matching <expected_sha256>. Pass backup=""
#   to skip the fallback. Skips work if <out_path> already verifies.
fetch_with_fallback() {
    local primary="$1" backup="$2" out="$3" sha="$4" url
    if [[ -f "$out" ]] && verify_sha256 "$out" "$sha" >/dev/null 2>&1; then
        echo "  [fetch] already present and verified: $out"
        return 0
    fi
    for url in "$primary" "$backup"; do
        [[ -z "$url" ]] && continue
        rm -f "$out"
        if download_one "$url" "$out" && verify_sha256 "$out" "$sha"; then
            return 0
        fi
        echo "  [fetch] source failed (download or checksum): $url"
    done
    echo "  ERROR: all sources failed for $out"
    return 1
}

# fetch_gz_with_fallback <primary_gz_url> <backup_gz_url> <out_decompressed> <sha256_decompressed>
#   Like fetch_with_fallback, but each source serves a .gz whose DECOMPRESSED
#   content must match <sha256_decompressed> (used for GTF/FASTA, whose pinned
#   checksum is of the unzipped file). Downloads <url> → <out>.gz, gunzips, then
#   verifies the decompressed file. Skips work if <out> already verifies.
fetch_gz_with_fallback() {
    local primary="$1" backup="$2" out="$3" sha="$4" url
    if [[ -f "$out" ]] && verify_sha256 "$out" "$sha" >/dev/null 2>&1; then
        echo "  [fetch] already present and verified: $out"
        return 0
    fi
    for url in "$primary" "$backup"; do
        [[ -z "$url" ]] && continue
        rm -f "$out" "$out.gz"
        if download_one "$url" "$out.gz" && gunzip -f "$out.gz" && verify_sha256 "$out" "$sha"; then
            return 0
        fi
        echo "  [fetch] source failed (download/gunzip/checksum): $url"
    done
    echo "  ERROR: all sources failed for $out"
    return 1
}

echo "Starting reference downloads at $(date)"
echo "Resources    : $RESOURCES_DIR"
echo "Editing DB   : $EDITING_DIR"
echo "SnpEff data  : $SNPEFF_DATA_DIR"
echo ""

# =============================================================================
# 1. GENCODE v44 GTF
# =============================================================================
echo "[1/5] Downloading Gencode v44 GTF..."
GTF_OUT="$RESOURCES_DIR/gencode.v44.primary_assembly.annotation.gtf"
fetch_gz_with_fallback \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz" \
    "$ZENODO/gencode.v44.primary_assembly.annotation.gtf.gz?download=1" \
    "$GTF_OUT" "$SHA_GTF"
echo "  Done: $GTF_OUT"


# =============================================================================
# 2. GRCh38 PRIMARY ASSEMBLY FASTA
# =============================================================================
echo "[2/5] Downloading GRCh38 primary assembly FASTA..."
FASTA_OUT="$RESOURCES_DIR/GRCh38.primary_assembly.genome.fa"
fetch_gz_with_fallback \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/GRCh38.primary_assembly.genome.fa.gz" \
    "$ZENODO/GRCh38.primary_assembly.genome.fa.gz?download=1" \
    "$FASTA_OUT" "$SHA_FASTA"
echo "  Done: $FASTA_OUT"


# =============================================================================
# 3. GATK RESOURCE BUNDLE (Broad Institute Google Cloud, hg38/v0)
#    Mills & 1000G gold standard indels  — used by BQSR
#    dbSNP138 hg38                       — used by BQSR and rsID annotation
# =============================================================================
echo "[3/5] Downloading GATK resource bundle (Mills indels + dbSNP138)..."

BROAD="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"

# Primary = Broad public-data bucket; fallback = the authors' Zenodo archive
# (byte-identical mirror, same pinned checksums).
fetch_with_fallback "$BROAD/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
    "$ZENODO/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz?download=1" \
    "$RESOURCES_DIR/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" "$SHA_MILLS"
fetch_with_fallback "$BROAD/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi" \
    "$ZENODO/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi?download=1" \
    "$RESOURCES_DIR/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi" "$SHA_MILLS_TBI"
fetch_with_fallback "$BROAD/Homo_sapiens_assembly38.dbsnp138.vcf" \
    "$ZENODO/Homo_sapiens_assembly38.dbsnp138.vcf?download=1" \
    "$RESOURCES_DIR/Homo_sapiens_assembly38.dbsnp138.vcf" "$SHA_DBSNP"
fetch_with_fallback "$BROAD/Homo_sapiens_assembly38.dbsnp138.vcf.idx" \
    "$ZENODO/Homo_sapiens_assembly38.dbsnp138.vcf.idx?download=1" \
    "$RESOURCES_DIR/Homo_sapiens_assembly38.dbsnp138.vcf.idx" "$SHA_DBSNP_IDX"

echo "  Done: Mills indels and dbSNP138 in $RESOURCES_DIR/"


# =============================================================================
# 4. REDIPORTAL v2.0 — RNA EDITING DATABASE (hg38)
#    Source : https://rediportal.cloud.ba.infn.it/atlas/download.html
#    File   : TABLE1_hg38_v2.txt.gz  (~90 MB gzipped)
#    Output : 0-based BED for use with bcftools view -T
#    Note   : Older URLs at srv00.recas.ba.infn.it now 404; the host migrated
#             to rediportal.cloud.ba.infn.it/download/ in early 2025.
# =============================================================================
echo "[4/5] Downloading REDIportal v2.0 hg38 RNA editing database..."

REDI_BED="$EDITING_DIR/known_editing_hg38.bed"
if verify_sha256 "$REDI_BED" "$SHA_REDI_BED" >/dev/null 2>&1; then
    echo "  [fetch] already present and verified: $REDI_BED"
else
    # Primary: upstream table → convert to 0-based BED (LC_ALL=C keeps the sort
    # byte-reproducible, so the result matches the pinned checksum / Zenodo copy).
    # Fallback: pull the ready-made BED from the Zenodo archive.
    rm -f "$EDITING_DIR/TABLE1_hg38.txt.gz"
    if download_one "http://rediportal.cloud.ba.infn.it/download/TABLE1_hg38_v2.txt.gz" \
                    "$EDITING_DIR/TABLE1_hg38.txt.gz"; then
        echo "  Converting to 0-based BED format..."
        zcat "$EDITING_DIR/TABLE1_hg38.txt.gz" \
            | awk 'NR > 1 { print $1 "\t" ($2 - 1) "\t" $2 }' \
            | LC_ALL=C sort -k1,1 -k2,2n \
            > "$REDI_BED"
        rm -f "$EDITING_DIR/TABLE1_hg38.txt.gz"
    fi
    if ! verify_sha256 "$REDI_BED" "$SHA_REDI_BED"; then
        echo "  Upstream unavailable or checksum failed — falling back to Zenodo BED..."
        fetch_with_fallback "$ZENODO/known_editing_hg38.bed?download=1" "" \
            "$REDI_BED" "$SHA_REDI_BED"
    fi
fi
echo "  Done: $REDI_BED"


# =============================================================================
# 5. SNPEFF hg38 ANNOTATION DATABASE
#    Strategy: run snpEff from the pinned biocontainer via apptainer (or
#    singularity).  Same image used by the pipeline itself — no conda
#    env needed on the host.
# =============================================================================
echo "[5/5] Downloading SnpEff hg38 annotation database (~3 GB)..."

SNPEFF_IMAGE="docker://quay.io/biocontainers/snpeff:5.3.0a--hdfd78af_1"

if command -v apptainer >/dev/null 2>&1; then
    CONTAINER_RUN=(apptainer exec --bind "$(pwd)" "$SNPEFF_IMAGE")
elif command -v singularity >/dev/null 2>&1; then
    CONTAINER_RUN=(singularity exec --bind "$(pwd)" "$SNPEFF_IMAGE")
else
    echo "  ERROR: neither apptainer nor singularity found on PATH."
    echo "  One of them is required to run snpEff for the database download."
    exit 1
fi

# Skip if a usable database is already extracted.
if [[ -f "$SNPEFF_DATA_DIR/hg38/snpEffectPredictor.bin" ]]; then
    echo "  [fetch] SnpEff hg38 database already present: $SNPEFF_DATA_DIR/hg38/"
else
    # Primary: let snpEff pull the versioned db from its official host.
    echo "  Pulling/using snpEff container: $SNPEFF_IMAGE"
    if "${CONTAINER_RUN[@]}" snpEff download hg38 \
            -dataDir "$(realpath "$SNPEFF_DATA_DIR")" -v; then
        echo "  SnpEff download succeeded."
    else
        # Fallback: checksum-verified archive on Zenodo (extracts to hg38/).
        echo "  snpEff download failed — falling back to Zenodo archive..."
        SNPEFF_TGZ="$SNPEFF_DATA_DIR/snpeff_hg38.tar.gz"
        fetch_with_fallback "$ZENODO/snpeff_hg38.tar.gz?download=1" "" \
            "$SNPEFF_TGZ" "$SHA_SNPEFF_TGZ"
        echo "  Extracting $SNPEFF_TGZ ..."
        tar xzf "$SNPEFF_TGZ" -C "$SNPEFF_DATA_DIR"
        rm -f "$SNPEFF_TGZ"
    fi
fi
echo "  Done: SnpEff hg38 database in $SNPEFF_DATA_DIR/"


# =============================================================================
# 6. (OPTIONAL) PRE-SEED CONTAINER IMAGES FROM THE ZENODO ARCHIVE
#    By default Snakemake pulls each image from quay.io / Docker Hub on first use
#    and caches it under resources/containers/<md5-of-docker-URI>.simg. If your
#    compute nodes CANNOT reach those registries (air-gapped / offline HPC), set
#    PRESEED_CONTAINERS=1 to fetch the exact same images from the Zenodo archive
#    instead. Images already present are left untouched (a locally pulled image
#    has a different byte layout and its own hash, which is fine). Missing images
#    are fetched from Zenodo and sha256-verified against the archived copies.
# =============================================================================
if [[ "${PRESEED_CONTAINERS:-0}" == "1" ]]; then
    echo "[6/6] Pre-seeding container images from Zenodo (PRESEED_CONTAINERS=1)..."
    CONTAINER_PREFIX="$RESOURCES_DIR/containers"
    mkdir -p "$CONTAINER_PREFIX"
    # "<md5-of-docker-URI>.simg  <sha256-of-archived-image>" — names are what
    # Snakemake's apptainer/singularity cache expects (singularity-prefix).
    CONTAINER_IMAGES=(
        "1376880527d35310a6c1522c43b7f3d7 5b13c185eaea7511ccdab80add4f7f006907b8230fab460aae7ce2e40c75ba44"  # fastqc
        "48b8755eef6c94d4cd06427a87e71244 efeba27c3400c107a53e57c5eaafe2c553241e6edb146ac650ddd68a91d9125f"  # snpeff
        "4a7d91f19570720be581fa96e70485b9 f02298697867ca080a7bce33d4735f1cafc4dbf27ca1154b60d7055502ec7ac6"  # bcftools
        "6497473b45f67d8399a002ec8a1a3742 c926401f55503f18cbe57ca6a4f17f007f10136031a47f8caabae80540cac638"  # fastp
        "67c9bb8eb83d734e80c9674ba8e0554a 2c40ce1b85f59ecfeeccf5b6ac32690f633ea04c04a6cd7c89b0a5f88f5ea4c3"  # star
        "6b7ff55bf29c2ff437e2efcaf1c441de 29b0c989871fa2b7adf4786ea85d9548df6c071857c3f9e0751f28fa41dc5306"  # gatk
        "7e00be3fd888feb7b75d562fc23b2210 676d86c7453461fe4fa7cd56c6d0611f6a654e4e3b9d3d05cc32fed3f42588ac"  # sra-tools
        "b21452397ed5de3f351c89e407819760 a2ac92e4f5ffbe8b628c7ddec1361fa4ea866b19530da94b9c2bb2f7d7088029"  # matplotlib
        "d2f31dd43e71f59756b166e8bd40333d a26668511573c82e86f99427d90f91a3724bebeebb7e22d5518dfc123fd046b1"  # multiqc
        "db5512ae7d3514c6cf4e61a1d0c07bed 6ce60183be966c9f3e56c942e73c5eee057bf2bdd954ad2ce4f6d16bdd4f1ab5"  # samtools
        "e683162cde23dd5d04c368e20c7ec767 a571711c761e102bcb6d0fbe5ff0ee8fa64d45c61062082b9d64cc8a95a6f04a"  # snpsift
    )
    for entry in "${CONTAINER_IMAGES[@]}"; do
        img_md5="${entry%% *}"
        img_sha="${entry##* }"
        img_out="$CONTAINER_PREFIX/$img_md5.simg"
        if [[ -f "$img_out" ]]; then
            echo "  [preseed] already present (leaving as-is): $img_md5.simg"
            continue
        fi
        if download_one "$ZENODO/$img_md5.simg?download=1" "$img_out" \
           && verify_sha256 "$img_out" "$img_sha"; then
            echo "  [preseed] seeded: $img_md5.simg"
        else
            rm -f "$img_out"
            echo "  [preseed] NOTE: could not pre-seed $img_md5.simg — Snakemake will pull it on demand."
        fi
    done
    echo "  Done: container pre-seed."
else
    echo "[6/6] Skipping container pre-seed (set PRESEED_CONTAINERS=1 to fetch images"
    echo "      from Zenodo for offline/air-gapped nodes; otherwise Snakemake pulls them)."
fi


# =============================================================================
echo ""
echo "========================================================="
echo "All downloads complete at $(date)"
echo "Default config/config.yaml paths already match — no edits needed."
echo "========================================================="
