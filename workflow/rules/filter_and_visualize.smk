# ==============================================================================
# SECTION 2 – TYPE-SPECIFIC FILTERING, CLEAN VCF, STATISTICS & VISUALIZATION
#
# Rules 14a, 14b, 15, 16, 17
# All rules consume Joint_all.vcf.gz produced by merge_joint_vcfs (Rule 12b).
#
# Workflow:
#   Joint_all.vcf.gz ──┬── [14a] filter_snps   ──┐
#                      └── [14b] filter_indels  ──┴── [15] select_pass_variants
#                                                           │
#                                                   Final_PASS.vcf.gz
#                                                           │
#                                               ┌──────────┴──────────┐
#                                         [16] variant_statistics   (same input)
#                                               │
#                                         stats/*.tsv
#                                               │
#                                         [17] visualize_variants
#                                               │
#                                          plots/*.png
# ==============================================================================

BCFTOOLS_CONTAINER   = "docker://quay.io/biocontainers/bcftools:1.21--h3a4d415_1"
PYTHON_VIZ_CONTAINER = "docker://quay.io/biocontainers/matplotlib:3.5.1"
SNPEFF_CONTAINER     = "docker://quay.io/biocontainers/snpeff:5.3.0a--hdfd78af_1"
SNPSIFT_CONTAINER    = "docker://quay.io/biocontainers/snpsift:5.3.0a--hdfd78af_0"

# dbSNP paths – plain VCF from config; bgzipped + tabix version built by prepare_dbsnp_gz
DBSNP_VCF = config["reference"]["dbsnp"]
DBSNP_GZ  = DBSNP_VCF + ".gz"


# ── Rule 14pre: bgzip + tabix the dbSNP VCF (one-time, reused by annotate_rsid) ─
rule prepare_dbsnp_gz:
    """
    Compresses the plain dbSNP VCF with bgzip and creates a tabix index.
    Required once so that bcftools annotate can use it for rsID lookup.
    Output lives alongside the source VCF in resources/.
    """
    input:  DBSNP_VCF
    output:
        gz  = DBSNP_GZ,
        tbi = DBSNP_GZ + ".tbi"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/prepare_dbsnp_gz.log"
    resources:
        mem_mb  = 4096,
        runtime = 120
    shell:
        """
        exec &> {log}
        bgzip -c {input} > {output.gz}
        tabix -p vcf {output.gz}
        """


# ── Rule 14a: Select SNPs and apply RNA-seq SNP hard filters ──────────────────
rule filter_snps:
    """
    Extracts SNPs from the joint-called VCF and applies GATK best-practice
    hard filters tuned for RNA-seq data.
    Thresholds are configured in config: variant_filters.snp.*
    Output is temporary; it is consumed by select_pass_variants (Rule 15).
    """
    input:
        vcf = f"{OUTPUT_DIR}/Joint_all.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Joint_all.vcf.gz.tbi"
    output:
        vcf = temp(f"{OUTPUT_DIR}/SNPs_hardfilt.vcf.gz"),
        tbi = temp(f"{OUTPUT_DIR}/SNPs_hardfilt.vcf.gz.tbi")
    singularity: GATK_CONTAINER
    log: f"{LOG_DIR}/filter_snps.log"
    params:
        reference = config["reference"]["fasta"],
        qd        = config["variant_filters"]["snp"]["QD"],
        fs        = config["variant_filters"]["snp"]["FS"],
        mq        = config["variant_filters"]["snp"]["MQ"],
        mqrs      = config["variant_filters"]["snp"]["MQRankSum"],
        rprs      = config["variant_filters"]["snp"]["ReadPosRankSum"],
        dp        = config["variant_filters"]["snp"]["DP"],
        raw       = f"{OUTPUT_DIR}/SNPs_raw.vcf.gz"
    resources:
        mem_mb  = 16384,
        runtime = 180
    shell:
        """
        exec &> {log}

        # Step 1: Extract SNPs only
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" SelectVariants \
            -R {params.reference} \
            -V {input.vcf} \
            --select-type-to-include SNP \
            -O {params.raw}

        # Step 2: Apply SNP-specific hard filters (GATK best practices for RNA-seq)
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" VariantFiltration \
            -R {params.reference} \
            -V {params.raw} \
            --filter-name "SNP_LowQD"        --filter-expression "QD < {params.qd}" \
            --filter-name "SNP_HighFS"        --filter-expression "FS > {params.fs}" \
            --filter-name "SNP_LowMQ"         --filter-expression "MQ < {params.mq}" \
            --filter-name "SNP_LowMQRankSum"  --filter-expression "MQRankSum < {params.mqrs}" \
            --filter-name "SNP_LowReadPos"    --filter-expression "ReadPosRankSum < {params.rprs}" \
            --filter-name "SNP_LowDP"         --filter-expression "DP < {params.dp}" \
            -O {output.vcf}

        rm -f {params.raw} {params.raw}.tbi
        """


# ── Rule 14b: Select INDELs and apply RNA-seq INDEL hard filters ──────────────
rule filter_indels:
    """
    Extracts INDELs from the joint-called VCF and applies GATK best-practice
    hard filters tuned for RNA-seq data.
    Thresholds are configured in config: variant_filters.indel.*
    Output is temporary; it is consumed by select_pass_variants (Rule 15).
    """
    input:
        vcf = f"{OUTPUT_DIR}/Joint_all.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Joint_all.vcf.gz.tbi"
    output:
        vcf = temp(f"{OUTPUT_DIR}/INDELs_hardfilt.vcf.gz"),
        tbi = temp(f"{OUTPUT_DIR}/INDELs_hardfilt.vcf.gz.tbi")
    singularity: GATK_CONTAINER
    log: f"{LOG_DIR}/filter_indels.log"
    params:
        reference = config["reference"]["fasta"],
        qd        = config["variant_filters"]["indel"]["QD"],
        fs        = config["variant_filters"]["indel"]["FS"],
        rprs      = config["variant_filters"]["indel"]["ReadPosRankSum"],
        dp        = config["variant_filters"]["indel"]["DP"],
        raw       = f"{OUTPUT_DIR}/INDELs_raw.vcf.gz"
    resources:
        mem_mb  = 16384,
        runtime = 180
    shell:
        """
        exec &> {log}

        # Step 1: Extract INDELs only
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" SelectVariants \
            -R {params.reference} \
            -V {input.vcf} \
            --select-type-to-include INDEL \
            -O {params.raw}

        # Step 2: Apply INDEL-specific hard filters (GATK best practices for RNA-seq)
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" VariantFiltration \
            -R {params.reference} \
            -V {params.raw} \
            --filter-name "INDEL_LowQD"      --filter-expression "QD < {params.qd}" \
            --filter-name "INDEL_HighFS"      --filter-expression "FS > {params.fs}" \
            --filter-name "INDEL_LowReadPos"  --filter-expression "ReadPosRankSum < {params.rprs}" \
            --filter-name "INDEL_LowDP"       --filter-expression "DP < {params.dp}" \
            -O {output.vcf}

        rm -f {params.raw} {params.raw}.tbi
        """


# ── Rule 15: Merge type-filtered VCFs and select PASS-only variants ───────────
rule select_pass_variants:
    """
    Merges the SNP-filtered and INDEL-filtered VCFs, then discards all variants
    carrying any filter flag, producing the final clean PASS-only VCF.
    This is the terminal variant-calling output of the pipeline.
    """
    input:
        snps     = f"{OUTPUT_DIR}/SNPs_hardfilt.vcf.gz",
        snps_tbi = f"{OUTPUT_DIR}/SNPs_hardfilt.vcf.gz.tbi",
        indels     = f"{OUTPUT_DIR}/INDELs_hardfilt.vcf.gz",
        indels_tbi = f"{OUTPUT_DIR}/INDELs_hardfilt.vcf.gz.tbi"
    output:
        vcf = f"{OUTPUT_DIR}/Final_PASS.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_PASS.vcf.gz.tbi"
    singularity: GATK_CONTAINER
    log: f"{LOG_DIR}/select_pass_variants.log"
    params:
        reference = config["reference"]["fasta"],
        merged    = f"{OUTPUT_DIR}/Joint_typed_filtered.vcf.gz"
    resources:
        mem_mb  = 16384,
        runtime = 120
    shell:
        """
        exec &> {log}

        # Step 1: Merge SNP and INDEL filtered VCFs
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" MergeVcfs \
            -I {input.snps} \
            -I {input.indels} \
            -O {params.merged}

        # Step 2: Remove all variants with a filter flag (keep PASS only)
        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" SelectVariants \
            -R {params.reference} \
            -V {params.merged} \
            --exclude-filtered \
            -O {output.vcf}

        gatk IndexFeatureFile -I {output.vcf}

        rm -f {params.merged} {params.merged}.tbi
        """


# ── Rule 15b: Remove known RNA editing sites (REDIportal) ────────────────────
rule remove_rna_editing:
    """
    Removes known RNA A-to-I editing sites from the PASS VCF using the
    REDIportal hg38 database.  bcftools -T with the '^' prefix streams
    through the VCF and excludes any variant whose position overlaps an
    entry in the BED file (0-based coordinates handled automatically).
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_PASS.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_PASS.vcf.gz.tbi",
        # BED is only required when the filter is enabled; when bypassed we do
        # not depend on REDIportal having been downloaded (reviewer G-03/C-10).
        bed = (config["rna_editing"]["rediportal_bed"]
               if config["rna_editing"].get("enabled", True) else [])
    output:
        vcf    = f"{OUTPUT_DIR}/Final_PASS_noEdit.vcf.gz",
        tbi    = f"{OUTPUT_DIR}/Final_PASS_noEdit.vcf.gz.tbi",
        counts = f"{OUTPUT_DIR}/stats/rna_editing_filter_counts.tsv"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/remove_rna_editing.log"
    params:
        enabled = str(config["rna_editing"].get("enabled", True)).lower(),
        bed     = config["rna_editing"]["rediportal_bed"]
    resources:
        mem_mb  = 8192,
        runtime = 90
    shell:
        """
        exec &> {log}
        mkdir -p {OUTPUT_DIR}/stats
        n_before=$(set +o pipefail; bcftools view -H {input.vcf} | wc -l)

        if [ "{params.enabled}" = "true" ]; then
            # CONSERVATIVE, position-based exclusion of known REDIportal A-to-I
            # editing sites. -T ^bed streams the VCF excluding any record whose
            # position overlaps the BED (0-based coords auto-detected). The
            # edited allele/strand are NOT compared, so genuine genomic variants
            # at these positions may also be removed (reviewer C-10).
            bcftools view -T ^{params.bed} {input.vcf} -O z -o {output.vcf}
        else
            # Bypass: copy through unchanged. The pre-selection VCF Final_PASS.vcf.gz
            # is retained so users can recover these variants (reviewer G-03).
            bcftools view {input.vcf} -O z -o {output.vcf}
        fi
        bcftools index -t {output.vcf}

        n_after=$(set +o pipefail; bcftools view -H {output.vcf} | wc -l)
        removed=$(( n_before - n_after ))
        pct=$(awk -v a="$removed" -v b="$n_before" 'BEGIN{{printf (b>0)?"%.2f":"NA", (b>0)?100*a/b:0}}')
        printf 'step\tenabled\tbefore\tafter\tremoved\tpct_removed\n' > {output.counts}
        printf 'rna_editing\t%s\t%s\t%s\t%s\t%s\n' "{params.enabled}" "$n_before" "$n_after" "$removed" "$pct" >> {output.counts}
        """


# ── Rule 15c: Flag, retain and remove dense SNP clusters (RNA-seq artefacts) ─
rule filter_clusters:
    """
    Flags dense SNP clusters (>= cluster_size SNPs within window_size bp) with
    GATK VariantFiltration and then removes the flagged records.  Clusters are
    common artefacts at mis-spliced junctions and repetitive regions in
    RNA-seq data.

    Two VCFs are written and BOTH are retained (reviewer C-11 / C-13):
      Final_PASS_noEdit_clusterFlagged.vcf.gz (+ .tbi)
          every input record, with clustered SNPs carrying FILTER=SnpCluster.
          Lets users inspect what was removed, or re-select with different
          criteria, without re-running the workflow.
      Final_clean.vcf.gz (+ .tbi)
          PASS-only selection of the flagged VCF (input to annotation).
    When cluster_filter.enabled is false the flagged VCF is an unflagged copy
    of the input and Final_clean.vcf.gz contains the same records.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_PASS_noEdit.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_PASS_noEdit.vcf.gz.tbi"
    output:
        flagged     = f"{OUTPUT_DIR}/Final_PASS_noEdit_clusterFlagged.vcf.gz",
        flagged_tbi = f"{OUTPUT_DIR}/Final_PASS_noEdit_clusterFlagged.vcf.gz.tbi",
        vcf    = f"{OUTPUT_DIR}/Final_clean.vcf.gz",
        tbi    = f"{OUTPUT_DIR}/Final_clean.vcf.gz.tbi",
        counts = f"{OUTPUT_DIR}/stats/cluster_filter_counts.tsv"
    singularity: GATK_CONTAINER
    log: f"{LOG_DIR}/filter_clusters.log"
    params:
        enabled   = str(config["cluster_filter"].get("enabled", True)).lower(),
        reference = config["reference"]["fasta"],
        window    = config["cluster_filter"]["window_size"],
        size      = config["cluster_filter"]["cluster_size"]
    resources:
        mem_mb  = 16384,
        runtime = 60
    shell:
        """
        exec &> {log}
        mkdir -p {OUTPUT_DIR}/stats
        n_before=$(set +o pipefail; zcat -f {input.vcf} | grep -vc '^#' || true)

        if [ "{params.enabled}" = "true" ]; then
            # SNP-cluster screen: GATK VariantFiltration flags a SNP when
            # >= cluster_size SNPs fall within a window_size-bp window on the
            # JOINT COHORT VCF (SNPs from different individuals can share a
            # cluster). The flagged VCF is KEPT so the removed records can be
            # inspected or re-selected; PASS-only selection then drops them.
            # This is a conservative artefact screen; genuine variation can be
            # lost (reviewer C-11).
            gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" VariantFiltration \
                -R {params.reference} \
                -V {input.vcf} \
                --cluster-window-size {params.window} \
                --cluster-size {params.size} \
                -O {output.flagged}
        else
            # Bypass: the "flagged" VCF is an unflagged copy of the input, so the
            # retained file set is the same whether or not the screen is enabled.
            gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" SelectVariants \
                -R {params.reference} \
                -V {input.vcf} \
                -O {output.flagged}
        fi

        gatk --java-options "-Xmx$(( {resources.mem_mb} - 2048 ))M" SelectVariants \
            -R {params.reference} \
            -V {output.flagged} \
            --exclude-filtered \
            -O {output.vcf}

        n_after=$(set +o pipefail; zcat -f {output.vcf} | grep -vc '^#' || true)
        removed=$(( n_before - n_after ))
        pct=$(awk -v a="$removed" -v b="$n_before" 'BEGIN{{printf (b>0)?"%.2f":"NA", (b>0)?100*a/b:0}}')
        printf 'step\tenabled\tbefore\tafter\tremoved\tpct_removed\n' > {output.counts}
        printf 'cluster_filter\t%s\t%s\t%s\t%s\t%s\n' "{params.enabled}" "$n_before" "$n_after" "$removed" "$pct" >> {output.counts}
        """


# ── Rule 15d: Annotate variants with SnpEff ───────────────────────────────────
# Pipeline split across two rules because the snpEff container does not
# carry bcftools.  annotate_variants writes uncompressed VCF; bgzip_annotated_vcf
# (below) bgzips + tabix-indexes it in the bcftools container.
rule annotate_variants:
    """
    Annotates all variants in Final_clean.vcf.gz with SnpEff (hg38), adding
    ANN fields describing the functional effect of each variant on every
    overlapping transcript.  The annotated VCF is the input for the CDS filter
    and the SnpEff HTML health-check report.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_clean.vcf.gz"
    output:
        vcf    = temp(f"{OUTPUT_DIR}/Final_annotated.vcf"),
        report = f"{OUTPUT_DIR}/Final_annotated_healthCheck.html"
    singularity: SNPEFF_CONTAINER
    log: f"{LOG_DIR}/annotate_variants.log"
    params:
        genome   = config["snpeff"]["genome"],
        data_dir = config["snpeff"]["data_dir"]
    resources:
        mem_mb  = 16384,
        runtime = 120
    shell:
        """
        exec &> {log}

        snpEff -Xmx$(( {resources.mem_mb} - 2048 ))m \
            -v {params.genome} \
            -s {output.report} \
            -dataDir $(realpath {params.data_dir}) \
            {input.vcf} \
            > {output.vcf}
        """


# ── Rule 15d.bg: bgzip + tabix the annotated VCF ──────────────────────────────
rule bgzip_annotated_vcf:
    """
    Compresses Final_annotated.vcf with bgzip and writes a tabix index.
    Separate rule because the snpEff container has no bcftools.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_annotated.vcf"
    output:
        vcf = f"{OUTPUT_DIR}/Final_annotated.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_annotated.vcf.gz.tbi"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/bgzip_annotated_vcf.log"
    resources:
        mem_mb  = 4096,
        runtime = 30
    shell:
        """
        exec &> {log}
        bgzip -c {input.vcf} > {output.vcf}
        tabix -p vcf {output.vcf}
        """


# ── Rule 15e: CDS filter – keep only coding-region variants ──────────────────
# Pipeline split across two rules because the SnpSift container does not
# carry bcftools.  filter_cds writes uncompressed VCF; bgzip_cds_vcf bgzips +
# tabix-indexes it in the bcftools container.
rule filter_cds:
    """
    Retains only variants with a coding consequence (missense, synonymous,
    frameshift, stop/start changes, inframe indels) using SnpSift.
    Removes intronic, UTR, intergenic, and other non-coding MODIFIER variants
    that dominate Ribo-Zero total-RNA datasets.
    This is the terminal output of the variant-calling pipeline.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_annotated.vcf.gz"
    output:
        vcf    = temp(f"{OUTPUT_DIR}/Final_CDS.vcf"),
        counts = f"{OUTPUT_DIR}/stats/cds_filter_counts.tsv"
    singularity: SNPSIFT_CONTAINER
    log: f"{LOG_DIR}/filter_cds.log"
    params:
        enabled = str(config.get("cds_filter", {}).get("enabled", True)).lower()
    resources:
        mem_mb  = 8192,
        runtime = 30
    shell:
        """
        exec &> {log}
        mkdir -p {OUTPUT_DIR}/stats
        n_before=$(set +o pipefail; zcat -f {input.vcf} | grep -vc '^#' || true)

        if [ "{params.enabled}" = "true" ]; then
            # Keep only coding-consequence variants. This reflects the intended
            # application (coding variants); it is NOT a quality judgement on
            # non-coding variants (reviewer G-03).
            SnpSift -Xmx$(( {resources.mem_mb} - 2048 ))m filter \
                "( ANN[*].EFFECT has 'missense_variant'       ) | \
                 ( ANN[*].EFFECT has 'synonymous_variant'     ) | \
                 ( ANN[*].EFFECT has 'stop_gained'            ) | \
                 ( ANN[*].EFFECT has 'stop_lost'              ) | \
                 ( ANN[*].EFFECT has 'start_lost'             ) | \
                 ( ANN[*].EFFECT has 'frameshift_variant'     ) | \
                 ( ANN[*].EFFECT has 'inframe_insertion'      ) | \
                 ( ANN[*].EFFECT has 'inframe_deletion'       )" \
                {input.vcf} \
                > {output.vcf}
        else
            # Bypass: keep all annotated variants (coding + non-coding). Input is
            # bgzipped; decompress to the uncompressed Final_CDS.vcf that
            # bgzip_cds_vcf then recompresses (reviewer G-03).
            zcat -f {input.vcf} > {output.vcf}
        fi

        n_after=$(set +o pipefail; grep -vc '^#' {output.vcf} || true)
        removed=$(( n_before - n_after ))
        pct=$(awk -v a="$removed" -v b="$n_before" 'BEGIN{{printf (b>0)?"%.2f":"NA", (b>0)?100*a/b:0}}')
        printf 'step\tenabled\tbefore\tafter\tremoved\tpct_removed\n' > {output.counts}
        printf 'cds_filter\t%s\t%s\t%s\t%s\t%s\n' "{params.enabled}" "$n_before" "$n_after" "$removed" "$pct" >> {output.counts}
        """


# ── Rule 15e.bg: bgzip + tabix the CDS-filtered VCF ───────────────────────────
rule bgzip_cds_vcf:
    """
    Compresses Final_CDS.vcf with bgzip and writes a tabix index.
    Separate rule because the SnpSift container has no bcftools.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_CDS.vcf"
    output:
        vcf = f"{OUTPUT_DIR}/Final_CDS.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_CDS.vcf.gz.tbi"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/bgzip_cds_vcf.log"
    resources:
        mem_mb  = 4096,
        runtime = 30
    shell:
        """
        exec &> {log}
        bgzip -c {input.vcf} > {output.vcf}
        tabix -p vcf {output.vcf}
        """


# ── Rule 15g: Annotate rsIDs from dbSNP138 ───────────────────────────────────
rule annotate_rsid:
    """
    Adds dbSNP rsIDs to the ID column of Final_CDS.vcf.gz using bcftools annotate.
    Matches variants by chromosome + position + ref + alt against dbSNP138 hg38.
    Produces Final_CDS_rsID.vcf.gz — the final pipeline output used for reporting.
    """
    input:
        vcf       = f"{OUTPUT_DIR}/Final_CDS.vcf.gz",
        tbi       = f"{OUTPUT_DIR}/Final_CDS.vcf.gz.tbi",
        dbsnp     = DBSNP_GZ,
        dbsnp_tbi = DBSNP_GZ + ".tbi"
    output:
        vcf = f"{OUTPUT_DIR}/Final_CDS_rsID.vcf.gz",
        tbi = f"{OUTPUT_DIR}/Final_CDS_rsID.vcf.gz.tbi"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/annotate_rsid.log"
    resources:
        mem_mb  = 8192,
        runtime = 60
    shell:
        """
        exec &> {log}

        bcftools annotate \
            -a {input.dbsnp} \
            -c ID \
            -O z -o {output.vcf} \
            {input.vcf}

        bcftools index -t {output.vcf}
        """


# ── Rule 15f: Health check – SnpEff summary report on Final_CDS ──────────────
rule health_check_cds:
    """
    Runs SnpEff on the final CDS-filtered VCF to generate an HTML summary
    report (variant counts, effect categories, Ts/Tv, codon usage, etc.).
    The annotated VCF output is discarded — only the HTML report is kept.
    This mirrors the health-check pattern used in the annotation step.
    """
    input:
        vcf = f"{OUTPUT_DIR}/Final_CDS_rsID.vcf.gz"
    output:
        report = f"{OUTPUT_DIR}/Final_CDS_healthCheck.html"
    singularity: SNPEFF_CONTAINER
    log: f"{LOG_DIR}/health_check_cds.log"
    params:
        genome   = config["snpeff"]["genome"],
        data_dir = config["snpeff"]["data_dir"]
    resources:
        mem_mb  = 16384,
        runtime = 60
    shell:
        """
        exec &> {log}

        snpEff -Xmx$(( {resources.mem_mb} - 2048 ))m \
            -v {params.genome} \
            -s {output.report} \
            -dataDir $(realpath {params.data_dir}) \
            {input.vcf} > /dev/null
        """


# ── Rule 16: Generate per-variant statistics TSVs via bcftools ────────────────
rule variant_statistics:
    """
    Extracts quality metrics and counts from the pre-filter (Joint_all) and
    post-filter (Final_PASS) VCFs, writing flat TSV files consumed by
    visualize_variants (Rule 17).

    Outputs:
        quality_metrics.tsv  – TYPE, FILTER, QD, FS, MQ, DP per variant (pre-filter)
        filter_summary.tsv   – count of variants per filter flag
        chrom_counts.tsv     – PASS variant counts per chromosome and type
        sample_counts.tsv    – per-sample SNP / INDEL counts (PASS only)
        ts_tv.tsv            – Ts, Tv counts and ratio before and after filtering
    """
    input:
        raw_vcf  = f"{OUTPUT_DIR}/Joint_all.vcf.gz",
        pass_vcf = f"{OUTPUT_DIR}/Final_CDS.vcf.gz"
    output:
        metrics_tsv = f"{OUTPUT_DIR}/stats/quality_metrics.tsv",
        filter_tsv  = f"{OUTPUT_DIR}/stats/filter_summary.tsv",
        chrom_tsv   = f"{OUTPUT_DIR}/stats/chrom_counts.tsv",
        sample_tsv  = f"{OUTPUT_DIR}/stats/sample_counts.tsv",
        tstv_tsv    = f"{OUTPUT_DIR}/stats/ts_tv.tsv",
        sources_tsv = f"{OUTPUT_DIR}/stats/figure3_sources.tsv"
    singularity: BCFTOOLS_CONTAINER
    log: f"{LOG_DIR}/variant_statistics.log"
    resources:
        mem_mb  = 8192,
        runtime = 60
    shell:
        """
        set +o pipefail
        exec &> {log}
        mkdir -p {OUTPUT_DIR}/stats

        # Quality metrics for all variants (before PASS filter)
        bcftools query \
            -f '%TYPE\t%FILTER\t%INFO/QD\t%INFO/FS\t%INFO/MQ\t%INFO/DP\n' \
            {input.raw_vcf} \
            > {output.metrics_tsv}

        # Count PASS and Filtered variants per type.
        # Joint_all.vcf.gz is pre-filter so its FILTER column is always '.'.
        # Instead, derive counts by comparing raw vs Final_PASS VCF.
        for entry in "snps SNP" "indels INDEL"; do
            bcftools_type=$(echo $entry | cut -d' ' -f1)
            display_type=$(echo $entry | cut -d' ' -f2)
            raw_count=$(bcftools view -H -v "$bcftools_type" {input.raw_vcf} | wc -l)
            pass_count=$(bcftools view -H -v "$bcftools_type" {input.pass_vcf} | wc -l)
            filtered=$((raw_count - pass_count))
            printf '%s\tPASS\t%d\n%s\tFiltered\t%d\n' \
                "$display_type" "$pass_count" "$display_type" "$filtered"
        done > {output.filter_tsv}

        # Per-chromosome variant counts for clean (post all filters) variants
        bcftools query -f '%CHROM\t%TYPE\n' {input.pass_vcf} \
            | sort | uniq -c \
            | awk '{{print $2"\t"$3"\t"$1}}' \
            > {output.chrom_tsv}

        # Per-sample SNP (ts+tv) and INDEL counts from bcftools stats PSC block
        bcftools stats -s - {input.pass_vcf} \
            | awk '/^PSC/ {{print $3"\t"($7+$8)"\t"$9}}' \
            > {output.sample_tsv}

        # Ts/Tv ratio before and after filtering (reviewer comments C-16, C-17).
        # Columns: stage  ts  tv  ratio  source_vcf
        # The ratio is recomputed from the unrounded integer counts (ts/tv), and
        # a zero transversion count is written as 'NA' rather than a finite ratio.
        # The source VCF for each stage is recorded so the figure is reproducible.
        echo -e "stage\tts\ttv\tratio\tsource_vcf" > {output.tstv_tsv}
        bcftools stats {input.raw_vcf} \
            | awk -v src="{input.raw_vcf}" '/^TSTV/ {{r=($4>0)?sprintf("%.4f",$3/$4):"NA"; print "pre_filter\t"$3"\t"$4"\t"r"\t"src; exit}}' \
            >> {output.tstv_tsv}
        bcftools stats {input.pass_vcf} \
            | awk -v src="{input.pass_vcf}" '/^TSTV/ {{r=($4>0)?sprintf("%.4f",$3/$4):"NA"; print "post_filter\t"$3"\t"$4"\t"r"\t"src; exit}}' \
            >> {output.tstv_tsv}

        # Figure 3 source-data provenance: which VCF feeds each panel (reviewer C-16).
        {{
          printf 'panel\tdescription\tsource_vcf\n'
          printf 'A-D\tSNP/INDEL QD and DP quality distributions (pre-filter)\t%s\n' "{input.raw_vcf}"
          printf 'E\tTs/Tv counts, pre-filter\t%s\n'  "{input.raw_vcf}"
          printf 'E\tTs/Tv counts, post-filter\t%s\n' "{input.pass_vcf}"
          printf 'F\tTs/Tv ratio, pre-filter\t%s\n'   "{input.raw_vcf}"
          printf 'F\tTs/Tv ratio, post-filter\t%s\n'  "{input.pass_vcf}"
        }} > {output.sources_tsv}
        """


# ── Rule 17: Generate publication-quality figures ─────────────────────────────
rule visualize_variants:
    """
    Reads the TSV files produced by variant_statistics and writes six
    publication-quality PNG figures to results/plots/:

        variant_type_summary.png   – SNP / INDEL counts, PASS vs filtered
        filter_summary.png         – horizontal bar of filter flag frequencies
        quality_distributions.png  – QD, FS, MQ, DP histograms per variant type
        chrom_distribution.png     – per-chromosome variant counts (PASS only)
        sample_counts.png          – per-sample SNP / INDEL counts (PASS only)
        ts_tv_comparison.png       – Ts/Tv counts and ratio before vs after filtering
    """
    input:
        metrics_tsv = f"{OUTPUT_DIR}/stats/quality_metrics.tsv",
        filter_tsv  = f"{OUTPUT_DIR}/stats/filter_summary.tsv",
        chrom_tsv   = f"{OUTPUT_DIR}/stats/chrom_counts.tsv",
        sample_tsv  = f"{OUTPUT_DIR}/stats/sample_counts.tsv",
        tstv_tsv    = f"{OUTPUT_DIR}/stats/ts_tv.tsv"
    output:
        directory(f"{OUTPUT_DIR}/plots")
    singularity: PYTHON_VIZ_CONTAINER
    log: f"{LOG_DIR}/visualize_variants.log"
    params:
        script = "workflow/scripts/visualize_variants.py"
    resources:
        mem_mb  = 8192,
        runtime = 30
    shell:
        """
        exec &> {log}
        mkdir -p {output}
        python {params.script} \
            --metrics  {input.metrics_tsv} \
            --filters  {input.filter_tsv} \
            --chroms   {input.chrom_tsv} \
            --samples  {input.sample_tsv} \
            --tstv     {input.tstv_tsv} \
            --outdir   {output}
        """
