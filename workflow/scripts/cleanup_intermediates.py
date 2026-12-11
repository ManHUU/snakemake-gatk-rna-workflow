#!/usr/bin/env python3
"""
cleanup_intermediates.py  (reviewer comment C-13, uses the C-06 path guard)

A SEPARATE, EXPLICIT cleanup action - never called automatically by the
workflow. It deletes only an explicit, workflow-owned list of redundant
intermediate alignment files, inside the path-safety-validated output_dir, and
only AFTER you have confirmed the required outputs. Deletion is DISABLED by
default (preview/dry-run); pass --delete to actually remove the previewed files.

WHEN to run it: after the run has completed and you have verified the final
VCFs + indexes, QC reports, stats/ and provenance (safe stopping point 2). A
sample's files are only offered for deletion once that sample's per-sample
calling is complete ({sample}.g.vcf.gz AND .g.vcf.gz.tbi present), so a run that
is still in progress cannot lose inputs it has not consumed yet.

ELIGIBLE for cleanup (exact patterns, relative to output_dir):
    {sample}.sorted.bam, {sample}.sorted.bam.bai                 (star_align / index_sorted_bam)
    {sample}.markdup.bam, {sample}.markdup.bam.bai               (mark_duplicates)
    {sample}.markdup.filtered.bam, {sample}.markdup.filtered.bam.bai
                                                                 (filter_standard_contigs / index_filtered_bam)
    {sample}.split.bam, {sample}.split.bai                       (split_n_cigar_reads)
    trimmed/{sample}_1.trimmed.fastq, trimmed/{sample}_2.trimmed.fastq   (fastp_trim, paired-end)
    trimmed/{sample}.trimmed.fastq                               (fastp_trim, single-end)

RETAINED (never touched here):
    {sample}.BQSR.bam / .BQSR.bai, {sample}.recal_data.table     final BAM used for calling
    {sample}.g.vcf.gz / .tbi                                     per-sample gVCFs (repeat joint calling)
    {sample}.Log.final.out, {sample}.markdup_metrics.txt,
    trimmed/{sample}_fastp.{html,json}, qc/                      QC inputs and reports
    Joint_all, Final_PASS, Final_PASS_noEdit,
    Final_PASS_noEdit_clusterFlagged, Final_clean, Final_annotated,
    Final_CDS, Final_CDS_rsID (.vcf.gz + .tbi)                   all cohort VCFs
    stats/, plots/, *_healthCheck.html, logs/, config/, sample sheet

WHAT RERUNS after deletion: nothing, as long as the retained files above stay in
place - Snakemake does not regenerate a missing intermediate when every
downstream output is present. Deleted files are only rebuilt if a job that
consumes them must rerun, and then the chain is rebuilt from the earliest
retained input:
    * re-running SplitNCigarReads / BQSR / HaplotypeCaller for a sample (changed
      parameters or code, --forcerun, or a deleted BQSR BAM)  -> fastp_trim ->
      star_align -> mark_duplicates -> filter_standard_contigs ->
      split_n_cigar_reads -> ... for that sample, from the raw FASTQs;
    * re-running star_align (e.g. a new STAR index)          -> fastp_trim first.
Cohort-level steps (joint genotyping, filtering, annotation) only need the
retained gVCFs and are unaffected. Keep the raw FASTQs archived.

Samples are read from the sample sheet (config: units, default config/units.tsv),
the single source of truth used by the workflow — this does NOT glob fastq_dir.

Usage:
    python -I workflow/scripts/cleanup_intermediates.py            # preview
    python -I workflow/scripts/cleanup_intermediates.py --delete   # delete
    python -I workflow/scripts/cleanup_intermediates.py --config config/config.yaml
"""

import argparse
import csv
import os
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pathsafe  # noqa: E402


def discover_samples(units_tsv):
    """Read the `sample` column of the sample sheet (one row per sample)."""
    samples = []
    with open(units_tsv, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            s = (row.get("sample") or "").strip()
            if s:
                samples.append(s)
    return sorted(set(samples))


def owned_intermediates(samples, paired):
    files = []
    for s in samples:
        files += [
            f"{s}.sorted.bam", f"{s}.sorted.bam.bai",
            f"{s}.markdup.bam", f"{s}.markdup.bam.bai",
            f"{s}.markdup.filtered.bam", f"{s}.markdup.filtered.bam.bai",
            f"{s}.split.bam", f"{s}.split.bai",
        ]
        if paired:
            files += [f"trimmed/{s}_1.trimmed.fastq", f"trimmed/{s}_2.trimmed.fastq"]
        else:
            files += [f"trimmed/{s}.trimmed.fastq"]
    return files


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--delete", action="store_true",
                    help="actually delete the previewed files (default: preview only)")
    args = ap.parse_args()

    project_root = os.getcwd()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    output_dir = cfg["output_dir"]
    paired = cfg.get("sequencing_type", "paired") == "paired"
    units_tsv = cfg.get("units", "config/units.tsv")

    # Re-validate output_dir with the same guard the workflow uses at startup.
    out = pathsafe.resolve_output_dir(output_dir, project_root)
    allowed_root = str(out.parent)

    samples = discover_samples(units_tsv)
    if not samples:
        print(f"No samples found in {units_tsv}; nothing to do.")
        return

    # Only offer a sample's intermediates once its per-sample calling finished.
    ready, pending = [], []
    for s in samples:
        gvcf = out / f"{s}.g.vcf.gz"
        if gvcf.is_file() and (out / f"{s}.g.vcf.gz.tbi").is_file():
            ready.append(s)
        else:
            pending.append(s)
    for s in pending:
        print(f"  Skipping {s}: {s}.g.vcf.gz(.tbi) not found - per-sample calling "
              "is not complete, so its intermediates are still needed.")
    if not ready:
        print("No sample has completed per-sample calling; nothing to do.")
        return
    owned = owned_intermediates(ready, paired)

    targets = pathsafe.cleanup_files(output_dir, allowed_root, project_root,
                                     owned, dry_run=not args.delete)
    action = "Deleted" if args.delete else "Would delete (preview)"
    if not targets:
        print("No eligible intermediate files are present.")
        return
    total = 0
    for t in targets:
        try:
            total += t.stat().st_size if not args.delete else 0
        except OSError:
            pass
        print(f"  {action}: {t}")
    if not args.delete:
        print(f"\n{len(targets)} file(s), ~{total/1e9:.2f} GB. "
              "Re-run with --delete to remove them.")
        print("After deletion nothing reruns while the retained BQSR BAMs, gVCFs "
              "and VCFs stay in place;\nsee the header of this script for what "
              "is rebuilt if an upstream step must be re-run.")
    else:
        print(f"\n{len(targets)} file(s) deleted.")


if __name__ == "__main__":
    main()
