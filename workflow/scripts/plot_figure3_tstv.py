#!/usr/bin/env python3
"""
plot_figure3_tstv.py  (reviewer comments C-16 / C-17)

Regenerates manuscript Figure 3 panels E and F from ONE verified statistics
table, results/stats/ts_tv.tsv, written by the variant_statistics rule:

    stage        ts       tv      ratio   source_vcf
    pre_filter   <int>    <int>   <4dp>   results/Joint_all.vcf.gz
    post_filter  <int>    <int>   <4dp>   results/Final_CDS.vcf.gz

Panel E shows the exact transition (Ts) and transversion (Tv) counts; panel F
shows Ts/Tv recomputed here from those same integer counts (never from a
rounded value). No expected-range bands are drawn. The script refuses to plot
if a stage's source VCF is not the one named in the Figure 3 caption, and
writes the verified values next to the figure so the caption, checkpoint table
and rebuttal can quote the same numbers.

Usage:
    python -I workflow/scripts/plot_figure3_tstv.py results/stats/ts_tv.tsv OUTDIR

Outputs (OUTDIR):
    figure3_EF.png / figure3_EF.pdf     panels E and F
    figure3_EF_values.tsv               stage, ts, tv, ratio (exact), ratio_2dp, source_vcf
"""

import csv
import os
import sys
from fractions import Fraction

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as ticker  # noqa: E402

# Source VCF named in the Figure 3 caption for each stage.
CAPTION_SOURCES = {
    "pre_filter": "Joint_all.vcf.gz",
    "post_filter": "Final_CDS.vcf.gz",
}
STAGE_LABEL = {"pre_filter": "Pre-filter", "post_filter": "Post-filter"}
TS_COLOR, TV_COLOR = "#56B4E9", "#E69F00"   # Okabe-Ito, as in the pipeline plots


def read_tstv(path):
    rows = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            stage = (r.get("stage") or "").strip()
            if stage in CAPTION_SOURCES:
                rows[stage] = {
                    "ts": int(r["ts"]),
                    "tv": int(r["tv"]),
                    "source_vcf": (r.get("source_vcf") or "").strip(),
                }
    missing = [s for s in CAPTION_SOURCES if s not in rows]
    if missing:
        sys.exit(f"ERROR: {path} has no row(s) for: {', '.join(missing)}")
    for stage, want in CAPTION_SOURCES.items():
        got = os.path.basename(rows[stage]["source_vcf"])
        if got != want:
            sys.exit(f"ERROR: {stage} source is '{rows[stage]['source_vcf']}', "
                     f"but the Figure 3 caption names '{want}'.")
    return rows


def ratio_2dp(ts, tv):
    """Ts/Tv rounded half-up to 2 dp, computed exactly from integers."""
    if tv == 0:
        return None
    q = Fraction(ts, tv)
    return f"{(q * 100 + Fraction(1, 2)).__floor__() / 100:.2f}"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    tstv_path, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    rows = read_tstv(tstv_path)
    stages = list(CAPTION_SOURCES)

    # ── verified values table ────────────────────────────────────────────────
    values_path = os.path.join(outdir, "figure3_EF_values.tsv")
    with open(values_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["stage", "ts", "tv", "ratio_exact", "ratio_2dp", "source_vcf"])
        for s in stages:
            ts, tv = rows[s]["ts"], rows[s]["tv"]
            exact = f"{ts / tv:.6f}" if tv else "undefined"
            w.writerow([s, ts, tv, exact, ratio_2dp(ts, tv) or "undefined",
                        rows[s]["source_vcf"]])
    print(open(values_path).read(), end="")

    # ── figure ───────────────────────────────────────────────────────────────
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
    })
    fig, (ax_e, ax_f) = plt.subplots(1, 2, figsize=(10, 4.2))
    x = range(len(stages))
    width = 0.36
    ts_vals = [rows[s]["ts"] for s in stages]
    tv_vals = [rows[s]["tv"] for s in stages]
    labels = [STAGE_LABEL[s] for s in stages]

    # Panel E: exact Ts / Tv counts on a log axis.
    ax_e.bar([i - width / 2 for i in x], ts_vals, width, color=TS_COLOR,
             label="Transitions (Ts)")
    ax_e.bar([i + width / 2 for i in x], tv_vals, width, color=TV_COLOR,
             label="Transversions (Tv)")
    ax_e.set_yscale("log")
    ax_e.set_ylim(top=max(ts_vals) * 4)
    ax_e.set_xticks(list(x))
    ax_e.set_xticklabels(labels)
    ax_e.set_ylabel("Variant count (log scale)")
    ax_e.set_title("Ts and Tv counts")
    ax_e.yaxis.set_major_formatter(ticker.FuncFormatter(
        lambda v, _: f"{v / 1e6:.0f}M" if v >= 1e6 else
        (f"{v / 1e3:.0f}K" if v >= 1e3 else f"{v:.0f}")))
    for i, (ts, tv) in enumerate(zip(ts_vals, tv_vals)):
        ax_e.text(i - width / 2, ts * 1.12, f"{ts:,}", ha="center", va="bottom", fontsize=8)
        ax_e.text(i + width / 2, tv * 1.12, f"{tv:,}", ha="center", va="bottom", fontsize=8)
    ax_e.legend(loc="upper right", fontsize=8)

    # Panel F: Ts/Tv recomputed from the same integer counts; no bands.
    ratios = [(ts / tv) if tv else None for ts, tv in zip(ts_vals, tv_vals)]
    finite = [r for r in ratios if r is not None]
    ymax = max(finite) * 1.3 if finite else 1.0
    ax_f.bar(list(x), [r or 0 for r in ratios], 0.45, color=[TS_COLOR, TV_COLOR])
    ax_f.set_ylim(0, ymax)
    ax_f.set_xticks(list(x))
    ax_f.set_xticklabels(labels)
    ax_f.set_ylabel("Ts/Tv ratio (Ts / Tv)")
    ax_f.set_title("Ts/Tv ratio")
    for i, (ts, tv) in enumerate(zip(ts_vals, tv_vals)):
        r2 = ratio_2dp(ts, tv)
        if r2 is None:
            ax_f.text(i, ymax * 0.04, "undefined\n(Tv = 0)", ha="center", va="bottom",
                      fontsize=9, fontweight="bold", color="#D55E00")
        else:
            ax_f.text(i, ratios[i] + ymax * 0.02, r2, ha="center", va="bottom",
                      fontsize=11, fontweight="bold")

    for ax, letter in ((ax_e, "E"), (ax_f, "F")):
        ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontsize=16,
                fontweight="bold", va="bottom")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = os.path.join(outdir, f"figure3_EF.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved: {out}")


if __name__ == "__main__":
    main()
