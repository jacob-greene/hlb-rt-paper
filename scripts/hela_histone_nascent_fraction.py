"""HeLa nascent transcription of RD histone genes across S phase: per-gene fraction of nascent
EU-RNA in the early (E), mid (M) and late (L) S-phase libraries.

Genes: built as in hela_matched_boxplots.py (protein-coding genes with a nascent timing value
(>= 20 EU reads), a total EU-RNA TPM > 0 and an RT value). E, M, L = gene-body TPM in each
phase library (MT-* genes excluded from the TPM denominator, see nascent_timing.py);
fraction = E / (E + M + L), and so on.
Panels: all RD histone genes, the HIST1 cluster, the HIST2 cluster. One thin line per gene;
bold line = median with a 95 % bootstrap CI (2,000 resamples, seed 0). Dashed line = median
fraction of all expressed non-histone genes (the control pool of hela_matched_boxplots.py).
Test: two-sided Wilcoxon signed-rank test on the TPM, E vs M and M vs L (zero differences
dropped; exact distribution for n <= 50 without ties, else normal approximation with tie
correction and no continuity correction). Gene-level: RD genes are clustered, so P overstates
the evidence.

Outputs (<outdir>/): hela_histone_nascent_fraction.{png,pdf}, _values.csv (per gene),
_stats.csv (per group: n, medians, P values), _summary.csv (plotted medians and CIs)

Usage: hela_histone_nascent_fraction.py <all_coding.parquet> <histones.parquet> <rt.bigWig>
                                        <nascent_timing.csv> [outdir (default figures)]
"""
import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

from hela_matched_boxplots import table  # noqa: E402

NAME = "hela_histone_nascent_fraction"
NBOOT, SEED = 2000, 0
GROUPS = {"RD": "All RD histone genes", "HIST1": "HIST1 cluster", "HIST2": "HIST2 cluster"}
COL = {"HIST1": "#d65f5f", "HIST2": "#4878d0", "HIST3": "#8c8c8c", "HIST4": "#8c8c8c"}
PHASES = "EML"


def wilcoxon(x, y):
    """Two-sided Wilcoxon signed-rank test of x - y: (W+, P)."""
    d = np.asarray(x, float) - np.asarray(y, float)
    d = d[d != 0]
    n = len(d)
    r = pd.Series(np.abs(d)).rank().to_numpy()
    w = r[d > 0].sum()
    _, t = np.unique(r, return_counts=True)
    if n <= 50 and (t == 1).all():
        # exact null distribution of W+ (integer ranks 1..n)
        c = np.zeros(n * (n + 1) // 2 + 1)
        c[0] = 1
        for k in range(1, n + 1):
            c[k:] = c[k:] + c[:-k].copy()
        c /= c.sum()
        wi = int(round(w))
        p = 2 * min(c[:wi + 1].sum(), c[wi:].sum())
    else:
        mn = n * (n + 1) / 4
        se = math.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (t ** 3 - t).sum() / 48)
        p = math.erfc(abs(w - mn) / se / math.sqrt(2))
    return w, min(1.0, p)


def pstr(p):
    return f"P = {p:.1e}" if p < 1e-3 else f"P = {p:.3f}"


def plot(d, grp, summ, st, path):
    sns.set_theme(style="whitegrid", context="notebook")
    plt.rcParams["pdf.fonttype"] = 42
    x = np.arange(3)
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 4.2), sharey=True)
    ref = summ[summ.group == "all_expressed"].set_index("phase").loc[list(PHASES)]
    for ax, g in zip(axs, GROUPS):
        v = d[grp[g]]
        for _, r in v.iterrows():
            ax.plot(x, [r["f" + p] for p in PHASES], color=COL[r.histone_cluster], lw=0.7, alpha=0.45)
        s = summ[summ.group == g].set_index("phase").loc[list(PHASES)]
        ax.errorbar(x, s["median"], yerr=[s["median"] - s.ci_lo, s.ci_hi - s["median"]], color="black", lw=2.6,
                    capsize=4, marker="o", ms=6, zorder=5, label="median (95 % bootstrap CI)")
        ax.plot(x, ref["median"], color="black", ls="--", lw=1.3, zorder=4, label="all expressed genes, median")
        t = st.loc[g]
        ax.set_title(f"{GROUPS[g]} (n = {int(t.n)})", fontsize=11)
        ax.text(0.5, 0.97, f"E vs M: {pstr(t.p_E_vs_M)}\nM vs L: {pstr(t.p_M_vs_L)}",
                transform=ax.transAxes, ha="center", va="top", fontsize=8.5)
        ax.set_xticks(x, ["Early S", "Mid S", "Late S"])
        ax.set_xlim(-0.3, 2.3)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.8)
            sp.set_color("black")
    axs[0].set_ylim(0, 1)
    axs[0].set_ylabel("Fraction of gene's E + M + L TPM")
    h = [plt.Line2D([], [], color=COL[c], lw=1) for c in ("HIST1", "HIST2", "HIST3")]
    h += axs[0].get_legend_handles_labels()[0]
    lab = ["HIST1 gene", "HIST2 gene", "HIST3 / HIST4 gene"] + axs[0].get_legend_handles_labels()[1]
    fig.legend(h, lab, loc="lower center", ncol=len(h), fontsize=8.5, frameon=False)
    fig.suptitle("HeLa nascent transcription of RD histone genes across S phase", fontsize=12)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    for a in ("coding", "histones", "rt_track", "nascent"):
        ap.add_argument(a)
    ap.add_argument("outdir", nargs="?", default="figures")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    d = table(a.coding, a.histones, a.rt_track, a.nascent)
    d = d.rename(columns={"tpm_T1": "E", "tpm_T2": "M", "tpm_T3": "L"})
    s = d[list(PHASES)].sum(axis=1)
    for p in PHASES:
        d["f" + p] = d[p] / s
    grp = {"RD": d.rd, "HIST1": d.histone_cluster.eq("HIST1"), "HIST2": d.histone_cluster.eq("HIST2")}

    cols = ["gene_name", "histone_cluster", "chrom", "tss", "E", "M", "L", "fE", "fM", "fL"]
    pd.concat([d[m][cols].assign(group=g) for g, m in grp.items()]).to_csv(
        out / f"{NAME}_values.csv", index=False, float_format="%.5g")

    rng = np.random.default_rng(SEED)
    rows = []
    for g, m in grp.items():
        for p in PHASES:
            x = d.loc[m, "f" + p].to_numpy()
            lo, hi = np.percentile(np.median(rng.choice(x, (NBOOT, len(x))), 1), [2.5, 97.5])
            rows.append(dict(group=g, phase=p, n=len(x), median=np.median(x), ci_lo=lo, ci_hi=hi))
    for p in PHASES:
        rows.append(dict(group="all_expressed", phase=p, n=int(d.pool.sum()), median=d.loc[d.pool, "f" + p].median()))
    summ = pd.DataFrame(rows)
    summ.to_csv(out / f"{NAME}_summary.csv", index=False, float_format="%.5g")

    st = []
    for g, m in grp.items():
        x = d[m]
        st.append(dict(group=g, n=len(x), median_E=x.E.median(), median_M=x.M.median(), median_L=x.L.median(),
                       n_M_below_E=int((x.M < x.E).sum()), n_L_below_M=int((x.L < x.M).sum()),
                       p_E_vs_M=wilcoxon(x.E, x.M)[1], p_M_vs_L=wilcoxon(x.M, x.L)[1]))
    st = pd.DataFrame(st)
    st.to_csv(out / f"{NAME}_stats.csv", index=False, float_format="%.4g")
    print(st.to_string(index=False, float_format="%.3g"))
    plot(d, grp, summ, st.set_index("group"), out / NAME)


if __name__ == "__main__":
    main()
