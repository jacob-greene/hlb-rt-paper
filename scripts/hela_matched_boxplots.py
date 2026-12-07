"""HeLa boxplots: RD histone genes vs matched non-histone genes, for transcription timing and
for replication timing.

Genes: built as in nascent_rt_eu.py: protein-coding genes with a nascent timing value (>= 20 EU
reads), a total EU-RNA TPM > 0 and an RT value. TPM = mean EU-RNA TPM over the early, mid and
late S-phase libraries (TPM: reads per gene-body length, MT-* genes excluded; see nascent_timing.py).
Scales: transcription timing (nascent_timing.py) and RT (HeLa-S3 ENCODE track on the Figure 1
scale: genome-wide percentile of 10 kb bins) both run from 0 = early to 1 = late.

Matching: nearest neighbour WITHOUT replacement on percentile ranks (over all scored genes;
Euclidean distance when matched on two variables). K rounds; in each round the RD genes take
their nearest unused control in a seeded random order. Pool = non-RD protein-coding genes minus
the replication-independent histone variant genes.
  Transcription timing plot: TPM-, RT- and TPM + RT-matched controls.
  Replication timing plot:   TPM-, transcription timing (TT)- and TPM + TT-matched controls.

Test: two-sided Mann-Whitney U test, RD genes vs each control group (normal approximation with
tie and continuity correction). Gene-level: RD genes are clustered, so P overstates the evidence.
The replication timing stats also test |RT - 0.5| (distance from mid-S; 0.5 is the genome-wide
median on the percentile scale).

Outputs (<outdir>/, per plot): <name>.png, <name>.pdf, <name>_values.csv, <name>_stats.csv
  hela_matched_transcription_timing   hela_matched_replication_timing

Usage: hela_matched_boxplots.py <all_coding.parquet> <histones.parquet> <rt.bigWig>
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
import pyBigWig  # noqa: E402
import seaborn as sns  # noqa: E402

import rd_histones  # noqa: E402
from nascent_rt_eu import RD_CLUSTERS, RI_VARIANTS, RTScale  # noqa: E402

K, SEED = 3, 0
MID = 0.5
PLOTS = {
    "hela_matched_transcription_timing": dict(
        y="timing", title="HeLa transcription timing", width=6,
        ylabel="Nascent EU-RNA transcription timing\n(0=early, 1=late)",
        groups={"tpm": ["r_tpm"], "rt": ["r_rt"], "tpm_rt": ["r_tpm", "r_rt"]},
        labels={"tpm": "TPM-matched", "rt": "RT-matched", "tpm_rt": "TPM + RT\nmatched"},
        cols=["group", "gene_name", "rd_gene", "distance", "timing", "tpm", "rt", "r_tpm", "r_rt"]),
    "hela_matched_replication_timing": dict(
        y="rt", title="HeLa replication timing",
        ylabel="HeLa-S3 replication timing\n(0=early, 1=late)",
        groups={"tpm": ["r_tpm"], "tt": ["r_tt"], "tpm_tt": ["r_tpm", "r_tt"]},
        labels={"tpm": "TPM-matched", "tt": "Transcription\ntiming-\nmatched", "tpm_tt": "TPM +\ntranscription\ntiming-matched"},
        width=6.6,
        cols=["group", "gene_name", "rd_gene", "distance", "rt", "tpm", "timing", "r_tpm", "r_tt"]),
}
PAL = ["#d65f5f", "#bdbdbd", "#969696", "#737373"]


def table(coding, histones, rt_track, nascent):
    genes = pd.read_parquet(coding)
    h = pd.read_parquet(histones)
    rd_histones.check(h)
    h = h[["gene_id", "histone_cluster"]]
    genes = genes.merge(h, on="gene_id", how="left")
    genes["rd"] = genes.histone_cluster.isin(RD_CLUSTERS)
    rts = RTScale(pyBigWig.open(rt_track), genes)
    genes["rt"] = rts(rts.sig)
    nas = pd.read_csv(nascent).drop(columns="gene_id").dropna(subset=["timing"])
    d = genes.merge(nas, on="gene_name").drop_duplicates("gene_name")
    d["tpm"] = (d.tpm_T1 + d.tpm_T2 + d.tpm_T3) / 3
    d["log_tpm"] = np.log10(d.tpm.where(d.tpm > 0))
    d = d.dropna(subset=["log_tpm", "rt"]).reset_index(drop=True)
    d["r_tpm"] = d.tpm.rank(pct=True)
    d["r_rt"] = d.rt.rank(pct=True)
    d["r_tt"] = d.timing.rank(pct=True)
    d["pool"] = ~d.rd & ~d.gene_name.isin(RI_VARIANTS)
    return d


def match(d, cols, k, seed):
    rd, pool = d[d.rd], d[d.pool]
    P, R = pool[cols].to_numpy(), rd[cols].to_numpy()
    D = np.sqrt(((R[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    used = np.zeros(len(pool), bool)
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(k):
        for i in rng.permutation(len(rd)):
            dist = np.where(used, np.inf, D[i])
            j = int(np.argmin(dist))
            used[j] = True
            rows.append((rd.gene_name.iat[i], pool.index[j], dist[j]))
    m = pd.DataFrame(rows, columns=["rd_gene", "idx", "distance"])
    return m.join(d[["gene_name", "timing", "tpm", "rt", "r_tpm", "r_rt", "r_tt"]], on="idx").drop(columns="idx")


def mannwhitney(x, y):
    """Two-sided Mann-Whitney U: (U of x, P); normal approximation, tie + continuity correction."""
    n1, n2 = len(x), len(y)
    r = pd.Series(np.concatenate([x, y])).rank().to_numpy()
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    _, t = np.unique(r, return_counts=True)
    n = n1 + n2
    s = math.sqrt(n1 * n2 / 12 * ((n + 1) - (t ** 3 - t).sum() / (n * (n - 1))))
    z = (max(u, n1 * n2 - u) - n1 * n2 / 2 - 0.5) / s
    return u, min(1.0, math.erfc(z / math.sqrt(2)))


def star(p):
    return next((s for t, s in ((1e-3, "***"), (1e-2, "**"), (5e-2, "*")) if p < t), "n.s.")


def test_timing(rd, c):
    u, p = mannwhitney(rd, c)
    auc = 1 - u / (len(rd) * len(c))  # P(RD gene earlier than control), ties count half
    return dict(n_rd=len(rd), n_ctrl=len(c), median_rd=np.median(rd), median_ctrl=np.median(c),
                median_diff=np.median(rd) - np.median(c), p_rd_earlier=auc,
                rank_biserial=2 * auc - 1, p=p, stars=star(p))


def test_rt(rd, c):
    u, p = mannwhitney(rd, c)
    a = u / (len(rd) * len(c))  # P(RD gene later than control), ties count half
    dr, dc = np.abs(rd - MID), np.abs(c - MID)
    u2, p2 = mannwhitney(dr, dc)
    a2 = 1 - u2 / (len(rd) * len(c))  # P(RD gene closer to mid-S than control)
    return dict(n_rd=len(rd), n_ctrl=len(c), median_rd=np.median(rd), median_ctrl=np.median(c),
                median_diff=np.median(rd) - np.median(c), p_rd_later=a, rank_biserial=2 * a - 1, p=p, stars=star(p),
                median_absdev_rd=np.median(dr), median_absdev_ctrl=np.median(dc), p_rd_closer_mid=a2,
                p_mid=p2, stars_mid=star(p2))


def plot(v, st, spec, path):
    sns.set_theme(style="whitegrid", context="notebook")
    plt.rcParams["pdf.fonttype"] = 42
    order = ["rd"] + list(spec["groups"])
    label = {"rd": "Histone genes", **spec["labels"]}
    pal = dict(zip(order, PAL))
    y = spec["y"]
    np.random.seed(0)
    fig, ax = plt.subplots(figsize=(spec["width"], 5.4))
    sns.boxplot(data=v, x="group", y=y, order=order, hue="group", palette=pal, ax=ax, width=0.5,
                showfliers=False, legend=False, linewidth=1.2, linecolor="black",
                medianprops=dict(color="black", linewidth=1))
    sns.stripplot(data=v, x="group", y=y, order=order, ax=ax, color="black", size=2.5, alpha=0.45,
                  jitter=0.18)
    ax.axhline(MID, color="k", linestyle=":", alpha=0.4)
    n = v.group.value_counts()
    ax.set_xticks(range(4), [f"{label[g]}\n(n={n[g]})" for g in order])
    ax.set_xlabel("")
    ax.set_ylabel(spec["ylabel"])
    ax.set_ylim(0, 1.32)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    for i, g in enumerate(order[1:], start=1):
        s = st.loc[g]
        yb = 1.0 + 0.1 * (i - 1)
        ax.plot([0, 0, i, i], [yb, yb + 0.02, yb + 0.02, yb], color="black", lw=0.9)
        ax.text(i / 2, yb + 0.025, f"{s.stars}  P = {s.p:.1e}", ha="center", va="bottom", fontsize=9)
    ax.set_title(spec["title"])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.8)
        sp.set_color("black")
    plt.tight_layout()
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
    rd = d[d.rd]
    for name, spec in PLOTS.items():
        y = spec["y"]
        test = test_rt if y == "rt" else test_timing
        ms = {g: match(d, cols, K, SEED) for g, cols in spec["groups"].items()}
        v = [rd.assign(group="rd", rd_gene=rd.gene_name, distance=0.0)] + [m.assign(group=g) for g, m in ms.items()]
        v = pd.concat(v)[spec["cols"]]
        v.to_csv(out / f"{name}_values.csv", index=False, float_format="%.5g")
        st = pd.DataFrame([dict(group=g, **test(rd[y].values, m[y].values)) for g, m in ms.items()])
        st.to_csv(out / f"{name}_stats.csv", index=False, float_format="%.4g")
        print(name)
        print(st.to_string(index=False, float_format="%.3g"))
        plot(v, st.set_index("group"), spec, out / name)


if __name__ == "__main__":
    main()
