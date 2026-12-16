"""Draw HUVEC Hi-C context figures for ENG, ACVRL1, SMAD4, GDF2 (hg38, +/-500 kb).

Heatmaps come from the 3D Genome Browser 2.0 public API (dataset 120, HUVEC GSE63525, raw counts, 10 kb),
cached under hic/api/<gene>_heat.json. TADs / loops / PC1 come from hic/api (see hic_gene_context.py).
Usage: python hic_gene_figures.py <HHT_work dir>
"""
import json, sys, urllib.request
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

W = Path(sys.argv[1])
sys.path.insert(0, str(W / "scripts"))
from hic_gene_context import GENES, FLANK, BigWig, read_tads, read_loops, API  # noqa: E402

RES = 10000
URL = ("https://3dgenome.fsm.northwestern.edu/api/data/datasets/120/heatmap?x_chrom={c}&x_start={s}&x_end={e}"
       "&y_chrom={c}&y_start={s}&y_end={e}&resolution={r}&lock_resolution=true&normalization=raw"
       "&display_mode=rectangle&auto_resolution=false")


def heat(gene, c, s, e):
    p = API / f"{gene}_heat.json"
    if not p.exists():
        with urllib.request.urlopen(URL.format(c=c, s=s, e=e, r=RES), timeout=120) as r:
            p.write_bytes(r.read())
    d = json.loads(p.read_text())
    lab = d["x_labels"]
    x0 = int(lab[0].split(":")[1].split("-")[0])
    return np.array(d["data"], float), x0, d["resolution"]


def main():
    tads, loops = read_tads(), read_loops()
    bw = BigWig(API / "pc1.raw")
    fig, axes = plt.subplots(2, 4, figsize=(18, 7.2), gridspec_kw={"height_ratios": [3.2, 1]})
    for j, (g, (c, gs, ge, strand)) in enumerate(GENES.items()):
        s, e = gs - FLANK, ge + FLANK
        m, x0, res = heat(g, c, s, e)
        n = m.shape[0]
        mb = lambda x: x / 1e6  # noqa: E731
        ax = axes[0, j]
        v = np.log1p(m)
        vmax = np.percentile(v[v > 0], 97)
        # 45-degree triangle: rotate upper triangle
        X, Y = np.meshgrid(np.arange(n + 1), np.arange(n + 1))
        xs = (X + Y) / 2 * res + x0
        ys = (Y - X) / 2 * res
        vv = np.where(np.triu(np.ones_like(v)) > 0, v, np.nan)
        ax.pcolormesh(mb(xs), ys / 1e3, vv.T, cmap="Reds", vmin=0, vmax=vmax, shading="flat", rasterized=True)
        ax.set_ylim(0, 450)
        ax.set_xlim(mb(s), mb(e))
        for tc, a, b in tads:
            if tc == c and b > s and a < e:
                h = (b - a) / 2 / 1e3
                ax.add_patch(Polygon([(mb(a), 0), (mb((a + b) / 2), h), (mb(b), 0)], fill=False,
                                     ec="#1f4e79", lw=1.4, ls="--"))
        for l in loops:
            if l[0] == c and l[1] >= s and l[5] <= e:
                cx = (l[1] + l[5]) / 2
                cy = (l[4] - l[1]) / 2 / 1e3
                ax.plot(mb(cx), cy, "o", mfc="none", mec="#2e7d32", ms=6, mew=1.2)
        ax.axvspan(mb(gs), mb(ge), color="#ffb300", alpha=.55, lw=0)
        ax.set_title(f"{g}  {c}:{gs:,}-{ge:,} ({strand})", fontsize=10)
        ax.set_ylabel("distance (kb)" if j == 0 else "")
        ax.tick_params(labelbottom=False)
        # PC1
        ax2 = axes[1, j]
        for a, b, val in bw.intervals(c, s, e):
            ax2.bar(mb((a + b) / 2), val, width=mb(b - a) * .95, color="#c62828" if val > 0 else "#1565c0")
        ax2.axhline(0, color="k", lw=.6)
        ax2.axvspan(mb(gs), mb(ge), color="#ffb300", alpha=.55, lw=0)
        ax2.set_xlim(mb(s), mb(e)); ax2.set_ylim(-1.2, 1.2)
        ax2.set_xlabel(f"{c} position (Mb, hg38)")
        ax2.set_ylabel("PC1" if j == 0 else "")
    fig.suptitle("HUVEC in situ Hi-C (GSE63525; 3D Genome Browser 2.0, hg38, raw counts, 10 kb) — "
                 "dashed = TAD calls, green circles = loops, orange = gene body; PC1>0 red (A), <0 blue (B)",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, .95))
    out = W / "figures" / "HHT_HUVEC_HiC_gene_context.png"
    fig.savefig(out, dpi=160)
    print(out)


if __name__ == "__main__":
    main()
