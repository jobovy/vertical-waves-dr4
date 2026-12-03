"""Completeness of Gaia DR4 for the number-count and velocity samples:
 1. apparent-magnitude distribution of all gaia_source entries at high
    latitude (turnover = faint completeness limit), and the fractions with a
    parallax, a BP-RP colour, and an RV;
 2. parallax precision vs G (sets the distance to which a parallax/error cut
    is complete);
 3. fraction of nearby stars with a Gaia DR4 RV across the CMD.
"""
import json
import os
import sys

import healpy
import matplotlib
import numpy
import pyarrow.parquet as pq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config, plotting  # noqa: E402


def main():
    plotting.setup()
    h = numpy.load(os.path.join(config.SAMPLEDIR, "ghist_hp5.npz"))
    gb = h["gbins"]
    gc = 0.5 * (gb[1:] + gb[:-1])
    th, ph = healpy.pix2ang(2 ** 5, numpy.arange(12 * 4 ** 5), nest=True)
    bpix = 90.0 - numpy.degrees(th)
    res = {"nrows_gaia_source": int(h["nrows"])}
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for blo, col in [(30, "C0"), (50, "C1"), (70, "C2")]:
        pm = numpy.fabs(bpix) > blo
        tot = h["all"][pm].sum(0).astype(float)
        ax[0].semilogy(gc, tot / 0.05, col, label=f"$|b|>{blo}^\\circ$ all")
        # power-law fit over 15 < G < 18.5 to define the turnover
        fm = (gc > 15) & (gc < 18.5)
        p = numpy.polyfit(gc[fm], numpy.log10(tot[fm]), 1)
        pred = 10 ** numpy.polyval(p, gc)
        ax[0].semilogy(gc, pred / 0.05, col, ls=":", lw=0.8)
        ratio = tot / pred
        g99 = gc[(gc > 17) & (ratio < 0.99)][0]
        g90 = gc[(gc > 17) & (ratio < 0.90)][0]
        g50 = gc[(gc > 17) & (ratio < 0.50)][0]
        res[f"turnover_b{blo}"] = dict(g99=float(g99), g90=float(g90), g50=float(g50))
        for k, ls in [("plx", "-"), ("bprp", "--"), ("rv", ":")]:
            ax[1].plot(gc, h[k][pm].sum(0) / numpy.maximum(tot, 1), color=col, ls=ls,
                       label=f"$|b|>{blo}^\\circ$ " + {"plx": "with parallax", "bprp": "with BP-RP", "rv": "with RV"}[k])
        for k in ["plx", "bprp"]:
            fr = h[k][pm].sum(0) / numpy.maximum(tot, 1)
            res[f"frac_{k}_b{blo}"] = {f"{g:.1f}": float(fr[numpy.argmin(numpy.fabs(gc - g))]) for g in [6.5, 8, 12, 16, 17, 18, 19, 20, 20.5, 21]}
    ax[0].set_xlabel("G")
    ax[0].set_ylabel("dN/dG (all gaia_source)")
    ax[0].set_xlim(3, 22.5)
    ax[0].legend(frameon=False)
    ax[0].set_title("dotted: power law fit to 15<G<18.5")
    ax[1].set_xlabel("G")
    ax[1].set_ylabel("fraction")
    ax[1].set_xlim(3, 22.5)
    ax[1].set_ylim(0, 1.05)
    ax[1].legend(frameon=False, fontsize=7, ncol=3)
    fig.savefig(os.path.join(config.FIGDIR, "completeness_G.png"))
    plt.close(fig)

    # parallax precision vs G (bright/nearby stars so the parallax cut does not bias it)
    t = pq.read_table(os.path.join(config.SAMPLEDIR, "dens_sample.parquet"),
                      columns=["G", "plx", "plx_err", "b", "bp_rp", "has_rv", "ruwe"])
    G, plx, pe, b, bprp, hasrv = (t[k].to_numpy(zero_copy_only=False) for k in ["G", "plx", "plx_err", "b", "bp_rp", "has_rv"])
    del t
    sel = (plx > 2.5) & (numpy.fabs(b) > 30)
    gbins = numpy.arange(5, 21.01, 0.25)
    gcc = 0.5 * (gbins[1:] + gbins[:-1])
    idx = numpy.digitize(G[sel], gbins) - 1
    pcts = numpy.full((len(gcc), 4), numpy.nan)
    for i in range(len(gcc)):
        e = pe[sel][idx == i]
        if len(e) > 50:
            pcts[i] = numpy.percentile(e, [50, 90, 95, 99])
    numpy.savetxt(os.path.join(config.RESDIR, "plx_err_percentiles.txt"), numpy.column_stack([gcc, pcts]),
                  header="G p50 p90 p95 p99 (mas), |b|>30, parallax>2.5 mas", fmt="%.5f")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    for j, p in enumerate([50, 90, 95, 99]):
        ax[0].semilogy(gcc, pcts[:, j], label=f"{p}th percentile")
    ax[0].set_xlabel("G")
    ax[0].set_ylabel(r"$\sigma_\varpi$ (mas)")
    ax[0].legend(frameon=False)
    ax[0].set_title(r"DR4 parallax uncertainty, $|b|>30^\circ$")
    # RV fraction in the CMD of nearby stars
    loc = (plx > 4) & (plx / pe > 10)
    MG = G[loc] + 5 * numpy.log10(plx[loc] / 100.0)
    H, xe, ye = numpy.histogram2d(bprp[loc], MG, bins=[numpy.arange(-0.2, 4.01, 0.05), numpy.arange(-3, 16.01, 0.1)])
    Hr, _, _ = numpy.histogram2d(bprp[loc][hasrv[loc]], MG[hasrv[loc]], bins=[xe, ye])
    with numpy.errstate(invalid="ignore"):
        fr = Hr / H
    fr[H < 5] = numpy.nan
    im = ax[1].imshow(fr.T, origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto", cmap="viridis",
                      vmin=0, vmax=1)
    ax[1].invert_yaxis()
    plt.colorbar(im, ax=ax[1]).set_label("fraction with DR4 RV")
    ax[1].set_xlabel(r"$G_\mathrm{BP}-G_\mathrm{RP}$")
    ax[1].set_ylabel(r"$M_G$")
    ax[1].set_title("stars within 250 pc")
    fig.savefig(os.path.join(config.FIGDIR, "completeness_plx_rv.png"))
    plt.close(fig)
    json.dump(res, open(os.path.join(config.RESDIR, "completeness_summary.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
