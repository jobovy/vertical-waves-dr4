"""Figures for the off-centre cylinders (results/counts_patches.json)."""
import json
import os
import sys

import matplotlib
import numpy

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config, plotting  # noqa: E402


def main():
    plotting.setup()
    P = json.load(open(os.path.join(config.RESDIR, "counts_patches.json")))
    zref = json.load(open(os.path.join(config.RESDIR, "counts_baseline.json")))["DR4 baseline"]["comb"]["zsun_asym_median"]
    X = numpy.array([p["X0"] for p in P])
    Y = numpy.array([p["Y0"] for p in P])
    zs = numpy.array([p["comb"]["zsun_median"] for p in P]) * 1000
    ze = numpy.array([p["comb"]["zsun_median_err"] for p in P]) * 1000
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.2))
    fig.subplots_adjust(wspace=0.38)
    # mid-plane height relative to the solar-cylinder mid-plane: Z_mid = -zsun_patch; relative = zref - zsun_patch
    dz = zref * 1000 - zs
    sc = ax[0].scatter(X, Y, c=dz, s=420, marker="s", cmap="RdBu_r", vmin=-15, vmax=15)
    for x, y, v, e in zip(X, Y, dz, ze):
        ax[0].text(x, y, f"{v:+.0f}", ha="center", va="center", fontsize=7)
    plt.colorbar(sc, ax=ax[0]).set_label(r"$z_{\odot,\mathrm{ref}} - z_{\odot,\mathrm{local}}$ (pc)")
    ax[0].set_xlabel("X (kpc; towards GC)")
    ax[0].set_ylabel("Y (kpc; towards rotation)")
    ax[0].set_aspect("equal")
    ax[0].set_title("local number-count mid-plane height\nrel. to solar cylinder (shape fixed; |b|>15 deg)")
    # A(z) vs X along Y=0 and vs Y along X=0
    for k, (sel, lab, key) in enumerate([(numpy.fabs(Y) < 1e-6, "X", X), (numpy.fabs(X) < 1e-6, "Y", Y)]):
        ii = numpy.where(sel)[0]
        ii = ii[numpy.argsort(key[ii])]
        cm = plt.cm.coolwarm
        for j in ii:
            A = P[j]["comb"]["A_ref"]
            z, a, e = (numpy.array(A[q], dtype=float) for q in ["zmid", "A_wmean", "A_wmean_err"])
            ok = numpy.isfinite(a) & (e < 0.03)
            c = cm((key[j] + 1.0) / 2.0)
            ax[k + 1].plot(z[ok], a[ok], "o-", ms=3, color=c, label=f"{lab}={key[j]:+.2f}")
        ax[k + 1].axhline(0, color="k", lw=0.5)
        ax[k + 1].set_xlim(0, 1.3)
        ax[k + 1].set_ylim(-0.25, 0.25)
        ax[k + 1].set_xlabel(r"$|z|$ (kpc)")
        ax[k + 1].set_ylabel(r"$A(z)$ (about solar-cylinder mid-plane)")
        ax[k + 1].legend(frameon=False, fontsize=7, ncol=2)
        ax[k + 1].set_title(f"cylinders along {lab} ({'radial' if lab == 'X' else 'azimuthal'} direction)")
    fig.savefig(os.path.join(config.FIGDIR, "patches.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
