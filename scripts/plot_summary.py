"""Summary figure (cf. BB19 Fig. 7): number-count asymmetry and mean vertical
velocity vs height, Gaia DR4 vs DR2."""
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
    cb = json.load(open(os.path.join(config.RESDIR, "counts_baseline.json")))
    A4 = cb["DR4 baseline"]["comb"]["A_final"]
    Ar = cb["BB19 replication (DR4 data, DR2 choices)"]["comb"]["A_final"]
    dr2A = numpy.loadtxt(os.path.join(config.REPO, "reference", "bb19", "Asym_bin.txt"))
    dr2v = numpy.loadtxt(os.path.join(config.REPO, "reference", "bb19", "bin_vel.txt"))
    var = {v["name"]: v for v in json.load(open(os.path.join(config.RESDIR, "vz_variants_dr4.json")))}
    b = var["baseline (median)"]
    fig, ax = plt.subplots(3, 1, figsize=(8, 11), sharex=True)
    ax[0].errorbar(dr2A[0], dr2A[1], dr2A[2], fmt="s", color="0.6", ms=4, label="Gaia DR2 (BB19)")
    ax[0].errorbar(numpy.array(Ar["zmid"]) + 0.005, Ar["A_med"], Ar["A_med_err"], fmt="o-", color="C0", ms=4,
                   label="DR4, BB19 selection (G<17)")
    ax[0].errorbar(numpy.array(A4["zmid"]) + 0.01, A4["A_med"], A4["A_med_err"], fmt="o-", color="C3", ms=4,
                   label="DR4 baseline")
    ax[0].set_ylabel(r"number-count asymmetry $A(z)$")
    ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_ylim(-0.15, 0.12)
    zc = numpy.array(b["z"])
    vz, err = numpy.array(b["vz"]), numpy.array(b["err"])
    pos = zc > 0
    ax[1].errorbar(zc[pos], vz[pos], err[pos], fmt="^-", color="C3", ms=4, label=r"DR4, $z>0$ (north)")
    ax[1].errorbar(-zc[~pos], vz[~pos], err[~pos], fmt="v-", color="C0", ms=4, label=r"DR4, $z<0$ (south), vs $|z|$")
    zz = dr2v[0] + 0.0208
    ax[1].errorbar(numpy.fabs(zz[zz > 0]), dr2v[1][zz > 0], dr2v[2][zz > 0], fmt="^", color="0.5", ms=3, mfc="none",
                   label="DR2 north")
    ax[1].errorbar(numpy.fabs(zz[zz < 0]), dr2v[1][zz < 0], dr2v[2][zz < 0], fmt="v", color="0.5", ms=3, label="DR2 south")
    ax[1].set_ylabel(r"median $v_z$ (km/s)")
    ax[1].set_ylim(-3.5, 2)
    ax[1].legend(frameon=False, fontsize=8, ncol=2)
    zp = numpy.array(b["zp"])
    ax[2].fill_between(zp, numpy.array(b["bend"]) - numpy.array(b["eb"]), numpy.array(b["bend"]) + numpy.array(b["eb"]),
                       color="C2", alpha=0.4)
    ax[2].plot(zp, b["bend"], "C2-", label=r"bending $[v_z(z)+v_z(-z)]/2$")
    ax[2].fill_between(zp, numpy.array(b["breath"]) - numpy.array(b["eb"]), numpy.array(b["breath"]) + numpy.array(b["eb"]),
                       color="C4", alpha=0.4)
    ax[2].plot(zp, b["breath"], "C4-", label=r"breathing $[v_z(z)-v_z(-z)]/2$")
    ax[2].set_ylabel("km/s")
    ax[2].set_ylim(-3, 2)
    ax[2].legend(frameon=False, fontsize=8)
    ax[2].set_xlabel(r"$|z|$ (kpc)")
    ax[2].set_xlim(0, 1.5)
    for a in ax:
        a.axhline(0, color="k", lw=0.5)
        for zline in [0.3, 0.55, 0.85]:
            a.axvline(zline, color="0.8", lw=0.6, ls=":")
    fig.suptitle("Solar cylinder (R<250 pc): Gaia DR4 vertical waves in density and velocity")
    fig.savefig(os.path.join(config.FIGDIR, "summary.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
