"""Mean vertical velocity vs height in the solar cylinder (as in Bennett & Bovy
2019, Sec. 4) with the Gaia DR4 RV sample and ground-based spectroscopic RVs
(APOGEE DR17, GALAH DR4, SDSS-V MWM DR19), the breathing and bending
combinations, robustness tests, and the Gaia-vs-ground RV zero-point check.
"""
import json
import os
import sys

import matplotlib
import numpy

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config, plotting, samples, spec, stats  # noqa: E402

ZSUN = float(os.environ.get("VWAVES_ZSUN", 0.0208))  # updated from the number-count analysis
EDGES_BB19 = numpy.concatenate([numpy.round(numpy.arange(-1.5, -0.5, 0.1), 3), numpy.round(numpy.arange(-0.5, 0.5001, 0.025), 4),
                                numpy.round(numpy.arange(0.6, 1.5001, 0.1), 3)])
EDGES_SYM = numpy.concatenate([-numpy.arange(0.0, 1.5001, 0.05)[::-1], numpy.arange(0.05, 1.5001, 0.05)])


def main():
    plotting.setup()
    d = samples.load_rv()
    Rp = numpy.sqrt(d["X"] ** 2 + d["Y"] ** 2)
    res = {}
    # ---------------------------------------------------------------- Gaia RV, R<250 pc, BB19 binning (heliocentric Z)
    m = Rp < 0.25
    print("Gaia DR4 RV stars in R<250 pc cylinder:", m.sum())
    res["n_cyl250"] = int(m.sum())
    Zc, med, err, cnt = stats.binned_median(d["Z"][m], d["vz"][m], EDGES_BB19)
    numpy.savetxt(os.path.join(config.RESDIR, "vz_cylinder250_dr4.txt"), numpy.array([Zc, med, err, cnt]).T,
                  header="Z_helio(kpc) median_vz(km/s; W+7.25) err N", fmt="%.4f")
    dr2 = numpy.loadtxt(os.path.join(config.REPO, "reference", "bb19", "bin_vel.txt"))
    fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.3]))
    ax[0].errorbar(dr2[0], dr2[1], dr2[2], fmt="o", color="0.6", ms=4, label="Gaia DR2 (BB19)")
    ax[0].errorbar(Zc, med, err, fmt="o-", color="C3", ms=4, label="Gaia DR4")
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set_ylabel(r"median $v_z$ (km/s)")
    ax[0].set_ylim(-4, 3)
    ax[0].legend(frameon=False, loc="lower left")
    ax[0].set_title(r"Gaia RV stars within $R<250$ pc of the Sun ($W_\odot=7.25$ km/s)")
    ax[1].semilogy(Zc, cnt, "C3-", drawstyle="steps-mid")
    ax[1].set_ylabel("N / bin")
    ax[1].set_xlabel(r"heliocentric $Z$ (kpc)")
    ax[1].set_xlim(-1.5, 1.5)
    fig.savefig(os.path.join(config.FIGDIR, "vz_cylinder_dr2_vs_dr4.png"))
    plt.close(fig)
    # agreement with DR2 where bins coincide
    ii = numpy.array([numpy.argmin(numpy.abs(Zc - z)) for z in dr2[0]])
    ok = numpy.abs(Zc[ii] - dr2[0]) < 1e-3
    chi2 = numpy.nansum(((med[ii] - dr2[1]) ** 2 / (err[ii] ** 2 + dr2[2] ** 2))[ok])
    res["dr2_vs_dr4_vz_chi2"] = float(chi2)
    res["dr2_vs_dr4_vz_nbins"] = int(ok.sum())
    res["median_err_ratio_dr2_over_dr4"] = float(numpy.nanmedian(dr2[2][ok] / err[ii][ok]))
    print("DR2 vs DR4 vz chi2", chi2, ok.sum(), res["median_err_ratio_dr2_over_dr4"])

    # ---------------------------------------------------------------- symmetric bins in mid-plane z: bending/breathing
    def bend_breath(zz, vz, edges=EDGES_SYM):
        zc, mm, ee, nn = stats.binned_median(zz, vz, edges)
        pos = zc > 0
        zp = zc[pos]
        neg = numpy.array([numpy.argmin(numpy.abs(zc + z)) for z in zp])
        bend = 0.5 * (mm[pos] + mm[neg])
        breath = 0.5 * (mm[pos] - mm[neg])
        eb = 0.5 * numpy.sqrt(ee[pos] ** 2 + ee[neg] ** 2)
        return zc, mm, ee, nn, zp, bend, breath, eb

    z = d["Z"] + ZSUN
    variants = {}
    base = m
    variants["baseline (median)"] = bend_breath(z[base], d["vz"][base])
    sel = base & (d["plx"] / d["plx_err"] > 10)
    variants["parallax/error>10"] = bend_breath(z[sel], d["vz"][sel])
    sel = base & (d["grvs"] < 12)
    variants["G_RVS<12"] = bend_breath(z[sel], d["vz"][sel])
    sel = base & (d["grvs"] >= 12)
    variants["G_RVS>=12"] = bend_breath(z[sel], d["vz"][sel])
    sel = base & (d["bp_rp"] < 1.0)
    variants["BP-RP<1"] = bend_breath(z[sel], d["vz"][sel])
    sel = base & (d["bp_rp"] >= 1.0)
    variants["BP-RP>=1"] = bend_breath(z[sel], d["vz"][sel])
    m5 = Rp < 0.5
    variants["R<500 pc"] = bend_breath(z[m5], d["vz"][m5])
    out = []
    for k, v in variants.items():
        out.append(dict(name=k, z=v[0].tolist(), vz=v[1].tolist(), err=v[2].tolist(), n=v[3].tolist(),
                        zp=v[4].tolist(), bend=v[5].tolist(), breath=v[6].tolist(), eb=v[7].tolist()))
    json.dump(out, open(os.path.join(config.RESDIR, "vz_variants_dr4.json"), "w"))
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for i, (k, v) in enumerate(variants.items()):
        kw = dict(color="k", lw=2.0, zorder=10) if i == 0 else dict(color=f"C{i}", lw=1.0)
        ax[0].plot(v[0], v[1], "-", label=k, **kw)
        if i == 0:
            ax[0].fill_between(v[0], v[1] - v[2], v[1] + v[2], color="0.7")
        ax[1].plot(v[4], v[5], "-", **kw)
        ax[2].plot(v[4], v[6], "-", **kw)
        if i == 0:
            ax[1].fill_between(v[4], v[5] - v[7], v[5] + v[7], color="0.7")
            ax[2].fill_between(v[4], v[6] - v[7], v[6] + v[7], color="0.7")
    ax[0].set_xlabel(r"$z = Z + z_\odot$ (kpc)")
    ax[0].set_ylabel(r"median $v_z$ (km/s)")
    ax[0].set_ylim(-4, 3)
    ax[0].legend(frameon=False, fontsize=8, loc="lower center", ncol=2)
    ax[1].set_xlabel(r"$|z|$ (kpc)")
    ax[1].set_ylabel(r"bending: $[v_z(z)+v_z(-z)]/2$ (km/s)")
    ax[2].set_xlabel(r"$|z|$ (kpc)")
    ax[2].set_ylabel(r"breathing: $[v_z(z)-v_z(-z)]/2$ (km/s)")
    for a in ax:
        a.axhline(0, color="k", lw=0.5)
    ax[1].set_ylim(-4, 3)
    ax[2].set_ylim(-3, 3)
    fig.suptitle(r"Gaia DR4 RV sample, $R<250$ pc (unless noted); variants of the selection")
    fig.savefig(os.path.join(config.FIGDIR, "vz_bend_breath_variants.png"))
    plt.close(fig)

    # ---------------------------------------------------------------- ground-based RVs with DR4 astrometry
    sid = d["source_id"]
    surveys = [spec.apogee_dr17(), spec.galah_dr4(), spec.mwm_dr19("apogee")]
    fig, ax = plt.subplots(len(surveys) + 1, 1, figsize=(7, 11), sharex=True)
    edges = numpy.round(numpy.arange(-1.0, 1.0001, 0.1), 3)
    zc, mm, ee, nn = stats.binned_median(z[m5], d["vz"][m5], edges)
    ax[0].errorbar(zc, mm, ee, fmt="o-", color="C3", ms=4)
    ax[0].text(0.03, 0.85, f"Gaia DR4 RV (R<500 pc; N={m5.sum():,})", transform=ax[0].transAxes)
    res["spec"] = {}
    fig2, ax2 = plt.subplots(1, 1, figsize=(7, 4.5))
    for i, s in enumerate(surveys):
        common, i1, i2 = numpy.intersect1d(sid, s["source_id"], return_indices=True)
        print(s["survey"], "matched to DR4 RV sample by source_id:", len(common), "of", len(s["source_id"]))
        # vz with the ground-based RV replacing the Gaia RV: only the rv sin(b) term changes
        dv = s["rv"][i2] - d["rv"][i1]
        vz_s = d["vz"][i1] + dv * numpy.sin(numpy.radians(d["b"][i1]))
        sel = Rp[i1] < 0.5
        zc, mm, ee, nn = stats.binned_median(z[i1][sel], vz_s[sel], edges, nmin=30)
        ax[i + 1].errorbar(zc, mm, ee, fmt="o-", color=f"C{i}", ms=4)
        ax[i + 1].text(0.03, 0.85, f"{s['survey']} RVs + DR4 astrometry (R<500 pc; N={sel.sum():,})",
                       transform=ax[i + 1].transAxes)
        res["spec"][s["survey"]] = dict(z=zc.tolist(), vz=mm.tolist(), err=ee.tolist(), n=nn.tolist(),
                                        nmatch=int(len(common)), ncyl=int(sel.sum()))
        # zero point
        gb = numpy.arange(5.0, 16.01, 0.5)
        gc, dm, de, dn = stats.binned_median(d["grvs"][i1], -dv, gb, nmin=50)
        ax2.errorbar(gc, dm, de, fmt="o-", ms=4, label=s["survey"])
        res["spec"][s["survey"]]["dRV_median_all"] = float(numpy.median(-dv))
        res["spec"][s["survey"]]["dRV_grvs"] = dict(grvs=gc.tolist(), dRV=dm.tolist(), err=de.tolist())
    for a in ax:
        a.axhline(0, color="k", lw=0.5)
        a.set_ylim(-4, 3)
        a.set_ylabel(r"median $v_z$ (km/s)")
    ax[-1].set_xlabel(r"$z = Z + z_\odot$ (kpc)")
    ax[-1].set_xlim(-1, 1)
    fig.savefig(os.path.join(config.FIGDIR, "vz_spectroscopic.png"))
    plt.close(fig)
    ax2.axhline(0, color="k", lw=0.5)
    ax2.set_xlabel(r"$G_\mathrm{RVS}$")
    ax2.set_ylabel(r"median RV(Gaia DR4) $-$ RV(survey) (km/s)")
    ax2.set_ylim(-1, 1)
    ax2.legend(frameon=False)
    fig2.savefig(os.path.join(config.FIGDIR, "rv_zeropoint.png"))
    plt.close(fig2)
    json.dump(res, open(os.path.join(config.RESDIR, "velocity_summary.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
