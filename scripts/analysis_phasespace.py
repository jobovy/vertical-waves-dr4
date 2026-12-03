"""Extensions with the Gaia DR4 RV sample: the full (z, v_z) phase-space plane
in the solar neighbourhood and its variation with Galactocentric radius and
azimuth, and the radial/azimuthal dependence of the mean vertical velocity
(bending and breathing) vs height.
"""
import json
import os
import sys

import matplotlib
import numpy
from scipy.ndimage import gaussian_filter

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config, plotting, samples, stats  # noqa: E402

ZSUN = float(os.environ.get("VWAVES_ZSUN", 0.0208))
ZB = numpy.linspace(-1.2, 1.2, 121)
VB = numpy.linspace(-60, 60, 121)


NU = 60.0  # km/s/kpc: aspect ratio of the phase-space ellipses (scaled radius r = sqrt(z^2 + (vz/NU)^2))
_zc, _vc = numpy.meshgrid(0.5 * (ZB[1:] + ZB[:-1]), 0.5 * (VB[1:] + VB[:-1]), indexing="ij")
RPIX = numpy.sqrt(_zc ** 2 + (_vc / NU) ** 2)


def ring_average(img, w, dr=0.02):
    """Weighted average of img over rings of constant scaled radius
    (the phase-mixed, axisymmetric part), interpolated back to the grid."""
    redges = numpy.arange(0, RPIX.max() + dr, dr)
    ri = numpy.digitize(RPIX.ravel(), redges) - 1
    ok = numpy.isfinite(img.ravel()) & (w.ravel() > 0)
    num = numpy.bincount(ri[ok], weights=(img.ravel() * w.ravel())[ok], minlength=len(redges))
    den = numpy.bincount(ri[ok], weights=w.ravel()[ok], minlength=len(redges))
    with numpy.errstate(invalid="ignore", divide="ignore"):
        prof = num / den
    rc = 0.5 * (redges[1:] + redges[:-1])
    good = numpy.isfinite(prof[:-1])
    return numpy.interp(RPIX, rc[good], prof[:-1][good])


def phase_maps(z, vz, vR, vT, smooth=None):
    """Counts, density contrast and mean vR, vphi residuals with respect to
    the ring (phase-mixed) averages in the (z, vz) plane."""
    N, _, _ = numpy.histogram2d(z, vz, bins=[ZB, VB])
    sR, _, _ = numpy.histogram2d(z, vz, bins=[ZB, VB], weights=vR)
    sT, _, _ = numpy.histogram2d(z, vz, bins=[ZB, VB], weights=vT)
    with numpy.errstate(invalid="ignore", divide="ignore"):
        mR, mT = sR / N, sT / N
        mR[N == 0] = numpy.nan
        mT[N == 0] = numpy.nan
        contrast = N / ring_average(N.astype(float), numpy.ones_like(N)) - 1.0
    mT = mT - ring_average(mT, N)
    mR = mR - ring_average(mR, N)
    mR[N < 10] = numpy.nan
    mT[N < 10] = numpy.nan
    contrast[N < 10] = numpy.nan
    return N, contrast, mR, mT


def show(ax, img, vmin, vmax, cmap="RdBu_r"):
    return ax.imshow(img.T, origin="lower", extent=[ZB[0], ZB[-1], VB[0], VB[-1]], aspect="auto", vmin=vmin,
                     vmax=vmax, cmap=cmap, interpolation="nearest")


def main():
    plotting.setup()
    d = samples.load_rv()
    dist = 1.0 / d["plx"]
    z = d["Z"] + ZSUN
    good = (dist < 3.0) & (numpy.fabs(z) < 1.5) & (numpy.fabs(d["vz"]) < 150) & (d["rv_err"] < 10)
    print("RV stars used (d<3 kpc):", good.sum())
    R, phi, vz, vR, vT = d["R"], numpy.degrees(d["phi"]), d["vz"], d["vR"], d["vT"]
    res = {"n_used": int(good.sum())}

    # ---------------------------------------------------------------- local phase spiral
    loc = good & (numpy.sqrt(d["X"] ** 2 + d["Y"] ** 2) < 0.5)
    N, con, mR, mT = phase_maps(z[loc], vz[loc], vR[loc], vT[loc])
    fig, ax = plt.subplots(1, 4, figsize=(19, 4.4), sharey=True)
    ax[0].imshow(numpy.log10(N.T + 1), origin="lower", extent=[ZB[0], ZB[-1], VB[0], VB[-1]], aspect="auto",
                 cmap="gray_r")
    ax[0].set_title(f"log N  (N={loc.sum():,})")
    im = show(ax[1], con, -0.15, 0.15)
    plt.colorbar(im, ax=ax[1]).set_label("N / ring average - 1")
    im = show(ax[2], mT, -3, 3)
    plt.colorbar(im, ax=ax[2]).set_label(r"$\langle v_\phi\rangle - $ ring average (km/s)")
    im = show(ax[3], mR, -4, 4)
    plt.colorbar(im, ax=ax[3]).set_label(r"$\langle v_R\rangle - $ ring average (km/s)")
    for a in ax:
        a.set_xlabel(r"$z$ (kpc)")
    ax[0].set_ylabel(r"$v_z$ (km/s)")
    fig.suptitle("Gaia DR4: vertical phase space within 500 pc of the Sun (in the plane)")
    fig.savefig(os.path.join(config.FIGDIR, "phasespiral_local.png"))
    plt.close(fig)

    # ---------------------------------------------------------------- spiral vs R and phi
    Rc = numpy.array([6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5])
    phc = numpy.array([-20, -15, -10, -5, 0, 5, 10, 15, 20])
    for name, centers, var, width, other, owidth in [("R", Rc, R, 0.25, numpy.fabs(phi), 5.0),
                                                     ("phi", phc, phi, 2.5, numpy.fabs(R - config.R0), 0.25)]:
        fig, ax = plt.subplots(2, len(centers), figsize=(2.4 * len(centers), 5.4), sharex=True, sharey=True)
        for i, c in enumerate(centers):
            s = good & (numpy.fabs(var - c) < width) & (other < owidth)
            if s.sum() < 5000:
                ax[0, i].set_axis_off(); ax[1, i].set_axis_off()
                continue
            N, con, mR, mT = phase_maps(z[s], vz[s], vR[s], vT[s])
            show(ax[0, i], mT, -3, 3)
            show(ax[1, i], con, -0.15, 0.15)
            # spiral amplitude: noise-subtracted rms of the <vphi> residual and of the density contrast
            # within 0.15 < r < 0.7 (r = sqrt(z^2 + (vz/NU)^2), kpc)
            ann = (RPIX > 0.15) & (RPIX < 0.7) & (N >= 10)
            sT2, _, _ = numpy.histogram2d(z[s], vz[s], bins=[ZB, VB], weights=vT[s] ** 2)
            with numpy.errstate(invalid="ignore", divide="ignore"):
                varT = (sT2 / N - (mT + ring_average(numpy.where(N > 0, numpy.histogram2d(z[s], vz[s], bins=[ZB, VB], weights=vT[s])[0] / N, numpy.nan), N)) ** 2) / N
            ampT = numpy.sqrt(max(numpy.nanmean(mT[ann] ** 2) - numpy.nanmean(varT[ann]), 0.0))
            ampN = numpy.sqrt(max(numpy.nanmean(con[ann] ** 2) - numpy.nanmean(1.0 / N[ann]), 0.0))
            res.setdefault(f"spiral_amp_vs_{name}", []).append(dict(center=float(c), n=int(s.sum()), amp_vphi=float(ampT),
                                                                     amp_density=float(ampN)))
            lab = f"R={c:.1f} kpc" if name == "R" else f"$\\phi$={c:+d}$^\\circ$"
            ax[0, i].set_title(f"{lab}\nN={s.sum():,}", fontsize=9)
            ax[1, i].set_xlabel(r"$z$ (kpc)")
        ax[0, 0].set_ylabel(r"$v_z$ (km/s)" + "\n" + r"colour: $\langle v_\phi\rangle$")
        ax[1, 0].set_ylabel(r"$v_z$ (km/s)" + "\n" + "colour: density contrast")
        ax[0, 0].set_xlim(-1.0, 1.0)
        ax[0, 0].set_ylim(-50, 50)
        fig.suptitle("Gaia DR4 phase spiral vs " + ("Galactocentric radius ($|\\phi|<5^\\circ$)" if name == "R"
                                                   else "azimuth ($|R-R_0|<0.25$ kpc; $\\phi>0$ ahead of the Sun)"))
        fig.savefig(os.path.join(config.FIGDIR, f"phasespiral_vs_{name}.png"))
        plt.close(fig)

    # ---------------------------------------------------------------- mean vz(z) vs R and phi
    zedges = numpy.round(numpy.arange(-1.2, 1.2001, 0.05), 3)
    Redges = numpy.arange(6.0, 11.01, 0.25)
    phedges = numpy.arange(-25, 25.01, 2.5)
    out = {}
    for name, var, edges, other, owidth in [("R", R, Redges, numpy.fabs(phi), 5.0),
                                            ("phi", phi, phedges, numpy.fabs(R - config.R0), 0.25)]:
        img = numpy.full((len(edges) - 1, len(zedges) - 1), numpy.nan)
        err = numpy.full_like(img, numpy.nan)
        for i in range(len(edges) - 1):
            s = good & (var >= edges[i]) & (var < edges[i + 1]) & (other < owidth)
            zc, mm, ee, nn = stats.binned_median(z[s], vz[s], zedges, nmin=200, nboot=100)
            img[i], err[i] = mm, ee
        out[name] = dict(edges=edges.tolist(), zedges=zedges.tolist(), vz=numpy.where(numpy.isfinite(img), img, None).tolist(),
                         err=numpy.where(numpy.isfinite(err), err, None).tolist())
        # bending (even) and breathing (odd) parts
        nz = len(zedges) - 1
        bend = 0.5 * (img[:, nz // 2:] + img[:, :nz // 2][:, ::-1])
        breath = 0.5 * (img[:, nz // 2:] - img[:, :nz // 2][:, ::-1])
        fig, ax = plt.subplots(1, 3, figsize=(18, 4.6))
        fig.subplots_adjust(wspace=0.35)
        ext = [zedges[0], zedges[-1], edges[0], edges[-1]]
        im = ax[0].imshow(img, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-5, vmax=5)
        plt.colorbar(im, ax=ax[0]).set_label(r"median $v_z$ (km/s)")
        ax[0].set_xlabel(r"$z$ (kpc)")
        ext2 = [0, zedges[-1], edges[0], edges[-1]]
        im = ax[1].imshow(bend, origin="lower", extent=ext2, aspect="auto", cmap="RdBu_r", vmin=-5, vmax=5)
        plt.colorbar(im, ax=ax[1]).set_label("bending (km/s)")
        im = ax[2].imshow(breath, origin="lower", extent=ext2, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3)
        plt.colorbar(im, ax=ax[2]).set_label("breathing (km/s)")
        for a in ax[1:]:
            a.set_xlabel(r"$|z|$ (kpc)")
        lab = r"$R$ (kpc)" if name == "R" else r"$\phi$ (deg)"
        for a in ax:
            a.set_ylabel(lab)
            if name == "R":
                a.axhline(config.R0, color="k", ls=":", lw=0.8)
            else:
                a.axhline(0, color="k", ls=":", lw=0.8)
        fig.suptitle("Gaia DR4 median vertical velocity vs height and " +
                     ("Galactocentric radius ($|\\phi|<5^\\circ$)" if name == "R" else "azimuth ($|R-R_0|<0.25$ kpc)"))
        fig.savefig(os.path.join(config.FIGDIR, f"vz_z_vs_{name}.png"))
        plt.close(fig)

    # ---------------------------------------------------------------- face-on map of the bending velocity
    Xg = numpy.arange(-3.0, 3.001, 0.2)
    sel = good & (numpy.fabs(z) < 0.4)
    H, _, _ = numpy.histogram2d(d["X"][sel], d["Y"][sel], bins=[Xg, Xg])
    from scipy.stats import binned_statistic_2d

    med = binned_statistic_2d(d["X"][sel], d["Y"][sel], vz[sel], statistic="median", bins=[Xg, Xg]).statistic
    med[H < 100] = numpy.nan
    # breathing: <vz>(0<z<0.6) - <vz>(-0.6<z<0)
    s1 = good & (z > 0.1) & (z < 0.6)
    s2 = good & (z < -0.1) & (z > -0.6)
    m1 = binned_statistic_2d(d["X"][s1], d["Y"][s1], vz[s1], statistic="median", bins=[Xg, Xg]).statistic
    m2 = binned_statistic_2d(d["X"][s2], d["Y"][s2], vz[s2], statistic="median", bins=[Xg, Xg]).statistic
    n1, _, _ = numpy.histogram2d(d["X"][s1], d["Y"][s1], bins=[Xg, Xg])
    n2, _, _ = numpy.histogram2d(d["X"][s2], d["Y"][s2], bins=[Xg, Xg])
    br = 0.5 * (m1 - m2)
    br[(n1 < 100) | (n2 < 100)] = numpy.nan
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    for a, img, lab, v in [(ax[0], med, r"median $v_z$, $|z|<0.4$ kpc", 3), (ax[1], br, r"breathing $[v_z(0.1<z<0.6)-v_z(-0.6<z<-0.1)]/2$", 2)]:
        im = a.imshow(img.T, origin="lower", extent=[Xg[0], Xg[-1], Xg[0], Xg[-1]], cmap="RdBu_r", vmin=-v, vmax=v)
        plt.colorbar(im, ax=a).set_label("km/s")
        a.set_xlabel(r"$X$ (kpc; towards GC)")
        a.set_ylabel(r"$Y$ (kpc; towards rotation)")
        a.set_title(lab)
        a.plot(0, 0, "k*", ms=10)
    fig.suptitle("Gaia DR4 RV sample: face-on maps of the vertical velocity")
    fig.savefig(os.path.join(config.FIGDIR, "vz_faceon.png"))
    plt.close(fig)
    json.dump(out, open(os.path.join(config.RESDIR, "vz_z_vs_R_phi.json"), "w"))
    json.dump(res, open(os.path.join(config.RESDIR, "phasespace_summary.json"), "w"))


if __name__ == "__main__":
    main()
