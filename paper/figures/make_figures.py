"""Figures of the paper, from the numbers stored in ../../results/ and the BB19
Gaia DR2 results in ../../reference/bb19/.

    python paper/figures/make_figures.py [names]

Writes paper/figures/<name>.pdf and audits every legend and in-axes text for
overlaps with the data and with the frame.
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
RES = os.path.join(REPO, "results")
REF = os.path.join(REPO, "reference", "bb19")
sys.path.insert(0, HERE)
import figstyle as S  # noqa: E402

ZSUN_DR2 = 0.0208
VEL = "zsun18.4/"  # velocity results computed with the DR4 z_sun (scripts/paper_velocity.py)


def _json(name):
    with open(os.path.join(RES, name)) as f:
        return json.load(f)


def _counts():
    C = _json("counts_baseline.json")
    return C["DR4 baseline"], C["BB19 replication (DR4 data, DR2 choices)"]


def _arr(x):
    return numpy.array([numpy.nan if v is None else v for v in x], dtype=float)


def _save(fig, name):
    n = S.audit(fig, name)
    fig.savefig(os.path.join(HERE, name + ".pdf"))
    plt.close(fig)
    print(f"{name}: {'ok' if n == 0 else str(n) + ' audit issue(s)'}")


# ---------------------------------------------------------------------------
def cmd():
    D = numpy.load(os.path.join(RES, "paper_data.npz"))
    base, _ = _counts()
    fig = plt.figure(figsize=(S.ONE_COLUMN, 4.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.2, 1], hspace=0.06, left=0.17, right=0.97, top=0.98, bottom=0.1)
    ax = fig.add_subplot(gs[0])
    H = D["cmd_H"].T
    ax.pcolormesh(D["cmd_x"], D["cmd_y"], numpy.where(H > 0, H, numpy.nan), cmap="Greys",
                  norm=LogNorm(vmin=1, vmax=H.max()), rasterized=True)
    for b in base["res"]["bins"]:
        x0, (m0, m1) = b["bprp"], b["mg"]
        ax.plot([x0, x0 + 0.1, x0 + 0.1, x0, x0], [m0, m0, m1, m1, m0], color=S.VERMILLION, lw=0.8)
    ax.set_xlim(0.5, 2.6)
    ax.set_ylim(13.0, -0.5)
    ax.set_ylabel(r"$M_G$ (mag)")
    ax.tick_params(labelbottom=False)
    ax2 = fig.add_subplot(gs[1], sharex=ax)
    br = numpy.array([b["bprp"] for b in base["res"]["bins"]])
    ax2.bar(br, numpy.array([b["n"] for b in base["res"]["bins"]]) / 1e5, width=0.1, align="edge",
            color="0.6", edgecolor="0.3", lw=0.5)
    ax2.set_ylabel(r"$N\ (10^5)$")
    ax2.set_ylim(0, 2.3)
    ax2.set_xlabel(r"$(G_\mathrm{BP}-G_\mathrm{RP})_0$ (mag)")
    _save(fig, "cmd")


def completeness():
    D = numpy.load(os.path.join(RES, "paper_data.npz"))
    base, bb19 = _counts()
    gb = D["G_edges"]
    gc = 0.5 * (gb[1:] + gb[:-1])
    fig, axs = plt.subplots(2, 1, figsize=(S.ONE_COLUMN, 5.0), gridspec_kw=dict(hspace=0.33),
                            constrained_layout=False)
    fig.subplots_adjust(left=0.17, right=0.97, top=0.98, bottom=0.09)
    ax = axs[0]
    for side, col, lab in [("north", S.BLUE, r"$b>30^\circ$"), ("south", S.VERMILLION, r"$b<-30^\circ$")]:
        # 0.25 mag bins
        k = 5
        tot = D[f"Nall_{side}"].reshape(-1, k).sum(1)
        g = gc.reshape(-1, k).mean(1)
        for q, ls, lq in [("plx", "-", "parallax"), ("bprp", "--", r"$G_\mathrm{BP}-G_\mathrm{RP}$")]:
            f = D[f"N{q}_{side}"].reshape(-1, k).sum(1) / numpy.maximum(tot, 1)
            ax.plot(g, f, color=col, ls=ls)
    ax.axvspan(7.0, 18.5, color="0.9", zorder=0)
    ax.set_xlim(5.0, 20.5)
    ax.set_ylim(0.78, 1.02)
    ax.set_xlabel(r"$G$ (mag)")
    ax.set_ylabel("fraction of sources")
    h = [ax.plot([], [], color=S.BLUE)[0], ax.plot([], [], color=S.VERMILLION)[0],
         ax.plot([], [], color="0.3", ls="-")[0], ax.plot([], [], color="0.3", ls="--")[0]]
    ax.legend(h, [r"$b>30^\circ$", r"$b<-30^\circ$", "with parallax", r"with $G_\mathrm{BP}-G_\mathrm{RP}$"],
              loc="lower left", bbox_to_anchor=(0.1, 0.0), ncol=2, fontsize=9, handlelength=1.6,
              columnspacing=1.0, borderaxespad=0.2)
    ax = axs[1]
    for res, col, dx, lab in [(bb19, S.DR4BB19, -0.022, r"BB19 selection ($G<17$, $\varpi/\sigma_\varpi>5$)"),
                              (base, S.DR4, 0.022, r"this work ($G<18.5$, $\varpi/\sigma_\varpi>10$)")]:
        b = res["res"]["bins"]
        x = numpy.array([q["bprp"] for q in b]) + 0.05 + dx
        lo = numpy.array([q["zmin"] for q in b])
        hi = numpy.array([q["zmax"] for q in b])
        ax.vlines(x, lo, hi, color=col, lw=2.2, label=lab)
    ax.set_yscale("log")
    ax.set_ylim(3e-3, 40.0)
    ax.set_xlim(0.65, 2.35)
    ax.set_xlabel(r"$(G_\mathrm{BP}-G_\mathrm{RP})_0$ (mag)")
    ax.set_ylabel(r"complete $|z|$ range (kpc)")
    ax.legend(loc="upper right", fontsize=9, handlelength=1.0, borderaxespad=0.2)
    _save(fig, "completeness")


def counts():
    D = numpy.load(os.path.join(RES, "paper_data.npz"))
    base, _ = _counts()
    bins = base["res"]["bins"]
    zs = base["comb"]["zsun_median"]
    nb = len(bins)
    half = (nb + 1) // 2
    fig = plt.figure(figsize=(S.TWO_COLUMN, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[3, 1], hspace=0.05, wspace=0.08, left=0.085, right=0.985,
                          top=0.99, bottom=0.075)
    cm = plt.cm.plasma
    axt = [fig.add_subplot(gs[0, k]) for k in range(2)]
    axb = [fig.add_subplot(gs[1, k], sharex=axt[k]) for k in range(2)]
    for j, b in enumerate(bins):
        k = 0 if j < half else 1
        jj = j if k == 0 else j - half
        Z, N, mod = D[f"counts{j}_Z"], D[f"counts{j}_N"], D[f"counts{j}_model"]
        z = Z + zs
        sc = 10.0 ** (0.8 * jj) / mod.max()
        col = cm(0.85 * (b["bprp"] - 0.7) / 1.6)
        axt[k].plot(z, N * sc, "o", ms=1.6, color=col, mew=0)
        axt[k].plot(z, mod * sc, "-", color="k", lw=0.6)
        axt[k].text(z.max() + 0.04, mod[-1] * sc, f"{b['bprp']:.1f}", color=col, fontsize=9, va="center",
                    ha="left")
        axb[k].plot(z, (N - mod) / mod, "o", ms=1.3, color=col, mew=0)
    for k in range(2):
        axt[k].set_yscale("log")
        axt[k].set_yticks([])
        axt[k].minorticks_off()
        axt[k].tick_params(labelbottom=False, left=False, right=False)
        axb[k].set_ylim(-0.22, 0.22)
        axb[k].axhline(0.0, color="k", lw=0.6)
        axb[k].set_xlabel(r"$z = Z + z_\odot$ (kpc)")
        axt[k].set_xlim(-1.35, 1.48)
    axt[0].set_ylabel(r"$N(z)$, offset by color bin")
    axb[0].set_ylabel("fractional residual")
    axb[1].tick_params(labelleft=False)
    _save(fig, "counts")


def zsun():
    base, bb19 = _counts()
    fig, ax = plt.subplots(figsize=(S.ONE_COLUMN, 2.9))
    fig.subplots_adjust(left=0.16, right=0.97, top=0.97, bottom=0.16)
    ax.axhspan(20.8 - 0.3, 20.8 + 0.3, color="0.85", zorder=0)
    for res, col, mk, dx, lab in [(bb19, S.DR4BB19, "s", -0.015, "BB19 selection"),
                                  (base, S.DR4, "o", 0.015, "this work")]:
        b = res["res"]["bins"]
        x = numpy.array([q["bprp"] for q in b]) + 0.05 + dx
        z0 = 1e3 * numpy.array([q["zsun"] for q in b])
        e0 = 1e3 * numpy.array([q["zsun_err"] for q in b])
        z1 = 1e3 * numpy.array([q["zsun_asym"] for q in b])
        ax.errorbar(x, z0, e0, fmt=mk, mfc="white", color=col, ms=4, lw=0.8)
        ax.plot(x, z1, mk, color=col, ms=4)
    ax.axhline(1e3 * base["comb"]["zsun_asym_median"], color=S.DR4, lw=0.8, ls="--")
    ax.set_xlim(0.65, 2.35)
    ax.set_ylim(5.0, 26.5)
    ax.set_xlabel(r"$(G_\mathrm{BP}-G_\mathrm{RP})_0$ (mag)")
    ax.set_ylabel(r"$z_\odot$ (pc)")
    h = [ax.plot([], [], "s", color=S.DR4BB19, ms=4)[0], ax.plot([], [], "o", color=S.DR4, ms=4)[0],
         ax.plot([], [], "o", color="0.4", mfc="white", ms=4)[0], ax.plot([], [], "o", color="0.4", ms=4)[0]]
    ax.legend(h, ["BB19 selection", "this work", r"sech$^2$ fit", r"incl. $A(z)$"], loc="lower left", ncol=2,
              fontsize=9, handlelength=1.0, columnspacing=0.8, borderaxespad=0.2)
    _save(fig, "zsun")


def asym():
    base, bb19 = _counts()
    dr2 = numpy.loadtxt(os.path.join(REF, "Asym_bin.txt"))
    fig, ax = plt.subplots(figsize=(S.TWO_COLUMN, 2.9))
    fig.subplots_adjust(left=0.1, right=0.985, top=0.97, bottom=0.16)
    cm = plt.cm.plasma
    for b in base["res"]["bins"]:
        A = b["A"]
        z, a = _arr(A["z"]), _arr(A["A"])
        ax.plot(z, a, "o", ms=1.5, mew=0, color=cm(0.85 * (b["bprp"] - 0.7) / 1.6), alpha=0.6, zorder=1)
    ax.errorbar(dr2[0], dr2[1], dr2[2], fmt="s", color=S.DR2, ms=4, lw=1.0, zorder=3, label="Gaia DR2 (BB19)")
    for res, col, mk, dx, lab in [(bb19, S.DR4BB19, "^", 0.006, "Gaia DR4, BB19 selection"),
                                  (base, S.DR4, "o", 0.012, "Gaia DR4, this work")]:
        A = res["comb"]["A_final"]
        z, a, e = _arr(A["zmid"]), _arr(A["A_med"]), _arr(A["A_med_err"])
        ok = numpy.isfinite(a) & numpy.isfinite(e) & (e < 0.05)
        ax.errorbar(z[ok] + dx, a[ok], e[ok], fmt=mk + "-", color=col, ms=4, lw=1.0, zorder=4, label=lab)
    ax.axhline(0.0, color="k", lw=0.6, zorder=2)
    ax.set_xlim(0.0, 2.05)
    ax.set_ylim(-0.21, 0.16)
    ax.set_xlabel(r"$|z|$ (kpc)")
    ax.set_ylabel(r"$A(z)$")
    ax.legend(loc="lower right", ncol=3, handlelength=1.4, columnspacing=1.0, borderaxespad=0.2)
    _save(fig, "asym")


def _dr2_vel():
    v = numpy.loadtxt(os.path.join(REF, "bin_vel.txt"))
    return v[0] + ZSUN_DR2, v[1], v[2]


def _fold(z, vz, err, zp):
    """Bending and breathing on the |z| grid zp, from a median v_z(z) given at signed z."""
    n = numpy.interp(zp, z[z > 0], vz[z > 0], left=numpy.nan, right=numpy.nan)
    s = numpy.interp(zp, -z[z < 0][::-1], vz[z < 0][::-1], left=numpy.nan, right=numpy.nan)
    en = numpy.interp(zp, z[z > 0], err[z > 0], left=numpy.nan, right=numpy.nan)
    es = numpy.interp(zp, -z[z < 0][::-1], err[z < 0][::-1], left=numpy.nan, right=numpy.nan)
    return 0.5 * (n + s), 0.5 * (n - s), 0.5 * numpy.hypot(en, es)


def velocity():
    V = {v["name"]: v for v in _json(VEL + "vz_variants_dr4.json")}
    b = V["baseline (median)"]
    z, vz, err = _arr(b["z"]), _arr(b["vz"]), _arr(b["err"])
    zd, vd, ed = _dr2_vel()
    fig, axs = plt.subplots(2, 1, figsize=(S.ONE_COLUMN, 5.2), sharex=True, gridspec_kw=dict(hspace=0.06))
    fig.subplots_adjust(left=0.17, right=0.97, top=0.985, bottom=0.085)
    ax = axs[0]
    for sgn, mk, col, lab in [(1, "^", S.BLACK, "north"), (-1, "v", S.SKY, "south")]:
        m = sgn * zd > 0
        ax.errorbar(numpy.fabs(zd[m]), vd[m], ed[m], fmt=mk, color="0.6", mfc="white", ms=3.5, lw=0.7,
                    label=f"DR2, {lab}")
        m = (sgn * z > 0) & (numpy.fabs(z) < 1.2)
        ax.errorbar(numpy.fabs(z[m]), vz[m], err[m], fmt=mk + "-", color=col, ms=3.5, lw=1.0, label=f"DR4, {lab}")
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_ylim(-5.0, 2.4)
    ax.set_ylabel(r"median $v_z$ (km s$^{-1}$)")
    ax.legend(loc="lower left", ncol=2, fontsize=9, handlelength=1.4, columnspacing=0.8, borderaxespad=0.2)
    ax = axs[1]
    zp = _arr(b["zp"])
    m = zp < 1.2
    for key, col, lab in [("bend", S.GREEN, "bending"), ("breath", S.PURPLE, "breathing")]:
        y, e = _arr(b[key])[m], _arr(b["eb"])[m]
        ax.fill_between(zp[m], y - e, y + e, color=col, alpha=0.3, lw=0)
        ax.plot(zp[m], y, "-", color=col, label=f"DR4, {lab}")
    zq = numpy.arange(0.05, 1.0, 0.1)
    bend2, breath2, e2 = _fold(zd, vd, ed, zq)
    ax.errorbar(zq - 0.008, bend2, e2, fmt="o", color=S.GREEN, mfc="white", ms=3.5, lw=0.7, label="DR2, bending")
    ax.errorbar(zq + 0.008, breath2, e2, fmt="s", color=S.PURPLE, mfc="white", ms=3.5, lw=0.7,
                label="DR2, breathing")
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xlim(0.0, 1.2)
    ax.set_ylim(-3.6, 2.6)
    ax.set_xlabel(r"$|z|$ (kpc)")
    ax.set_ylabel(r"$v_z$ component (km s$^{-1}$)")
    ax.legend(loc="lower right", ncol=2, fontsize=9, handlelength=1.4, columnspacing=0.8, borderaxespad=0.2)
    _save(fig, "velocity")


def spectro():
    V = _json(VEL + "velocity_summary.json")["spec"]
    G = {v["name"]: v for v in _json(VEL + "vz_variants_dr4.json")}["R<500 pc"]
    fig, axs = plt.subplots(2, 1, figsize=(S.ONE_COLUMN, 5.2), gridspec_kw=dict(hspace=0.3))
    fig.subplots_adjust(left=0.17, right=0.97, top=0.985, bottom=0.085)
    ax = axs[0]
    z, vz, e = _arr(G["z"]), _arr(G["vz"]), _arr(G["err"])
    m = numpy.fabs(z) < 0.8
    ax.fill_between(z[m], vz[m] - e[m], vz[m] + e[m], color="0.75", lw=0)
    ax.plot(z[m], vz[m], "-", color="0.35", lw=1.0, label="Gaia DR4 RVs")
    cols = {"APOGEE DR17": S.BLUE, "GALAH DR4": S.ORANGE, "MWM DR19 APOGEE": S.GREEN}
    labs = {"APOGEE DR17": "APOGEE DR17", "GALAH DR4": "GALAH DR4", "MWM DR19 APOGEE": "SDSS-V DR19"}
    for i, (k, s) in enumerate(V.items()):
        z, vz, e = _arr(s["z"]), _arr(s["vz"]), _arr(s["err"])
        m = numpy.fabs(z) < 0.8
        ax.errorbar(z[m] + 0.015 * (i - 1), vz[m], e[m], fmt="o", color=cols[k], ms=3.2, lw=0.8, label=labs[k])
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xlim(-0.8, 0.8)
    ax.set_ylim(-4.0, 2.6)
    ax.set_xlabel(r"$z$ (kpc)")
    ax.set_ylabel(r"median $v_z$ (km s$^{-1}$)")
    ax.legend(loc="upper center", ncol=2, fontsize=9, handlelength=1.2, columnspacing=0.8, borderaxespad=0.2)
    ax = axs[1]
    for i, (k, s) in enumerate(V.items()):
        d = s["dRV_grvs"]
        g, y, e = _arr(d["grvs"]), _arr(d["dRV"]), _arr(d["err"])
        m = numpy.isfinite(y) & (e < 0.15)
        ax.errorbar(g[m] + 0.05 * (i - 1), y[m], e[m], fmt="o-", color=cols[k], ms=3.2, lw=0.9, label=labs[k])
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xlim(4.8, 15.4)
    ax.set_ylim(-0.75, 0.45)
    ax.set_xlabel(r"$G_\mathrm{RVS}$ (mag)")
    ax.set_ylabel(r"$v_r^\mathrm{DR4}-v_r^\mathrm{survey}$ (km s$^{-1}$)")
    ax.legend(loc="lower right", fontsize=9, handlelength=1.2, borderaxespad=0.2)
    _save(fig, "spectro")


ALL = dict(cmd=cmd, completeness=completeness, counts=counts, zsun=zsun, asym=asym, velocity=velocity,
           spectro=spectro)

if __name__ == "__main__":
    S.apply()
    for n in (sys.argv[1:] or ALL):
        ALL[n]()
