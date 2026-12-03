"""Number-count analysis of Bennett & Bovy (2019; BB19) repeated with Gaia DR4:
main-sequence colour-magnitude bins, two-component sech^2 fits for the solar
offset z_sun in each bin, the north-south number-count asymmetry A(z), the
refit including the asymmetry, and a set of systematic variants. Then the
extension to cylinders centred away from the Sun (radial/azimuthal dependence
of the local mid-plane and of A(z)).

Usage: python analysis_counts.py [baseline|variants|patches|all]
"""
import json
import os
import sys
import time

import matplotlib
import numpy
import pyarrow.parquet as pq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vwaves import config, counts, plotting  # noqa: E402

# combination bins in |z| for A(z) (BB19)
ZA_BINS = numpy.concatenate([numpy.arange(0.0, 0.64, 0.04), numpy.arange(0.66, 0.97, 0.06), numpy.arange(1.04, 1.3, 0.08),
                             numpy.arange(1.4, 2.1, 0.12)])
BPRP_BB19 = numpy.round(numpy.arange(0.7, 2.1001, 0.1), 2)
BPRP_EXT = numpy.round(numpy.arange(0.7, 2.6001, 0.1), 2)
# extinction coefficients A_X / A_0 (approximate, for FGK stars)
KG, KBPRP = 0.86, 0.44
BASE = dict(gmin=7.0, gmax=18.5, poe_min=10.0, ruwe_max=None, ext=True, plx_corr=True, rcyl=0.25, zcap=2.0,
            hd=0.12, nsig=2.0, edges=BPRP_EXT, sig_pct=95, amax=0.15, wplx=True)
BB19REP = dict(gmin=7.0, gmax=17.0, poe_min=5.0, ruwe_max=None, ext=False, plx_corr=False, rcyl=0.25, zcap=2.08,
               hd=0.12, nsig=2.0, edges=BPRP_BB19, sig_pct=None, amax=0.0, wplx=False)


def binw_for(bprp):
    return 0.025 if bprp < 1.25 else 0.02 if bprp < 1.55 else 0.015 if bprp < 1.85 else 0.01


_DATA = {}


def load():
    if not _DATA:
        t0 = time.time()
        cols = ["source_id", "l", "b", "plx", "plx_raw", "plx_err", "G", "bp_rp", "ruwe", "a0_total", "bp_foe", "rp_foe"]
        t = pq.read_table(os.path.join(config.SAMPLEDIR, "dens_sample.parquet"), columns=cols)
        for k in cols:
            _DATA[k] = t[k].to_numpy(zero_copy_only=False)
        del t
        p = numpy.loadtxt(os.path.join(config.RESDIR, "plx_err_percentiles.txt"))
        _DATA["sigtab"] = p
        print("loaded", len(_DATA["G"]), "stars in", round(time.time() - t0), "s", flush=True)
    return _DATA


def sigplx_func(pct):
    p = load()["sigtab"]
    j = {50: 1, 90: 2, 95: 3, 99: 4}[pct]
    ok = numpy.isfinite(p[:, j])
    g, s = p[ok, 0], numpy.log10(p[ok, j])
    # extrapolate linearly in log beyond the table
    slope = (s[-1] - s[-2]) / (g[-1] - g[-2])

    def f(G):
        G = numpy.asarray(G, dtype=float)
        out = numpy.interp(G, g, s)
        hi = G > g[-1]
        return 10 ** numpy.where(hi, s[-1] + (G - g[-1]) * slope, out)
    return f


def prepare(cfg):
    """Derived quantities for a configuration: distances, XYZ, extinction-
    corrected absolute magnitudes and colours."""
    D = load()
    plx = D["plx"] if cfg["plx_corr"] else D["plx_raw"]
    good = numpy.isfinite(plx) & (plx > 0) & numpy.isfinite(D["bp_rp"]) & numpy.isfinite(D["G"]) \
        & (plx / D["plx_err"] > cfg["poe_min"]) & (D["G"] > cfg["gmin"]) & (D["G"] < cfg["gmax"])
    if cfg["ruwe_max"] is not None:
        good &= D["ruwe"] < cfg["ruwe_max"]
    good &= (D["bp_rp"] > 0.5) & (D["bp_rp"] < 3.0)
    idx = numpy.where(good)[0]
    del good
    n = len(idx)
    out = {k: numpy.empty(n, dtype=numpy.float32) for k in ["X", "Y", "Z", "MG", "bprp"]}
    for s in range(0, n, 10_000_000):  # chunks to limit memory
        ii = idx[s:s + 10_000_000]
        p = plx[ii].astype(float)
        d = 1.0 / p
        lr, br = numpy.radians(D["l"][ii].astype(float)), numpy.radians(D["b"][ii].astype(float))
        Z = d * numpy.sin(br)
        out["X"][s:s + len(ii)] = d * numpy.cos(br) * numpy.cos(lr)
        out["Y"][s:s + len(ii)] = d * numpy.cos(br) * numpy.sin(lr)
        out["Z"][s:s + len(ii)] = Z
        G, bprp = D["G"][ii].astype(float), D["bp_rp"][ii].astype(float)
        if cfg["ext"]:
            a0 = numpy.nan_to_num(D["a0_total"][ii].astype(float), nan=0.0)
            # plane-parallel dust layer (scale height hd, Sun in the layer); total column capped by the
            # slab value for a local A0 density of 1 mag/kpc to avoid using the full Galactic column at low |b|
            if cfg.get("ext_cap", True):
                a0 = numpy.minimum(a0, 1.0 * cfg["hd"] / numpy.maximum(numpy.fabs(numpy.sin(br)), 1e-3))
            A0 = a0 * (1.0 - numpy.exp(-numpy.fabs(Z) / cfg["hd"]))
            G = G - KG * A0
            bprp = bprp - KBPRP * A0
        out["MG"][s:s + len(ii)] = G + 5.0 * numpy.log10(p / 100.0)
        out["bprp"][s:s + len(ii)] = bprp
    out.update(idx=idx, plx=plx[idx], G=D["G"][idx], pe=D["plx_err"][idx])
    out["w"] = plx_weights(D["source_id"][idx], D["G"][idx]) if cfg.get("wplx") else None
    return out


def plx_weights(source_id, G, level=2, gstep=0.5):
    """1 / (fraction of gaia_source entries with a parallax) as a function of
    HEALPix level-2 pixel and G (0.5 mag bins); corrects to first order for the
    DR4 sources without astrometry (e.g., the ~3M NSS sources with null
    parallax) assuming they are distributed like those with parallaxes."""
    h = numpy.load(os.path.join(config.SAMPLEDIR, "ghist_hp5.npz"))
    gb = h["gbins"]
    nsub = 4 ** (5 - level)
    k = int(round(gstep / (gb[1] - gb[0])))
    def coarse(a):
        a = a.reshape(-1, nsub, a.shape[1]).sum(1)
        n = (a.shape[1] // k) * k
        return a[:, :n].reshape(a.shape[0], -1, k).sum(2)
    tot, wp = coarse(h["all"]).astype(float), coarse(h["plx"]).astype(float)
    with numpy.errstate(invalid="ignore", divide="ignore"):
        f = numpy.where(tot > 20, wp / tot, 1.0)
    f = numpy.clip(f, 0.5, 1.0)
    pix = (source_id >> (35 + 2 * (12 - level))).astype(numpy.int64)
    gi = numpy.clip(((G - gb[0]) / gstep).astype(int), 0, f.shape[1] - 1)
    return (1.0 / f[pix, gi]).astype(numpy.float32)


def ms_bins(cfg, P):
    D = load()
    loc = (P["plx"] > 4.0) & (P["plx"] / P["pe"] > 10.0) & (D["bp_foe"][P["idx"]] > 20) & (D["rp_foe"][P["idx"]] > 20)
    edges = cfg["edges"]
    out = []
    for i in range(len(edges) - 1):
        m = loc & (P["bprp"] > edges[i]) & (P["bprp"] < edges[i + 1])
        rng, p = counts.ms_mag_range_robust(P["MG"][m], nsig=cfg["nsig"])
        out.append(rng)
    return numpy.array(out)


def run_cylinder(cfg, P=None, mgr=None, X0=0.0, Y0=0.0, mcmc=False, bmin=None, label="", shapes=None):
    """Fit all colour bins in a cylinder of radius cfg['rcyl'] centred on (X0,Y0).
    If shapes (dict: bin colour -> (H1, f, H2)) is given, only the normalisation
    and the offset are fit, with the vertical profile shape fixed."""
    if P is None:
        P = prepare(cfg)
    if mgr is None:
        mgr = ms_bins(cfg, P)
    edges = cfg["edges"]
    sig = sigplx_func(cfg["sig_pct"]) if cfg["sig_pct"] else None
    Dc = numpy.hypot(X0, Y0)
    rmax = Dc + cfg["rcyl"]
    incyl = (P["X"] - X0) ** 2 + (P["Y"] - Y0) ** 2 < cfg["rcyl"] ** 2
    bins = []
    for i in range(len(edges) - 1):
        zmin, zmax = counts.zlimits(mgr[i], cfg["gmin"], cfg["gmax"], rmax, poe_min=cfg["poe_min"] if sig else None,
                                    sigplx_of_g=sig, amax=cfg["amax"], zcap=cfg["zcap"])
        if bmin is not None:  # all stars at |Z| > zmin in the cylinder have |b| > bmin
            zmin = max(zmin, (Dc + cfg["rcyl"]) * numpy.tan(numpy.radians(bmin)))
        if not numpy.isfinite(zmax) or zmax < zmin + 0.3:
            continue
        m = incyl & (P["bprp"] > edges[i]) & (P["bprp"] < edges[i + 1]) & (P["MG"] > mgr[i][0]) & (P["MG"] < mgr[i][1])
        bw = binw_for(edges[i])
        if shapes is not None:
            key = round(float(edges[i]), 2)
            if key not in shapes:
                continue
            vc = counts.VerticalCounts(P["Z"][m], zmin, zmax, bw, cfg["rcyl"],
                                       weights=None if P["w"] is None else P["w"][m], dofit=False)
            if vc.N.sum() < 2000:
                continue
            zs, ze = vc.fit_offset(shapes[key])
            vc.p = vc.p_off
            bins.append(dict(bprp=float(edges[i]), mg=mgr[i].tolist(), zmin=float(zmin), zmax=float(zmax),
                             n=int(vc.N.sum()), p=vc.p.tolist(), zsun=float(zs), zsun_err=float(ze), vc=vc))
            continue
        vc = counts.VerticalCounts(P["Z"][m], zmin, zmax, bw, cfg["rcyl"], weights=None if P["w"] is None else P["w"][m])
        e, _ = vc.hessian_err()
        b = dict(bprp=float(edges[i]), mg=mgr[i].tolist(), zmin=float(zmin), zmax=float(zmax), n=int(vc.N.sum()),
                 p=vc.p.tolist(), perr=e.tolist(), zsun=float(vc.p[1]), zsun_err=float(e[1]), vc=vc)
        if mcmc:
            ch = vc.mcmc()
            q = numpy.percentile(ch[:, 1], [16, 50, 84])
            b["zsun_mcmc"] = q.tolist()
        bins.append(b)
    return dict(label=label, cfg={k: (v.tolist() if isinstance(v, numpy.ndarray) else v) for k, v in cfg.items()},
                bins=bins, X0=X0, Y0=Y0)


def bootstrap_median(x, n=20000, seed=3):
    rng = numpy.random.default_rng(seed)
    x = numpy.asarray(x)
    bs = numpy.median(x[rng.integers(0, len(x), (n, len(x)))], axis=1)
    return float(numpy.median(x)), float(numpy.std(bs))


def combine(res, zsun=None, refit=False):
    """BB19-style combination: median z_sun over colour bins, asymmetry per
    bin about that z_sun, and the median asymmetry in coarse |z| bins.
    If refit, refit each bin including the combined A(z) and recombine."""
    zs = numpy.array([b["zsun"] for b in res["bins"]])
    zsun_med, zsun_err = bootstrap_median(zs)
    w = 1 / numpy.array([b["zsun_err"] for b in res["bins"]]) ** 2
    out = dict(zsun_median=zsun_med, zsun_median_err=zsun_err, zsun_wmean=float(numpy.sum(w * zs) / w.sum()),
               zsun_wmean_err=float(1 / numpy.sqrt(w.sum())), zsun_std=float(numpy.std(zs)), nbins=len(zs))
    zuse = zsun_med if zsun is None else zsun
    out["A"] = asym_combine(res, zuse)
    if refit:
        Ac = out["A"]
        ok = numpy.isfinite(Ac["A_med"])
        asym = (numpy.array(Ac["zmid"])[ok], numpy.array(Ac["A_med"])[ok])
        zs2 = []
        for b in res["bins"]:
            p = b["vc"].fit(asym=asym)
            b["zsun_asym"] = float(p[1])
            zs2.append(p[1])
        zs2 = numpy.array(zs2)
        out["zsun_asym_median"], out["zsun_asym_median_err"] = bootstrap_median(zs2)
        out["zsun_asym_std"] = float(numpy.std(zs2))
        out["A_final"] = asym_combine(res, out["zsun_asym_median"])
    return out


def asym_combine(res, zsun):
    per = []
    for b in res["bins"]:
        zA, A, Ae, Np, Nm = b["vc"].asymmetry(zsun)
        per.append((zA, A, Ae))
        b["A"] = dict(z=zA.tolist(), A=A.tolist(), err=Ae.tolist())
    nb = len(ZA_BINS) - 1
    Am, Ame, Aw, Awe, nn = (numpy.full(nb, numpy.nan) for _ in range(5))
    for i in range(nb):
        vals, errs = [], []
        for zA, A, Ae in per:
            s = (zA > ZA_BINS[i]) & (zA < ZA_BINS[i + 1]) & numpy.isfinite(A)
            vals.extend(A[s]); errs.extend(Ae[s])
        if len(vals) >= 3:
            vals, errs = numpy.array(vals), numpy.array(errs)
            Am[i], Ame[i] = bootstrap_median(vals, n=3000)
            ww = 1 / errs ** 2
            Aw[i] = numpy.sum(ww * vals) / ww.sum()
            Awe[i] = 1 / numpy.sqrt(ww.sum())
            nn[i] = len(vals)
    return dict(zmid=(0.5 * (ZA_BINS[1:] + ZA_BINS[:-1])).tolist(), A_med=Am.tolist(), A_med_err=Ame.tolist(),
                A_wmean=Aw.tolist(), A_wmean_err=Awe.tolist(), npts=nn.tolist())


def strip(res):
    r = dict(res)
    r["bins"] = [{k: v for k, v in b.items() if k != "vc"} for b in res["bins"]]
    return r


# ----------------------------------------------------------------------------
def baseline():
    plotting.setup()
    out = {}
    for name, cfg in [("BB19 replication (DR4 data, DR2 choices)", BB19REP), ("DR4 baseline", BASE)]:
        P = prepare(cfg)
        mgr = ms_bins(cfg, P)
        res = run_cylinder(cfg, P, mgr, mcmc=True, label=name)
        comb = combine(res, refit=True)
        print(name, json.dumps({k: v for k, v in comb.items() if not k.startswith("A")}), flush=True)
        out[name] = dict(res=strip(res), comb=comb)
        if name == "DR4 baseline":
            plot_cmd(P, mgr, cfg, res)
            plot_counts(res, comb)
        out[name]["_res"] = res
    plot_zsun(out)
    plot_asym(out)
    json.dump({k: dict(res=v["res"], comb=v["comb"]) for k, v in out.items()},
              open(os.path.join(config.RESDIR, "counts_baseline.json"), "w"), indent=1)


def plot_cmd(P, mgr, cfg, res):
    loc = (P["plx"] > 4.0) & (P["plx"] / P["pe"] > 10.0)
    fig, ax = plt.subplots(2, 1, figsize=(7, 9), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
    ax[0].hexbin(P["bprp"][loc], P["MG"][loc], bins="log", cmap="inferno_r", gridsize=200, extent=[-0.2, 4, -2, 16])
    e = cfg["edges"]
    for i in range(len(e) - 1):
        ax[0].plot([e[i], e[i + 1], e[i + 1], e[i], e[i]], [mgr[i][0], mgr[i][0], mgr[i][1], mgr[i][1], mgr[i][0]], "c-", lw=0.8)
    ax[0].set_ylim(16, -2)
    ax[0].set_xlim(-0.2, 3.5)
    ax[0].set_ylabel(r"$M_G$")
    ax[0].set_title(f"Gaia DR4 stars within 250 pc (N={loc.sum():,}) and the main-sequence bins")
    br = [b["bprp"] for b in res["bins"]]
    ax[1].bar(br, [b["n"] for b in res["bins"]], width=0.1, align="edge", color="0.5")
    ax[1].set_yscale("log")
    ax[1].set_ylabel("N in fit")
    ax[1].set_xlabel(r"$(G_\mathrm{BP}-G_\mathrm{RP})_0$")
    fig.savefig(os.path.join(config.FIGDIR, "cmd_bins.png"))
    plt.close(fig)


def plot_counts(res, comb):
    nb = len(res["bins"])
    fig, ax = plt.subplots(2, 2, figsize=(14, 11), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
    cm = plt.cm.plasma
    half = (nb + 1) // 2
    for j, b in enumerate(res["bins"]):
        k = 0 if j < half else 1
        jj = j if k == 0 else j - half
        vc = b["vc"]
        mod = vc.model()
        sc = 10.0 ** (1.0 * jj) / mod.max()
        col = cm((b["bprp"] - 0.7) / 2.0)
        z = vc.Zb + comb["zsun_median"]
        ax[0, k].semilogy(z, vc.N * sc, ".", color=col, ms=3, label=f"{b['bprp']:.1f}")
        ax[0, k].semilogy(z, mod * sc, "k-", lw=0.6)
        ax[1, k].plot(z, (vc.N - mod) / mod, ".", color=col, ms=2)
    for k in range(2):
        ax[0, k].legend(frameon=False, fontsize=7, loc="lower center", ncol=4)
        ax[0, k].set_yticks([])
        ax[1, k].set_ylim(-0.25, 0.25)
        ax[1, k].axhline(0, color="k", lw=0.5)
        ax[1, k].set_xlabel(r"$z=Z+z_\odot$ (kpc)")
    ax[0, 0].set_ylabel("N (scaled)")
    ax[1, 0].set_ylabel(r"(data$-$model)/model")
    fig.suptitle("Gaia DR4 vertical number counts in a 250 pc cylinder with two-component sech$^2$ fits")
    fig.savefig(os.path.join(config.FIGDIR, "counts_fits.png"))
    plt.close(fig)


def plot_zsun(out):
    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    for i, (name, v) in enumerate(out.items()):
        res = v["_res"]
        br = numpy.array([b["bprp"] for b in res["bins"]]) + 0.05 + 0.01 * i
        zs = numpy.array([b["zsun"] for b in res["bins"]]) * 1000
        ze = numpy.array([b["zsun_err"] for b in res["bins"]]) * 1000
        za = numpy.array([b.get("zsun_asym", numpy.nan) for b in res["bins"]]) * 1000
        ax.errorbar(br, zs, ze, fmt="o-", color=f"C{i}", ms=4, label=name + " (sech$^2$ fit)")
        ax.plot(br, za, "^--", color=f"C{i}", ms=4, label=name + " (incl. asymmetry)")
        ax.axhline(v["comb"]["zsun_median"] * 1000, color=f"C{i}", lw=0.6)
    ax.axhspan(20.8 - 0.3, 20.8 + 0.3, color="0.8", label="BB19 (Gaia DR2): 20.8$\\pm$0.3 pc")
    ax.set_xlabel(r"$G_\mathrm{BP}-G_\mathrm{RP}$ (bin centre)")
    ax.set_ylabel(r"$z_\odot$ (pc)")
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(os.path.join(config.FIGDIR, "zsun_vs_colour.png"))
    plt.close(fig)


def plot_asym(out):
    dr2 = numpy.loadtxt(os.path.join(config.REPO, "reference", "bb19", "Asym_bin.txt"))
    fig, ax = plt.subplots(1, 1, figsize=(9, 5.5))
    ax.errorbar(dr2[0], dr2[1], dr2[2], fmt="s", color="0.5", ms=5, label="Gaia DR2 (BB19)")
    for i, (name, v) in enumerate(out.items()):
        A = v["comb"]["A_final"]
        z = numpy.array(A["zmid"]) + 0.005 * (i + 1)
        ax.errorbar(z, A["A_med"], A["A_med_err"], fmt="o-", color=f"C{i}", ms=4, label=name)
        if name == "DR4 baseline":
            for b in v["_res"]["bins"]:
                ax.plot(b["A"]["z"], b["A"]["A"], ".", color=plt.cm.plasma((b["bprp"] - 0.7) / 2.0), ms=1.5, zorder=-1)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlim(0, 2.1)
    ax.set_ylim(-0.3, 0.3)
    ax.set_xlabel(r"$|z|$ (kpc)")
    ax.set_ylabel(r"$A(z) = [n(z)-n(-z)]/[n(z)+n(-z)]$")
    ax.legend(frameon=False)
    ax.set_title("North-south number-count asymmetry (small points: individual DR4 colour bins)")
    fig.savefig(os.path.join(config.FIGDIR, "asymmetry_dr2_vs_dr4.png"))
    plt.close(fig)


# ----------------------------------------------------------------------------
VARIANTS = {
    "baseline": {},
    "G<17.5": dict(gmax=17.5),
    "G<19.5": dict(gmax=19.5),
    "no parallax-completeness weights": dict(wplx=False),
    "G>6": dict(gmin=6.0),
    "G>8": dict(gmin=8.0),
    "plx/err>5": dict(poe_min=5.0),
    "plx/err>20": dict(poe_min=20.0),
    "ruwe<1.4": dict(ruwe_max=1.4),
    "no extinction corr.": dict(ext=False),
    "dust h=80 pc": dict(hd=0.08),
    "dust h=160 pc": dict(hd=0.16),
    "no parallax-bias corr.": dict(plx_corr=False),
    "R_cyl=150 pc": dict(rcyl=0.15),
    "R_cyl=350 pc": dict(rcyl=0.35),
    "MS +-1.5 sigma": dict(nsig=1.5),
    "sigma_plx 99th pct": dict(sig_pct=99),
}


def variants():
    out = {}
    for name, upd in VARIANTS.items():
        cfg = dict(BASE, **upd)
        t0 = time.time()
        res = run_cylinder(cfg, label=name)
        comb = combine(res, refit=True)
        out[name] = dict(res=strip(res), comb=comb)
        print(f"{name:28s} zsun={comb['zsun_median'] * 1000:.2f}+-{comb['zsun_median_err'] * 1000:.2f} "
              f"(std {comb['zsun_std'] * 1000:.2f}, wmean {comb['zsun_wmean'] * 1000:.2f}) "
              f"asym-refit {comb['zsun_asym_median'] * 1000:.2f}+-{comb['zsun_asym_median_err'] * 1000:.2f} "
              f"nbins={comb['nbins']} [{time.time() - t0:.0f}s]", flush=True)
    json.dump(out, open(os.path.join(config.RESDIR, "counts_variants.json"), "w"), indent=1)
    plotting.setup()
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
    names = list(out)
    zs = [out[n]["comb"]["zsun_asym_median"] * 1000 for n in names]
    ze = [out[n]["comb"]["zsun_asym_median_err"] * 1000 for n in names]
    z0 = [out[n]["comb"]["zsun_median"] * 1000 for n in names]
    y = numpy.arange(len(names))
    ax[0].errorbar(zs, y, xerr=ze, fmt="o", color="C3", label="incl. asymmetry (final)")
    ax[0].plot(z0, y + 0.2, "^", color="C0", label="sech$^2$ only")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(names)
    ax[0].invert_yaxis()
    ax[0].axvspan(20.5, 21.1, color="0.85", label="BB19 DR2")
    ax[0].set_xlabel(r"$z_\odot$ (pc)")
    ax[0].legend(frameon=False, fontsize=8)
    for i, n in enumerate(names):
        A = out[n]["comb"]["A_final"]
        kw = dict(color="k", lw=2, zorder=10) if n == "baseline" else dict(lw=0.8)
        ax[1].plot(A["zmid"], A["A_med"], "-", label=n, **kw)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xlabel(r"$|z|$ (kpc)")
    ax[1].set_ylabel(r"$A(z)$")
    ax[1].set_ylim(-0.2, 0.2)
    ax[1].set_xlim(0, 2.1)
    ax[1].legend(frameon=False, fontsize=7, ncol=2)
    fig.savefig(os.path.join(config.FIGDIR, "counts_variants.png"))
    plt.close(fig)


# ----------------------------------------------------------------------------
def patches(step=0.25, dmax=0.75, bmin=15.0):
    """Cylinders of radius 250 pc centred on a grid of (X0, Y0) points. Only
    stars with |b| > bmin are used (through z_min), and the full DR4 total
    extinction column is used (no low-latitude cap) since all sight lines are
    at |b| > bmin."""
    plotting.setup()
    cfg = dict(BASE, ext_cap=False)
    P = prepare(cfg)
    mgr = ms_bins(cfg, P)
    base = json.load(open(os.path.join(config.RESDIR, "counts_baseline.json")))["DR4 baseline"]
    zsun_ref = base["comb"]["zsun_asym_median"]
    shapes = {round(b["bprp"], 2): tuple(b["p"][2:]) for b in base["res"]["bins"]}
    g = numpy.arange(-dmax, dmax + 1e-6, step)
    out = []
    for X0 in g:
        for Y0 in g:
            if numpy.hypot(X0, Y0) > dmax + 1e-6:
                continue
            res = run_cylinder(cfg, P, mgr, X0=X0, Y0=Y0, bmin=bmin, shapes=shapes)
            if len(res["bins"]) < 3:
                continue
            zs = numpy.array([b["zsun"] for b in res["bins"]])
            zse = numpy.array([b["zsun_err"] for b in res["bins"]])
            med, err = bootstrap_median(zs, n=3000)
            w = 1 / zse ** 2
            comb = dict(zsun_median=med, zsun_median_err=err, zsun_wmean=float(numpy.sum(w * zs) / w.sum()),
                        zsun_wmean_err=float(1 / numpy.sqrt(w.sum())))
            # asymmetry about the solar-cylinder mid-plane (common reference) and about the local mid-plane
            comb["A_ref"] = asym_combine(res, zsun_ref)
            comb["A_loc"] = asym_combine(res, med)
            out.append(dict(X0=float(X0), Y0=float(Y0), nbins=len(zs), ntot=int(sum(b["n"] for b in res["bins"])),
                            comb=comb, zsun_bins=zs.tolist()))
            print(f"patch X0={X0:+.2f} Y0={Y0:+.2f}: nbins={len(zs)} zsun={med * 1000:.1f}+-{err * 1000:.1f} pc "
                  f"(wmean {comb['zsun_wmean'] * 1000:.1f}+-{comb['zsun_wmean_err'] * 1000:.1f}; zmin {res['bins'][0]['zmin']:.2f})", flush=True)
    json.dump(out, open(os.path.join(config.RESDIR, "counts_patches.json"), "w"), indent=1)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("baseline", "all"):
        baseline()
    if what in ("variants", "all"):
        variants()
    if what in ("patches", "all"):
        patches()
