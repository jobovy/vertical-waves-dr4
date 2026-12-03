"""Loading the Gaia DR4 samples with derived quantities."""
import os

import numpy
import pyarrow.parquet as pq

from . import config, coords


def load_rv(poe_min=5.0, ruwe_max=1.4, rverr_max=None, extra_cols=(), plx_corr=True, cache=True):
    """Gaia DR4 RV sample with heliocentric and Galactocentric phase-space
    coordinates. Distances are 1/parallax with parallax corrected by
    tentative_parallax_bias (corrected = parallax - bias) if plx_corr."""
    fcache = os.path.join(config.SAMPLEDIR, f"rv_derived_poe{poe_min:g}_ruwe{ruwe_max:g}_corr{int(plx_corr)}.npz")
    base = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "radial_velocity",
            "radial_velocity_error", "phot_g_mean_mag", "bp_rp", "ruwe", "tentative_parallax_bias", "grvs_mag",
            "rv_assumed_sb2", "pmra_error", "pmdec_error"]
    if cache and os.path.exists(fcache) and not extra_cols:
        out = dict(numpy.load(fcache))
    else:
        cols = base + [c for c in extra_cols if c not in base]
        t = pq.read_table(os.path.join(config.SAMPLEDIR, "rv_sample.parquet"), columns=cols)
        d = {k: t[k].to_numpy(zero_copy_only=False) for k in cols}
        del t
        plx = d["parallax"] - (numpy.nan_to_num(d["tentative_parallax_bias"]) if plx_corr else 0.0)
        m = (plx / d["parallax_error"] > poe_min) & (d["ruwe"] < ruwe_max) & numpy.isfinite(d["pmra"]) \
            & (~d["rv_assumed_sb2"].astype(bool))
        d = {k: v[m] for k, v in d.items()}
        plx = plx[m]
        dist = 1.0 / plx
        X, Y, Z = coords.lbd_to_XYZ(d["l"], d["b"], dist)
        pml, pmb = coords.pmradec_to_pmlb(d["ra"], d["dec"], d["b"], d["pmra"], d["pmdec"])
        U, V, W = coords.helio_velocity(d["l"], d["b"], dist, pml, pmb, d["radial_velocity"])
        R, phi, z, vR, vT, vz = coords.to_galcen(X, Y, Z, U, V, W)
        # vz uncertainty (ignoring correlations): from rv, pmb and parallax
        sb, cb = numpy.sin(numpy.radians(d["b"])), numpy.cos(numpy.radians(d["b"]))
        epmb = numpy.sqrt(0.5 * (d["pmra_error"] ** 2 + d["pmdec_error"] ** 2))
        evz = numpy.sqrt((sb * d["radial_velocity_error"]) ** 2 + (config.K * dist * cb * epmb) ** 2
                         + (config.K * dist * cb * pmb * d["parallax_error"] / plx) ** 2)
        out = dict(source_id=d["source_id"], l=d["l"], b=d["b"], plx=plx, plx_err=d["parallax_error"],
                   G=d["phot_g_mean_mag"], bp_rp=d["bp_rp"], grvs=d["grvs_mag"], rv=d["radial_velocity"],
                   rv_err=d["radial_velocity_error"], pml=pml, pmb=pmb, X=X, Y=Y, Z=Z, U=U, V=V, W=W, R=R, phi=phi,
                   z=z, vR=vR, vT=vT, vz=vz, evz=evz, ra=d["ra"], dec=d["dec"])
        for k in extra_cols:
            out[k] = d[k]
        for k, v in out.items():
            if v.dtype == numpy.float64 and k not in ("ra", "dec", "l", "b"):
                out[k] = v.astype(numpy.float32)
        if cache and not extra_cols:
            numpy.savez(fcache, **out)
    return out
