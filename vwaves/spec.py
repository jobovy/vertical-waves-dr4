"""Load ground-based spectroscopic radial velocities (Gaia DR3 source_id keyed).

Returns dicts with gaia_dr3_source_id, rv, rv_err and a survey name.
"""
import os

import numpy
from astropy.io import fits

from . import config

SPECDIR = os.path.join(config.DATADIR, "spec")


def apogee_dr17():
    d = fits.getdata(os.path.join(SPECDIR, "allStarLite-dr17-synspec_rev1.fits"), 1)
    sid = numpy.asarray(d["GAIAEDR3_SOURCE_ID"]).astype(numpy.int64)
    # remove duplicates (EXTRATARG bit 4), require a good RV
    dup = (numpy.asarray(d["EXTRATARG"]) & 2 ** 4) != 0
    m = (~dup) & (sid > 0) & numpy.isfinite(d["VHELIO_AVG"]) & (numpy.asarray(d["NVISITS"]) >= 1) \
        & (numpy.asarray(d["VSCATTER"]) < 1.0) & (numpy.asarray(d["SNR"]) > 50)
    return dict(survey="APOGEE DR17", source_id=sid[m], rv=numpy.asarray(d["VHELIO_AVG"])[m].astype(float),
                rv_err=numpy.asarray(d["VERR"])[m].astype(float))


def galah_dr4():
    d = fits.getdata(os.path.join(SPECDIR, "galah_dr4_allstar_240705.fits"), 1)
    sid = numpy.asarray(d["gaiadr3_source_id"]).astype(numpy.int64)
    rv = numpy.asarray(d["rv_comp_1"]).astype(float)
    erv = numpy.asarray(d["e_rv_comp_1"]).astype(float)
    m = (sid > 0) & numpy.isfinite(rv) & (numpy.asarray(d["flag_sp"]) == 0) & (numpy.asarray(d["snr_px_ccd3"]) > 30) \
        & (erv < 1.0)
    sid, rv, erv = sid[m], rv[m], erv[m]
    _, u = numpy.unique(sid, return_index=True)
    return dict(survey="GALAH DR4", source_id=sid[u], rv=rv[u], rv_err=erv[u])


def mwm_dr19(telescope="apogee"):
    """SDSS-V Milky Way Mapper DR19 (astra 0.6.0, astraMWMLite: one row per
    star). telescope='apogee' (APO/LCO 2.5m APOGEE spectra incl. reprocessed
    SDSS-IV) or 'boss'."""
    d = fits.getdata(os.path.join(SPECDIR, "astraMWMLite-0.6.0.fits.gz"), 1)
    sid = numpy.asarray(d["gaia_dr3_source_id"]).astype(numpy.int64)
    rv = numpy.asarray(d["v_rad"]).astype(float)
    erv = numpy.asarray(d["e_v_rad"]).astype(float)
    pipe = numpy.char.strip(numpy.asarray(d["pipeline"]).astype(str))
    isboss = numpy.isin(pipe, ["boss_net", "snow_white", "slam"])
    m = (sid > 0) & numpy.isfinite(rv) & numpy.isfinite(erv)
    if telescope == "apogee":
        std = numpy.asarray(d["std_v_rad"]).astype(float)
        m &= (~isboss) & (numpy.asarray(d["snr"]) > 50) & (numpy.nan_to_num(std, nan=0.0) < 1.0) & (erv < 0.5)
        name = "MWM DR19 APOGEE"
    else:
        m &= isboss & (numpy.asarray(d["snr"]) > 20) & (erv < 5.0)
        name = "MWM DR19 BOSS"
    sid, rv, erv = sid[m], rv[m], erv[m]
    _, u = numpy.unique(sid, return_index=True)
    return dict(survey=name, source_id=sid[u], rv=rv[u], rv_err=erv[u])
