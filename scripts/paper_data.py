"""Compact data for the paper's figures that the analysis scripts do not store:

* the colour--absolute-magnitude histogram of stars within 250 pc and the
  main-sequence boxes of the DR4 baseline;
* the vertical number counts N(Z) of every colour bin in the 250 pc solar
  cylinder, with the best-fit two-component sech^2 model (parameters from
  results/counts_baseline.json; nothing is refit);
* the fractions of gaia_source entries with a parallax and with a BP-RP colour
  as a function of G, at b > 30 deg and b < -30 deg.

Writes results/paper_data.npz. Run after analysis_counts.py baseline.
"""
import json
import os
import sys

import healpy
import numpy

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vwaves import config, counts  # noqa: E402
import analysis_counts as AC  # noqa: E402


def main():
    out = {}
    # ------------------------------------------------ completeness fractions
    h = numpy.load(os.path.join(config.SAMPLEDIR, "ghist_hp5.npz"))
    gb = h["gbins"]
    th, _ = healpy.pix2ang(2 ** 5, numpy.arange(12 * 4 ** 5), nest=True)
    bpix = 90.0 - numpy.degrees(th)
    out["G_edges"] = gb
    for name, pm in [("north", bpix > 30.0), ("south", bpix < -30.0)]:
        tot = h["all"][pm].sum(0).astype(float)
        out[f"Nall_{name}"] = tot
        out[f"Nplx_{name}"] = h["plx"][pm].sum(0).astype(float)
        out[f"Nbprp_{name}"] = h["bprp"][pm].sum(0).astype(float)
    # ------------------------------------------------ CMD and vertical counts
    base = json.load(open(os.path.join(config.RESDIR, "counts_baseline.json")))
    for key, cfg, tag in [("DR4 baseline", AC.BASE, "base"),
                          ("BB19 replication (DR4 data, DR2 choices)", AC.BB19REP, "bb19")]:
        P = AC.prepare(cfg)
        if tag == "base":
            loc = (P["plx"] > 4.0) & (P["plx"] / P["pe"] > 10.0)
            H, xe, ye = numpy.histogram2d(P["bprp"][loc], P["MG"][loc], bins=[numpy.arange(0.5, 3.0001, 0.02),
                                                                             numpy.arange(-1.0, 14.0001, 0.05)])
            out["cmd_H"], out["cmd_x"], out["cmd_y"] = H, xe, ye
            out["cmd_n"] = int(loc.sum())
        incyl = P["X"] ** 2 + P["Y"] ** 2 < cfg["rcyl"] ** 2
        bins = base[key]["res"]["bins"]
        out[f"{tag}_bprp"] = numpy.array([b["bprp"] for b in bins])
        out[f"{tag}_mg"] = numpy.array([b["mg"] for b in bins])
        out[f"{tag}_zlim"] = numpy.array([[b["zmin"], b["zmax"]] for b in bins])
        out[f"{tag}_n"] = numpy.array([b["n"] for b in bins])
        if tag != "base":
            continue
        for i, b in enumerate(bins):
            m = incyl & (P["bprp"] > b["bprp"]) & (P["bprp"] < b["bprp"] + 0.1) \
                & (P["MG"] > b["mg"][0]) & (P["MG"] < b["mg"][1])
            vc = counts.VerticalCounts(P["Z"][m], b["zmin"], b["zmax"], AC.binw_for(b["bprp"]), cfg["rcyl"],
                                       weights=None if P["w"] is None else P["w"][m], dofit=False)
            vc.p = numpy.array(b["p"])
            out[f"counts{i}_Z"] = vc.Zb
            out[f"counts{i}_N"] = vc.N
            out[f"counts{i}_model"] = vc.model()
        del P
    numpy.savez_compressed(os.path.join(config.RESDIR, "paper_data.npz"), **out)
    print("wrote results/paper_data.npz")


if __name__ == "__main__":
    main()
