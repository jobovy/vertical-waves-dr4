"""Extract the nearby-star sample and magnitude histograms from the full Gaia
DR4 gaia_source bulk product (2813 VOParquet files, 586 GB, ~2e9 rows)
without downloading it: only the needed columns are read with HTTP range
requests.

For every file this writes
  <out>/sel/<name>.parquet : rows with parallax_over_error > 3 and
        [parallax > 0.667 mas  OR  (parallax > 0.4 mas AND cos(b)/parallax < 0.35 kpc)]
  <out>/hist/<name>.npz   : per level-5 HEALPix pixel (nested, from source_id)
        histograms of G (0.05 mag bins, 2 < G < 23) for: all sources, sources
        with a parallax, sources with bp_rp, sources with a radial velocity.
These histograms are used to assess the magnitude completeness.

Usage: python extract_gaia_source.py <outdir> [nthreads]
Resumable: files already done are skipped.
"""
import io
import os
import sys
import threading
import time

import numpy

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"
HEADERS = {"User-Agent": "Mozilla/5.0 (parquet range reader)"}
COLS = ["source_id", "l", "b", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe",
        "astrometric_params", "unreliable_astrometry", "tentative_parallax_bias",
        "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error", "radial_velocity"]
GBINS = numpy.arange(2.0, 23.0001, 0.05)
NG = len(GBINS) - 1
_local = threading.local()


def _session():
    import requests

    if not hasattr(_local, "s"):
        _local.s = requests.Session()
    return _local.s


def _get(url, headers=None, tries=40):
    for k in range(tries):
        try:
            r = _session().get(url, headers={**HEADERS, **(headers or {})}, timeout=600)
            if r.status_code in (200, 206):
                return r
            msg = r.status_code
        except Exception as e:  # network errors are retried
            msg = repr(e)[:100]
        print("retry", url.rsplit("/", 1)[-1], msg, flush=True)
        time.sleep(min(10 * (k + 1), 120))
    raise RuntimeError(f"cannot fetch {url}")


class RangeFile(io.RawIOBase):
    """A read-only remote file read with HTTP range requests."""

    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def read(self, n=-1):
        end = self.size if n < 0 else min(self.pos + n, self.size)
        if end <= self.pos:
            return b""
        d = _get(self.url, {"Range": f"bytes={self.pos}-{end - 1}"}).content
        assert len(d) == end - self.pos
        self.pos = end
        return d


def one(item, outdir):
    import pyarrow as pa
    import pyarrow.parquet as pq

    path, size = item
    name = os.path.basename(path).replace(".parquet", "")
    fsel = os.path.join(outdir, "sel", name + ".parquet")
    fhist = os.path.join(outdir, "hist", name + ".npz")
    if os.path.exists(fsel) and os.path.exists(fhist):
        return name, -1, -1
    f = pq.ParquetFile(RangeFile(BASE + path, size), pre_buffer=True)
    t = f.read(columns=COLS)
    c = {k: t[k].to_numpy(zero_copy_only=False) for k in COLS}
    plx = c["parallax"].astype(float)
    plx = numpy.where(numpy.isfinite(plx), plx, -99.0)
    poe = plx / numpy.where(numpy.isfinite(c["parallax_error"]), c["parallax_error"], numpy.inf)
    with numpy.errstate(invalid="ignore", divide="ignore"):
        rplane = numpy.cos(numpy.radians(c["b"])) / plx
    m = (poe > 3.0) & ((plx > 0.667) | ((plx > 0.4) & (rplane < 0.35)))
    sel = pa.table({k: v[m] for k, v in c.items()})
    # histograms
    hp5 = (c["source_id"] >> (35 + 2 * (12 - 5))).astype(numpy.int64)
    g = c["phot_g_mean_mag"].astype(float)
    gi = numpy.floor((g - GBINS[0]) / 0.05)
    good = numpy.isfinite(gi) & (gi >= 0) & (gi < NG)
    gi = gi.astype(numpy.int64)
    upix, inv = numpy.unique(hp5, return_inverse=True)
    idx = inv * NG + gi
    hists = {}
    for key, mm in [("all", good), ("plx", good & numpy.isfinite(c["parallax"])),
                    ("bprp", good & numpy.isfinite(c["bp_rp"])), ("rv", good & numpy.isfinite(c["radial_velocity"]))]:
        hists[key] = numpy.bincount(idx[mm], minlength=len(upix) * NG).reshape(len(upix), NG).astype(numpy.int32)
    tmp = fsel + ".tmp"
    pq.write_table(sel, tmp, compression="zstd")
    numpy.savez_compressed(fhist + ".tmp.npz", pix=upix, gbins=GBINS, nrows=len(g), **hists)
    os.replace(fhist + ".tmp.npz", fhist)
    os.replace(tmp, fsel)
    return name, len(g), int(m.sum())


def main(outdir, nthreads=12):
    from concurrent.futures import ThreadPoolExecutor

    os.makedirs(os.path.join(outdir, "sel"), exist_ok=True)
    os.makedirs(os.path.join(outdir, "hist"), exist_ok=True)
    lines = _get(BASE + "_data_file_sizes.txt").text.split("\n")
    items = sorted((p.strip().lstrip("./"), int(s)) for p, s in (ln.split("\t") for ln in lines if ln.strip()))
    print(len(items), "files,", sum(s for _, s in items) / 1e9, "GB in full", flush=True)
    t0 = time.time()
    ntot, nsel = 0, 0
    with ThreadPoolExecutor(nthreads) as ex:
        for i, (name, n, ns) in enumerate(ex.map(lambda it: one(it, outdir), items)):
            ntot += max(n, 0)
            nsel += max(ns, 0)
            if i % 25 == 0:
                print(i, name, ntot, nsel, round(time.time() - t0), flush=True)
    print("DONE", ntot, nsel, time.time() - t0, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12)
