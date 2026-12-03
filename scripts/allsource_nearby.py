"""Nearby stars with good parallaxes that are in Gaia DR4's all_source_astrometry
but not in gaia_source, in a random subset of the AllSourceAstrometry bulk files.

For each file, read (source_id, in_gaia_source, parallax, parallax_error, b,
duplicated_source, astrometric_params, ruwe) with HTTP range requests and keep
every source with parallax > 2 mas and parallax/error > 5. The kept rows of all
files are written to <out>/allsource_nearby.parquet, from which the fraction of
nearby stars missing from gaia_source can be computed as a function of
parallax, latitude and hemisphere.

Usage: python allsource_nearby.py <outdir> [nfiles] [nthreads]
"""
import os
import sys
import time

import numpy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract_gaia_source as E  # noqa: E402

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/All-source/AllSourceAstrometry/"
COLS = ["source_id", "in_gaia_source", "parallax", "parallax_error", "b", "duplicated_source",
        "astrometric_params", "ruwe"]


def one(item, outdir):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    path, size = item
    name = os.path.basename(path).replace(".parquet", "")
    fout = os.path.join(outdir, "nearby", name + ".parquet")
    if os.path.exists(fout):
        return name
    t = pq.ParquetFile(E.RangeFile(BASE + path, size), pre_buffer=True).read(columns=COLS)
    plx = pc.fill_null(t["parallax"], -99.0)
    pe = pc.fill_null(t["parallax_error"], 1e9)
    m = pc.and_(pc.greater(plx, 2.0), pc.greater(pc.divide(plx, pe), 5.0))
    sel = t.filter(m).append_column("nrows_file", pa.array(numpy.full(int(pc.sum(m).as_py() or 0), t.num_rows)))
    pq.write_table(sel, fout + ".tmp")
    os.replace(fout + ".tmp", fout)
    return name


def main(outdir, nfiles=300, nthreads=12):
    from concurrent.futures import ThreadPoolExecutor

    import pyarrow as pa
    import pyarrow.parquet as pq

    os.makedirs(os.path.join(outdir, "nearby"), exist_ok=True)
    lines = E._get(BASE + "_data_file_sizes.txt").text.split("\n")
    items = [(p.lstrip("./"), int(s)) for p, s in (l.split() for l in lines if l.strip()) if s.isdigit()]
    todo = [items[i] for i in numpy.random.default_rng(2).permutation(len(items))[:nfiles]]
    t0 = time.time()
    with ThreadPoolExecutor(nthreads) as ex:
        for k, _ in enumerate(ex.map(lambda it: one(it, outdir), todo)):
            if (k + 1) % 25 == 0:
                print(f"{k + 1}/{len(todo)} files, {time.time() - t0:.0f} s", flush=True)
    tabs = [pq.read_table(os.path.join(outdir, "nearby", os.path.basename(p).replace(".parquet", ".parquet")))
            for p, _ in todo]
    pq.write_table(pa.concat_tables(tabs), os.path.join(outdir, "allsource_nearby.parquet"))
    print(f"done: {len(todo)} of {len(items)} files, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], *(int(a) for a in sys.argv[2:]))
