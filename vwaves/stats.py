"""Small statistics helpers."""
import numpy


def bootstrap_median(x, nboot=300, rng=None):
    rng = numpy.random.default_rng(1) if rng is None else rng
    x = numpy.asarray(x)
    x = x[numpy.isfinite(x)]
    if len(x) < 5:
        return numpy.nan, numpy.nan
    if len(x) > 200000:  # asymptotic median error for large samples
        s = 1.4826 * numpy.median(numpy.fabs(x - numpy.median(x)))
        return numpy.median(x), 1.2533 * s / numpy.sqrt(len(x))
    idx = rng.integers(0, len(x), (nboot, len(x)))
    m = numpy.median(x[idx], axis=1)
    return numpy.median(x), numpy.std(m)


def binned_median(x, y, edges, nmin=20, nboot=300):
    """Median of y in bins of x with bootstrap uncertainties."""
    n = len(edges) - 1
    med, err, cnt = numpy.full(n, numpy.nan), numpy.full(n, numpy.nan), numpy.zeros(n, int)
    idx = numpy.digitize(x, edges) - 1
    order = numpy.argsort(idx, kind="stable")
    sidx = idx[order]
    starts = numpy.searchsorted(sidx, numpy.arange(n))
    ends = numpy.searchsorted(sidx, numpy.arange(n), side="right")
    for i in range(n):
        yy = y[order[starts[i]:ends[i]]]
        cnt[i] = len(yy)
        if cnt[i] >= nmin:
            med[i], err[i] = bootstrap_median(yy, nboot=nboot)
    return 0.5 * (edges[1:] + edges[:-1]), med, err, cnt


def binned_mean_clipped(x, y, edges, nsig=4.0, nmin=20):
    """Sigma-clipped (median +- nsig*1.4826*MAD) mean of y in bins of x and its error."""
    n = len(edges) - 1
    mean, err, cnt = numpy.full(n, numpy.nan), numpy.full(n, numpy.nan), numpy.zeros(n, int)
    idx = numpy.digitize(x, edges) - 1
    for i in range(n):
        yy = y[idx == i]
        yy = yy[numpy.isfinite(yy)]
        if len(yy) < nmin:
            continue
        med = numpy.median(yy)
        s = 1.4826 * numpy.median(numpy.fabs(yy - med))
        yy = yy[numpy.fabs(yy - med) < nsig * s]
        cnt[i] = len(yy)
        mean[i] = yy.mean()
        err[i] = yy.std() / numpy.sqrt(len(yy))
    return 0.5 * (edges[1:] + edges[:-1]), mean, err, cnt
