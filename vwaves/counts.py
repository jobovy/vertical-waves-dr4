"""Vertical number counts in a cylinder around the Sun: two-component sech^2
fits for the solar offset and the north-south number-count asymmetry.

Modernised version of misc.ncount in Bennett & Bovy (2019; VWaves-GaiaDR2).
Conventions as in that paper: heliocentric Z (towards the NGP), the model is
    n(Z) = n0 [ sech^2((Z+zsun)/(2 H1)) + f sech^2((Z+zsun)/(2 H2)) ]
so that zsun > 0 means the Sun lies above the mid-plane; the asymmetry is
    A(z) = [n(z) - n(-z)] / [n(z) + n(-z)]   with z = Z + zsun.
"""
import numpy
from scipy.interpolate import CubicSpline
from scipy.optimize import curve_fit, minimize


# ----------------------------------------------------------------------------
# Colour-magnitude bins
# ----------------------------------------------------------------------------
def _gaus(x, a, x0, s):
    return a * numpy.exp(-(x - x0) ** 2 / (2 * s ** 2))


def ms_mag_range(mg, nsig=2.0, nbins=101, around=(5, 7)):
    """As in BB19: fit a Gaussian to the peak of the M_G histogram of a colour
    bin and return [mean - nsig sigma, mean + nsig sigma]."""
    y, x = numpy.histogram(mg, bins=nbins)
    x = 0.5 * (x[1:] + x[:-1])
    i = numpy.argmax(y)
    lo, hi = max(i - around[0], 0), min(i + around[1], nbins)
    p, _ = curve_fit(_gaus, x[lo:hi], y[lo:hi], p0=[y[i], x[i], 0.3])
    return numpy.array([p[1] - nsig * abs(p[2]), p[1] + nsig * abs(p[2])]), p


def ms_mag_range_robust(mg, nsig=2.0, binw=0.02):
    """Fit a Gaussian to the main-sequence peak by iterative sigma-clipped
    fitting of a finely binned histogram (more robust than a fixed window)."""
    med = numpy.median(mg)
    s = 1.4826 * numpy.median(numpy.abs(mg - med))
    x0 = med
    for _ in range(10):
        m = numpy.abs(mg - x0) < 2.5 * s
        bins = numpy.arange(x0 - 2.5 * s, x0 + 2.5 * s + binw, binw)
        y, e = numpy.histogram(mg[m], bins=bins)
        x = 0.5 * (e[1:] + e[:-1])
        p, _ = curve_fit(_gaus, x, y, p0=[y.max(), x[numpy.argmax(y)], s])
        if abs(p[1] - x0) < 1e-4 and abs(abs(p[2]) - s) < 1e-4:
            break
        x0, s = p[1], abs(p[2])
    return numpy.array([p[1] - nsig * abs(p[2]), p[1] + nsig * abs(p[2])]), p


# ----------------------------------------------------------------------------
# Completeness limits
# ----------------------------------------------------------------------------
def zlimits(mg_range, gmin, gmax, rcyl, poe_min=None, sigplx_of_g=None, amax=0.0, zcap=2.0, plx_bias=0.0):
    """Range of |Z| over which a colour-magnitude bin is complete in a cylinder
    of radius rcyl (kpc) for an apparent-magnitude range [gmin, gmax].

    zmin: the brightest star at distance |Z| is fainter than gmin (extinction
    only makes stars fainter, so it is ignored here).
    zmax: the faintest star (incl. up to amax mag of extinction) at the edge of
    the cylinder is brighter than gmax and, if given, has a parallax/error
    above poe_min given the parallax uncertainty sigplx_of_g(G) (mas)."""
    dmin = 10.0 ** ((gmin - mg_range[0]) / 5.0 - 2.0)
    dmax = 10.0 ** ((gmax - amax - mg_range[1]) / 5.0 - 2.0)
    if poe_min is not None:
        d = numpy.linspace(0.01, 5.0, 5000)
        g = mg_range[1] + amax + 5.0 * numpy.log10(100.0 * d)
        ok = (1.0 / d + plx_bias) / sigplx_of_g(g) > poe_min
        if not ok.all():
            dmax = min(dmax, d[numpy.argmin(ok)])
    if dmax <= rcyl:
        return dmin, numpy.nan
    return dmin, min(numpy.sqrt(dmax ** 2 - rcyl ** 2), zcap)


# ----------------------------------------------------------------------------
# Number-count model and fits
# ----------------------------------------------------------------------------
def sech2(x):
    return 1.0 / numpy.cosh(x) ** 2


def n_model(params, Z):
    log10n0, zsun, H1, f, H2 = params
    return 10.0 ** log10n0 * (sech2((Z + zsun) / (2.0 * H1)) + f * sech2((Z + zsun) / (2.0 * H2)))


def _inbounds(p):
    return (0 < p[2] < 5) and (0 <= p[3] < 10) and (0 < p[4] < 5) and (-0.1 < p[1] < 0.1) and (p[4] > p[2])


def nloglike(params, N, Z, asym=None):
    if not _inbounds(params):
        return numpy.inf
    model = n_model(params, Z)
    if asym is not None:
        model = model * asym_factor(Z + params[1], asym)
    if numpy.any(model <= 0):
        return numpy.inf
    return -numpy.sum(-model + N * numpy.log(model))


class AsymSpline:
    """A(|z|) as a cubic spline through (zmid, A) points (clipped to its range)."""

    def __init__(self, zm, A):
        self.zm = numpy.asarray(zm)
        self.spl = CubicSpline(self.zm, numpy.asarray(A), extrapolate=True)

    def __call__(self, za):
        return self.spl(numpy.clip(za, self.zm[0], self.zm[-1]))


def asym_factor(z, asym):
    """Multiplicative perturbation (1 + sgn(z) A(|z|))."""
    if not isinstance(asym, AsymSpline):
        asym = AsymSpline(*asym)
    return 1.0 + numpy.sign(z) * asym(numpy.fabs(z))


class VerticalCounts:
    """Counts of a sample in a cylinder vs heliocentric Z within the complete
    range zmin < |Z| < zmax."""

    def __init__(self, Z, zmin, zmax, binw, rcyl, weights=None, guess=(None, 0.02, 0.15, 0.15, 0.6), dofit=True):
        self.Zall = Z
        self.w = weights
        self.zmin, self.zmax, self.binw, self.rcyl = zmin, zmax, binw, rcyl
        nb = int(numpy.round(2 * zmax / binw))
        self.edges = numpy.linspace(-nb * binw / 2, nb * binw / 2, nb + 1)
        N, _ = numpy.histogram(Z, bins=self.edges, weights=weights)
        mid = 0.5 * (self.edges[1:] + self.edges[:-1])
        keep = (numpy.fabs(self.edges[:-1]) >= zmin - 1e-9) & (numpy.fabs(self.edges[1:]) >= zmin - 1e-9) \
            & (numpy.fabs(mid) <= zmax)
        self.Zb, self.N = mid[keep], N[keep]
        self.volume = numpy.pi * rcyl ** 2 * binw
        g = list(guess)
        if g[0] is None:
            g[0] = numpy.log10(max(self.N.max(), 1))
        self.guess = numpy.array(g, dtype=float)
        if dofit:
            self.fit()

    def fit(self, asym=None):
        if asym is not None and not isinstance(asym, AsymSpline):
            asym = AsymSpline(*asym)
        best = None
        starts = [(0.1, 0.1, 0.5), (0.2, 0.3, 0.7), (0.3, 0.1, 1.0), (0.15, 0.5, 0.5)]
        if asym is not None and hasattr(self, "p"):
            starts = [tuple(self.p[2:])]
        for H1, f, H2 in starts:
            g = self.guess.copy()
            g[2], g[3], g[4] = H1, f, H2
            g[0] = numpy.log10(self.N.max() + 1)
            if asym is not None and hasattr(self, "p"):
                g = self.p.copy()
            r = minimize(nloglike, g, args=(self.N, self.Zb, asym), method="Nelder-Mead",
                         options=dict(maxiter=8000, maxfev=8000, xatol=1e-6, fatol=1e-3))
            if best is None or r.fun < best.fun:
                best = r
        r = minimize(nloglike, best.x, args=(self.N, self.Zb, asym), method="Nelder-Mead",
                     options=dict(maxiter=8000, maxfev=8000, xatol=1e-7, fatol=1e-4))
        if asym is None:
            self.p, self.lnL = r.x, -r.fun
        else:
            self.p_asym, self.lnL_asym = r.x, -r.fun
        return r.x

    def fit_offset(self, shape):
        """Fit only (log10 n0, zsun) with the shape (H1, f, H2) fixed; for
        cylinders where the mid-plane region is not available. Returns zsun
        and its uncertainty from the curvature of the profile likelihood."""
        H1, f, H2 = shape

        def nll(q):
            return nloglike(numpy.array([q[0], q[1], H1, f, H2]), self.N, self.Zb)
        best = None
        for z0 in [-0.04, 0.0, 0.02, 0.05]:
            r = minimize(nll, [numpy.log10(self.N.max() + 1), z0], method="Nelder-Mead",
                         options=dict(xatol=1e-7, fatol=1e-5, maxfev=4000))
            if best is None or r.fun < best.fun:
                best = r
        q = best.x
        h = 2e-4
        c = (nll(q + [0, h]) - 2 * nll(q) + nll(q - [0, h])) / h ** 2
        self.p_off = numpy.array([q[0], q[1], H1, f, H2])
        return q[1], (1 / numpy.sqrt(c) if c > 0 else numpy.nan)

    def hessian_err(self, p=None, asym=None):
        """Uncertainties from the numerical Hessian of -lnL."""
        p = self.p if p is None else p
        n = len(p)
        h = numpy.array([1e-3, 1e-4, 1e-3, 1e-3, 1e-3])
        H = numpy.zeros((n, n))
        f0 = nloglike(p, self.N, self.Zb, asym)
        for i in range(n):
            for j in range(i, n):
                pp = p.copy(); pp[i] += h[i]; pp[j] += h[j]; fpp = nloglike(pp, self.N, self.Zb, asym)
                pm = p.copy(); pm[i] += h[i]; pm[j] -= h[j]; fpm = nloglike(pm, self.N, self.Zb, asym)
                mp = p.copy(); mp[i] -= h[i]; mp[j] += h[j]; fmp = nloglike(mp, self.N, self.Zb, asym)
                mm = p.copy(); mm[i] -= h[i]; mm[j] -= h[j]; fmm = nloglike(mm, self.N, self.Zb, asym)
                H[i, j] = H[j, i] = (fpp - fpm - fmp + fmm) / (4 * h[i] * h[j])
        del f0
        try:
            C = numpy.linalg.inv(H)
            return numpy.sqrt(numpy.diag(C)), C
        except numpy.linalg.LinAlgError:
            return numpy.full(n, numpy.nan), None

    def mcmc(self, nwalkers=40, nsteps=1500, asym=None, seed=1):
        import emcee

        p0 = self.p if asym is None else self.p_asym
        rng = numpy.random.default_rng(seed)
        pos = p0 + 1e-4 * rng.standard_normal((nwalkers, len(p0)))
        s = emcee.EnsembleSampler(nwalkers, len(p0), lambda x: -nloglike(x, self.N, self.Zb, asym))
        s.run_mcmc(pos, nsteps, progress=False)
        return s.get_chain(discard=nsteps // 3, flat=True)

    def model(self, Z=None, p=None):
        return n_model(self.p if p is None else p, self.Zb if Z is None else Z)

    def asymmetry(self, zsun, binw=None):
        """A(z) with z = Z + zsun, using symmetric bins in z within the range
        where both z and -z are inside the complete range of Z."""
        binw = self.binw if binw is None else binw
        z = self.Zall + zsun
        # |z| range such that both Z = z - zsun and Z = -z - zsun are complete
        lo = self.zmin + abs(zsun)
        hi = self.zmax - abs(zsun)
        nb = int(numpy.floor((hi - lo) / binw))
        e = lo + binw * numpy.arange(nb + 1)
        Np, _ = numpy.histogram(z, bins=e, weights=self.w)
        Nm, _ = numpy.histogram(-z, bins=e, weights=self.w)
        Np, Nm = Np.astype(float), Nm.astype(float)
        with numpy.errstate(invalid="ignore", divide="ignore"):
            A = (Np - Nm) / (Np + Nm)
            Aerr = numpy.sqrt(4 * Np * Nm / (Np + Nm) ** 3)
        return 0.5 * (e[1:] + e[:-1]), A, Aerr, Np, Nm
