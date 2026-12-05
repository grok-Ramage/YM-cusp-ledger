"""Statistics helpers: autocorrelation, block bootstrap, curvature fits."""
import numpy as np


def tau_int(x, c=6.0):
    """Integrated autocorrelation time with Madras-Sokal automatic window."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    if n < 10 or np.var(x) == 0:
        return 0.5
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    tau = 0.5
    for W in range(1, n // 2):
        tau += acf[W]
        if W >= c * tau:
            break
    return max(tau, 0.5)


def block_indices(n, nblock, rng):
    """Resampled configuration indices using non-overlapping blocks."""
    nb = n // nblock
    starts = rng.integers(0, nb, size=nb) * nblock
    return (starts[:, None] + np.arange(nblock)[None, :]).ravel()


def bootstrap(fn, n, nblock, nboot=200, seed=12345, partial=False):
    """Block bootstrap std of fn(idx).  partial=True: vector-valued fn whose components may individually be
    NaN; each component's error is the std over the resamples where *it* is finite (NaN if fewer than 3)."""
    rng = np.random.default_rng(seed)
    if partial:
        vals = np.array([np.atleast_1d(fn(block_indices(n, nblock, rng))) for _ in range(nboot)], float)
        out = np.full(vals.shape[1], np.nan)
        for k in range(vals.shape[1]):
            col = vals[np.isfinite(vals[:, k]), k]
            if len(col) >= 3:
                out[k] = np.std(col, ddof=1)
        return out
    vals = []
    for _ in range(nboot):
        v = fn(block_indices(n, nblock, rng))
        if v is not None and np.all(np.isfinite(v)):
            vals.append(v)
    if len(vals) > 2:
        return np.std(np.array(vals), axis=0, ddof=1)
    v0 = fn(np.arange(n))
    return np.full(np.shape(v0), np.nan) if np.ndim(v0) else np.nan


def curvature_from_hist(centers, counts, width_sigma=0.5, sigma=None, mean=None):
    """Fit V(x) = -log(counts) to c0 + c1 x + (a/2) x^2 for |x| < width_sigma*sigma,
    x measured from `mean`. Weighted LSQ (Poisson: var(log n) ~ 1/n).
    Returns (a, sigma, mean)."""
    counts = np.asarray(counts, float)
    tot = counts.sum()
    if tot <= 0:
        return np.nan, np.nan, np.nan
    if mean is None:
        mean = np.sum(centers * counts) / tot
    if sigma is None:
        sigma = np.sqrt(np.sum((centers - mean) ** 2 * counts) / tot)
    x = centers - mean
    sel = (np.abs(x) < width_sigma * sigma) & (counts > 0)
    if sel.sum() < 4:
        return np.nan, sigma, mean
    y = -np.log(counts[sel]); w = counts[sel]
    X = np.vstack([np.ones(sel.sum()), x[sel], 0.5 * x[sel] ** 2]).T
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    return coef[2], sigma, mean


def curvature_from_samples(s, center=0.0, width_sigma=0.8, nbins_per_sigma=6):
    """Curvature of -log density of 1D samples at `center` via histogram fit."""
    s = np.asarray(s, float)
    sigma = np.sqrt(np.mean((s - center) ** 2))
    if sigma == 0:
        return np.nan, 0.0
    h = sigma / nbins_per_sigma
    edges = center + h * (np.arange(-int(4 * nbins_per_sigma), int(4 * nbins_per_sigma) + 1) + 0.5)
    edges = np.concatenate([[center - 1e9], edges, [center + 1e9]]) if False else edges
    cnt, e = np.histogram(s, edges)
    c = 0.5 * (e[1:] + e[:-1])
    a, _, _ = curvature_from_hist(c, cnt, width_sigma=width_sigma, sigma=sigma, mean=center)
    return a, sigma


def curvature_2d(z, width_sigma=0.8, nb=6):
    """Isotropic curvature of -log density of complex samples z at the origin.
    Fit c0 + (a/2)|z|^2 over |z| < width*sigma_c (sigma_c^2 = <|z|^2>/2)."""
    sig = np.sqrt(np.mean(np.abs(z) ** 2) / 2)
    if sig == 0:
        return np.nan, 0.0
    h = sig / nb
    n = int(4 * nb)
    edges = h * (np.arange(-n, n + 1) + 0.5)
    H, ex, ey = np.histogram2d(z.real, z.imag, [edges, edges])
    cx = 0.5 * (ex[1:] + ex[:-1]); cy = 0.5 * (ey[1:] + ey[:-1])
    X, Y = np.meshgrid(cx, cy, indexing="ij")
    r2 = X ** 2 + Y ** 2
    sel = (r2 < (width_sigma * sig) ** 2) & (H > 0)
    if sel.sum() < 5:
        return np.nan, sig
    y = -np.log(H[sel]); w = H[sel]
    A = np.vstack([np.ones(sel.sum()), X[sel], Y[sel], 0.5 * r2[sel]]).T
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(A * sw[:, None], y * sw, rcond=None)
    return coef[3], sig


# ---------------------------------------------------------------------------------------------
# Fixed-origin curvature and shape diagnostics (added after the "sample-centred => a>0 is
# near-automatic" objection).  The origin x0 is supplied by the caller and must be chosen
# independently of the sample (symmetry point, Haar mean, strong-coupling prediction).
# ---------------------------------------------------------------------------------------------
def hist_moments(centers, counts):
    """mean, sigma, skewness, excess kurtosis of a binned distribution."""
    counts = np.asarray(counts, float)
    tot = counts.sum()
    if tot <= 0:
        return (np.nan,) * 4
    m = np.sum(centers * counts) / tot
    d = centers - m
    m2 = np.sum(d ** 2 * counts) / tot
    s = np.sqrt(m2)
    if s == 0:
        return m, 0.0, np.nan, np.nan
    return m, s, np.sum(d ** 3 * counts) / tot / s ** 3, np.sum(d ** 4 * counts) / tot / s ** 4 - 3.0


def mode_info(centers, counts, mean, sigma):
    """Smoothed-histogram mode and number of significant maxima.
    Smoothing: Gaussian kernel of width max(3 bins, 0.1 sigma).  A maximum counts if its prominence
    exceeds 5% of the global maximum.  The histogram is zero-padded at both ends because the
    observable is bounded (so a maximum at the edge of the support is a genuine maximum).
    Returns (mode, (mode-mean)/sigma, n_maxima)."""
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    counts = np.asarray(counts, float)
    if counts.sum() <= 0 or not np.isfinite(sigma) or sigma == 0:
        return np.nan, np.nan, 0
    dx = centers[1] - centers[0]
    ks = max(3.0, 0.1 * sigma / dx)
    pad = int(6 * ks) + 2
    h = gaussian_filter1d(np.concatenate([np.zeros(pad), counts, np.zeros(pad)]), ks)
    pk, _ = find_peaks(h, prominence=0.05 * h.max())
    mode = centers[np.argmax(h[pad:pad + len(counts)])]
    return mode, (mode - mean) / sigma, len(pk)


def curvature_fixed_origin(centers, counts, x0, width_sigma=0.5, min_counts=1000, min_bins=4, enforce_support=True):
    """a = V''(x0), V = -log(counts), fitted as c0 + c1 (x-x0) + (a/2)(x-x0)^2 over |x-x0| < width*sigma
    (sigma = sample standard deviation, used only as a length scale).  x0 is NOT taken from the sample.
    Returns (a, sigma, n_in_window).  a = NaN if the window holds fewer than `min_counts` entries or
    `min_bins` populated bins (x0 too far out in a tail to say anything), or if the window
    |x-x0| < width*sigma extends beyond the support of the histogram (fixed a priori, not tuned)."""
    counts = np.asarray(counts, float)
    m, sigma, _, _ = hist_moments(centers, counts)
    if not np.isfinite(sigma) or sigma == 0:
        return np.nan, sigma, 0
    dx = centers[1] - centers[0]
    lo, hi = centers[0] - dx / 2, centers[-1] + dx / 2      # bounds of the support (the histogram range)
    if enforce_support and (x0 - width_sigma * sigma < lo or x0 + width_sigma * sigma > hi):
        return np.nan, sigma, 0.0    # window would leave the physical domain of x (e.g. origin >= 1): undefined
    x = centers - x0
    sel = (np.abs(x) < width_sigma * sigma) & (counts > 0)
    nin = counts[sel].sum()
    if sel.sum() < min_bins or nin < min_counts:
        return np.nan, sigma, nin
    y = -np.log(counts[sel]); w = counts[sel]
    X = np.vstack([np.ones(sel.sum()), x[sel], 0.5 * x[sel] ** 2]).T
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    return coef[2], sigma, nin
