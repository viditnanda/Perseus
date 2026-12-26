"""Drop-in replacement for the Python package ripser (ripser.py), computed by Perseus.

    from perseus.compat import ripser, Rips          # instead of: from ripser import ripser, Rips

The functions take the same arguments and return the same dictionary: 'dgms', 'cocycles', 'num_edges', 'dperm2all',
'idx_perm', 'r_cover'. Distances are rounded to 32-bit floats, as ripser.py does, so for a given distance matrix the
diagrams are identical, row by row when no two bars of a degree are born at the same distance (rows with equal births
may come in another order). A bar has many cocycles; the one returned can differ from ripser.py's.

Beyond ripser.py: coeff may be any prime below 2^62, or 'Q'. Over Q the cocycles have integer values, so they need no lifting
to define circular coordinates. Only numpy is required; scikit-learn or scipy is used for metrics not listed in
`ripser`, and persim for Rips.plot.

ripser.py is by Christopher Tralie and Nathaniel Saul, and Ripser by Ulrich Bauer; if this interface serves you, cite them too.
"""
import numbers
import warnings

import numpy as np

from ._perseus import _flag_f32, _rips_f32, cubical as _cubical

__all__ = ["Rips", "ripser", "lower_star_img", "correlation_to_distance", "get_greedy_perm"]


def _is_prime(p):
    if p < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if p % q == 0:
            return p == q
    d, s = p - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):       # a proof below 3.3e24
        x = pow(a, d, p)
        if x in (1, p - 1):
            continue
        for _ in range(s - 1):
            x = x * x % p
            if x == p - 1:
                break
        else:
            return False
    return True


def _check_coeff(coeff):
    if isinstance(coeff, str) and coeff.upper() == "Q":
        return "Q"
    if isinstance(coeff, numbers.Integral) and not isinstance(coeff, bool) and coeff < 2**62 and _is_prime(int(coeff)):
        return int(coeff)
    raise ValueError("coeff must be a prime number below 2^62, or 'Q', got {!r}".format(coeff))


def _euclidean(X, Y=None):
    """Distances between the rows of X and of Y (default X). |x|^2 + |y|^2 - 2 x.y is fast but loses digits when x and y are
    close to each other compared with their size, so those pairs are computed again from the differences."""
    same = Y is None
    c = X.mean(axis=0) if len(X) else 0.0
    X = X - c
    Y = X if same else Y - c
    xx = np.einsum("ij,ij->i", X, X)
    yy = xx if same else np.einsum("ij,ij->i", Y, Y)
    S = xx[:, None] + yy[None, :]
    D = X @ Y.T
    D *= -2.0
    D += S
    S *= 1e-6
    i, j = np.nonzero(D < S)
    if same:
        i, j = i[i < j], j[i < j]
    for a in range(0, len(i), 1 << 16):
        p, q = i[a : a + (1 << 16)], j[a : a + (1 << 16)]
        d = X[p] - Y[q]
        D[p, q] = np.einsum("ij,ij->i", d, d)
        if same:
            D[q, p] = D[p, q]
    if same:
        np.fill_diagonal(D, 0.0)
    return np.sqrt(D, out=D)


def _pairwise(X, metric, Y=None):
    """What sklearn.metrics.pairwise_distances(X, Y, metric=metric) returns"""
    if isinstance(metric, str) and metric == "precomputed":
        if Y is not None:
            raise ValueError("metric='precomputed' takes no second set of points")
        return X
    X = np.asarray(X)
    if X.ndim != 2:
        raise ValueError("Expected 2D array, got {}D array instead".format(X.ndim))
    if callable(metric):
        A, B = X, X if Y is None else np.asarray(Y)
        D = np.zeros((len(A), len(B)))
        for i in range(len(A)):
            for j in range(i if Y is None else 0, len(B)):
                D[i, j] = metric(A[i], B[j])
                if Y is None:
                    D[j, i] = D[i, j]
        return D
    X = X.astype(np.float64)
    Z = None if Y is None else np.asarray(Y, dtype=np.float64)
    if not np.isfinite(X).all():
        raise ValueError("Input X contains NaN or infinity")
    if metric in ("euclidean", "l2"):
        return _euclidean(X, Z)
    if metric in ("manhattan", "cityblock", "l1", "chebyshev"):
        B = X if Z is None else Z
        red = np.max if metric == "chebyshev" else np.sum
        return np.stack([red(np.abs(B - x), axis=1) for x in X]) if len(X) and X.shape[1] else np.zeros((len(X), len(B)))
    if metric == "cosine":
        def unit(A):
            n = np.sqrt(np.einsum("ij,ij->i", A, A))
            n[n == 0] = 1.0
            return A / n[:, None]
        U = unit(X)
        D = 1.0 - U @ (U if Z is None else unit(Z)).T
        np.clip(D, 0, 2, out=D)
        if Z is None:
            np.fill_diagonal(D, 0.0)
        return D
    try:
        from sklearn.metrics.pairwise import pairwise_distances
        return pairwise_distances(X, Z, metric=metric)
    except ImportError:
        pass
    try:
        from scipy.spatial.distance import cdist
    except ImportError:
        raise ImportError("metric={!r} needs scikit-learn or scipy".format(metric)) from None
    return cdist(X, X if Z is None else Z, metric=metric)


def get_greedy_perm(X, n_perm=None, distance_matrix=False, metric="euclidean"):
    """Furthest point sampling: start from the first point and keep adding the point furthest from those chosen.

    Returns (idx_perm, lambdas, dperm2all): the chosen indices, the covering radius after each choice, and the
    distances from the chosen points to all points."""
    n_perm = n_perm or X.shape[0]
    X = np.asarray(X)
    row = (lambda i: X[i, :]) if distance_matrix else (lambda i: _pairwise(X, metric, X[i : i + 1])[:, 0])

    def from_point(i):
        d = np.array(row(i), dtype=np.float64)
        d[i] = 0.0
        return d

    idx, lambdas = np.zeros(n_perm, dtype=np.int64), np.zeros(n_perm)
    ds = from_point(0)
    rows = [ds]
    for i in range(1, n_perm):
        idx[i] = np.argmax(ds)
        lambdas[i - 1] = ds[idx[i]]
        rows.append(from_point(idx[i]))
        ds = np.minimum(ds, rows[-1])
    lambdas[-1] = np.max(ds)
    return idx, lambdas, np.array(rows)


def _coo(dm):
    """(i, j, value) of a scipy sparse matrix, or of a dense one"""
    if hasattr(dm, "tocoo"):
        m = dm.tocoo()
        return np.asarray(m.row, dtype=np.int64), np.asarray(m.col, dtype=np.int64), np.asarray(m.data, dtype=np.float32)
    i, j = np.nonzero(dm)
    return i, j, np.asarray(dm[i, j], dtype=np.float32)


def _solve(dm, n, maxdim, thresh, coeff, do_cocycles):
    """-> (result of perseus, number of edges)"""
    cocycles = list(range(1, maxdim + 1)) if do_cocycles else False
    thresh = float(np.float32(thresh))
    if hasattr(dm, "tocoo") or np.any(np.diagonal(dm) != 0):
        # the diagonal holds the births of the vertices; entries that are not stored are not edges
        i, j, v = _coo(dm)
        births = np.zeros(n)
        births[i[i == j]] = v[i == j]
        keep = (i < j) & (v <= thresh)
        i, j, v = i[keep], j[keep], v[keep].astype(np.float64)
        low = np.maximum(births[i], births[j])
        if np.any(v < low):
            warnings.warn("Some edges enter before one of their vertices; they are moved to the birth of the later one.")
            v = np.maximum(v, low)
        return _flag_f32(i, j, v, births, maxdim, coeff, cocycles), len(i)
    # edge collapse pays in high degrees and on large thresholded inputs, not for a full run through H2 or on few points
    off = n <= 130 or (maxdim == 2 and thresh == np.inf)
    res = _rips_f32(dm, maxdim, thresh, coeff, cocycles, "off" if off else "auto")
    return res, res["num_edges"]


def ripser(X, maxdim=1, thresh=np.inf, coeff=2, distance_matrix=False, do_cocycles=False, metric="euclidean", n_perm=None):
    """Vietoris-Rips persistence diagrams of X, with the interface of ripser.py.

    X: points, one per row; with distance_matrix=True a square distance matrix, dense or scipy.sparse. In a sparse
        matrix the entries that are not stored are not edges. A non-zero diagonal gives the births of the vertices.
    maxdim: the largest homology degree computed.
    thresh: the largest distance used. By default everything that matters: the enclosing radius.
    coeff: a prime, or 'Q'.
    do_cocycles: also return a cocycle for every bar of degree >= 1.
    metric: 'euclidean' ('l2'), 'manhattan' ('l1', 'cityblock'), 'chebyshev', 'cosine', 'precomputed', a function of two
        rows, or any name scikit-learn or scipy knows (then one of them must be installed).
    n_perm: use only this many points, chosen by furthest point sampling.

    Returns a dict with
        dgms: for each degree an (m, 2) array of births and deaths;
        cocycles: for each degree a list parallel to dgms of (m, d + 2) arrays: the vertices of a simplex, largest first,
            then the value of the cocycle on it. Empty in degree 0, and when do_cocycles is False;
        num_edges, dperm2all (the distances used), idx_perm (the points used), r_cover (their covering radius).
    """
    coeff = _check_coeff(coeff)
    if not hasattr(X, "tocoo"):
        X = np.asarray(X)
    if len(X.shape) != 2:
        raise ValueError("X must be a 2D array")
    if distance_matrix:
        if X.shape[0] != X.shape[1]:
            raise ValueError("Distance matrix is not square")
    elif X.shape[0] == X.shape[1]:
        warnings.warn("The input matrix is square, but the distance_matrix flag is off.  "
                      "Did you mean to indicate that this was a distance matrix?")
    elif X.shape[0] < X.shape[1]:
        warnings.warn("The input point cloud has more columns than rows; did you mean to transpose?")
    n = X.shape[0]
    if n_perm:
        if distance_matrix and hasattr(X, "tocoo"):
            raise ValueError("Greedy permutation is not supported for sparse distance matrices")
        if n_perm > n:
            raise ValueError("Number of points in greedy permutation is greater than number of points in the point cloud")
        if n_perm < 0:
            raise ValueError("Should be a strictly positive number of points in the greedy permutation")

    idx_perm, r_cover, sub = np.arange(n), 0.0, bool(n_perm) and n_perm < n
    if sub:
        idx_perm, lambdas, dperm2all = get_greedy_perm(X, n_perm=n_perm, distance_matrix=distance_matrix, metric=metric)
        r_cover = lambdas[-1]
        dm = dperm2all[:, idx_perm]
    else:
        dm = dperm2all = X if distance_matrix else _pairwise(X, metric)

    res, num_edges = _solve(dm, dm.shape[0], maxdim, thresh, coeff, do_cocycles)
    dgms, cocycles = [], []
    for d, bars in enumerate(res["barcode"]):
        # the order of ripser.py: degree 0 by death, the other degrees by decreasing birth
        order = np.lexsort((bars[:, 0], bars[:, 1])) if d == 0 else np.argsort(-bars[:, 0], kind="stable")
        dgms.append(bars[order])
        cocycles.append([])
        if d == 0 or not do_cocycles:
            continue
        found = res["cocycles"][d]
        for i in order:
            cells, value = found[i]["cells"], found[i]["coefficients"]
            if isinstance(value, list):                             # over Q, integers beyond 64 bits
                c = np.empty((len(cells), d + 2), dtype=object)
            else:
                c = np.empty((len(cells), d + 2), dtype=np.int64)
            c[:, :-1] = idx_perm[cells[:, ::-1]] if sub else cells[:, ::-1]
            c[:, -1] = value
            cocycles[d].append(c)
    for _ in range(maxdim + 1 - len(dgms)):
        dgms.append(np.zeros((0, 2)))
        cocycles.append([])
    return {"dgms": dgms, "cocycles": cocycles, "num_edges": num_edges, "dperm2all": dperm2all, "idx_perm": idx_perm, "r_cover": r_cover}


def lower_star_img(img):
    """Degree 0 diagram of the sublevel sets of a 2D image, pixels being joined to their 8 neighbours."""
    img = np.asarray(img)
    if img.ndim != 2:
        raise ValueError("img must be a 2D array")
    bars = _cubical(img.astype(np.float32).astype(np.float64), maxdim=0, coeff=2)["barcode"][0]
    return bars[np.lexsort((bars[:, 0], bars[:, 1]))]


def correlation_to_distance(C, check_input=True):
    """The metric sqrt(2 (1 - C)) of a correlation matrix C (distances between unit vectors with these inner products)."""
    C = np.asarray(C, dtype=float)
    if check_input:
        if C.ndim != 2:
            raise ValueError("Input must be a 2D matrix, got a {}D array instead.".format(C.ndim))
        if C.shape[0] != C.shape[1]:
            raise ValueError("Matrix must be square (n x n), got shape {}.".format(C.shape))
        if not np.allclose(C, C.T, rtol=1e-5, atol=1e-5):
            raise ValueError("Matrix must be symmetric")
        if np.any(np.abs(C) > 1.05):
            raise ValueError("Values are significantly outside the valid correlation bounds [-1,1]. Is this a covariance matrix?")
        if np.any(np.abs(C) > 1.0):
            warnings.warn("Some values are slightly outside [-1,1] and have been clipped.", RuntimeWarning)
        if not np.allclose(np.diag(C), 1.0, atol=1e-3):
            warnings.warn("The diagonal deviates from 1.0. Ensure this is a correlation matrix.", RuntimeWarning)
    D = np.sqrt(2.0 * (1.0 - np.clip(C, -1.0, 1.0)))
    np.fill_diagonal(D, 0.0)
    return D


class Rips:
    """The same with a scikit-learn style interface: Rips(maxdim=2).fit_transform(X) returns the diagrams. After it, dgms_,
    cocycles_, num_edges_, dperm2all_, idx_perm_ and r_cover_ hold the entries of the dict that `ripser` returns."""

    _names = ("maxdim", "thresh", "coeff", "do_cocycles", "n_perm", "verbose")

    def __init__(self, maxdim=1, thresh=np.inf, coeff=2, do_cocycles=False, n_perm=None, verbose=True):
        self.maxdim, self.thresh, self.coeff = maxdim, thresh, coeff
        self.do_cocycles, self.n_perm, self.verbose = do_cocycles, n_perm, verbose
        self.dgms_ = self.cocycles_ = self.dperm2all_ = self.metric_ = self.num_edges_ = self.idx_perm_ = None
        self.r_cover_ = 0.0
        if verbose:
            print("Rips(maxdim={}, thresh={}, coeff={}, do_cocycles={}, n_perm = {}, verbose={})".format(
                maxdim, thresh, coeff, do_cocycles, n_perm, verbose))

    def get_params(self, deep=True):
        return {k: getattr(self, k) for k in self._names}

    def set_params(self, **params):
        for k, v in params.items():
            if k not in self._names:
                raise ValueError("Invalid parameter {!r}".format(k))
            setattr(self, k, v)
        return self

    def fit(self, X, y=None, distance_matrix=False, metric="euclidean"):
        self.transform(X, distance_matrix, metric)
        return self

    def transform(self, X, distance_matrix=False, metric="euclidean"):
        r = ripser(X, maxdim=self.maxdim, thresh=self.thresh, coeff=self.coeff, do_cocycles=self.do_cocycles,
                   distance_matrix=distance_matrix, metric=metric, n_perm=self.n_perm)
        self.dgms_, self.cocycles_, self.num_edges_ = r["dgms"], r["cocycles"], r["num_edges"]
        self.dperm2all_, self.idx_perm_, self.r_cover_, self.metric_ = r["dperm2all"], r["idx_perm"], r["r_cover"], metric
        return self.dgms_

    def fit_transform(self, X, distance_matrix=False, metric="euclidean"):
        return self.transform(X, distance_matrix, metric)

    def plot(self, diagrams=None, *args, **kwargs):
        """persim.plot_diagrams of the given diagrams, or of those computed last"""
        import persim
        persim.plot_diagrams(self.dgms_ if diagrams is None else diagrams, *args, **kwargs)
