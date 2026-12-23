import numpy as np, sys
def write(fn, X):
    with open(fn, 'wb') as f: f.write(np.int64(X.shape[0]).tobytes()); f.write(np.int64(X.shape[1]).tobytes()); f.write(np.ascontiguousarray(X, dtype=np.float64).tobytes())
def data(kind, n, d, seed=1):
    r = np.random.default_rng(seed)
    if kind == 'uniform': return r.random((n, d))
    if kind == 'grid':             # integer lattice {0..m-1}^d with m^d closest to n (maximally degenerate)
        m = max(2, int(round(n ** (1.0 / d)))); g = np.indices([m] * d).reshape(d, -1).T.astype(float); return g
    if kind == 'sphere':           # S^{d-1} in R^d with noise
        X = r.normal(size=(n, d)); X /= np.linalg.norm(X, axis=1)[:, None]; return X + 0.02 * r.normal(size=(n, d))
    if kind == 'torus':            # flat torus S1 x S1 in R^4, padded to R^d, random rotation
        a, b = r.random(n) * 2 * np.pi, r.random(n) * 2 * np.pi
        X = np.zeros((n, d)); X[:, 0], X[:, 1], X[:, 2], X[:, 3] = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
        Q, _ = np.linalg.qr(r.normal(size=(d, d))); return X @ Q + 0.01 * r.normal(size=(n, d))
if __name__ == '__main__':
    kind, n, d, fn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = data(kind, n, d); write(fn, X); np.save(fn.replace('.bin', '.npy'), X)
