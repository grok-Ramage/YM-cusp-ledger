"""SU(2) Wilson action + Polyakov-loop source, numba, single thread per chain.

Action (weight exp(-S)):
    S = beta * sum_p (1 - 1/2 Re Tr U_p)  -  h * sum_x P(x),   P(x) = 1/2 Tr prod_t U_0(t, x)
P(x) is normalised exactly like Lattice.polyakov_field() in lattice.py (1/N Tr, N = 2, real for SU(2)).

Links are quaternions a = (a0, a1, a2, a3), U = a0 + i a.sigma, 1/2 Tr U = a0.
Every temporal link U_0(t, x) appears in P(x) once, so its conditional weight is
    exp( 1/2 Re Tr[U (beta A + h Q)] ),   Q = U_0(t+1,x) ... U_0(t-1,x)  (the rest of the line, cyclic)
where A is the usual staple sum.  beta A + h Q is a sum of SU(2) elements, i.e. k V with k >= 0 and V in SU(2),
so (beta = 0 allowed) the Kennedy-Pendleton heat-bath and the overrelaxation step are exact for the combined staple.
NOTE: the source enters the conditional of the temporal link on EVERY time slice (P(x) depends on all Nt temporal
links at x), not only on one fixed slice.  Links are updated one at a time in a fixed sequential order, so no two
links whose conditionals depend on each other are ever updated simultaneously (Q_t contains U_0(t+2) for Nt = 4,
which a checkerboard update would break).
"""
import numpy as np
from numba import njit


@njit(cache=True, inline="always")
def qmul(a, b, out):
    a0, a1, a2, a3 = a[0], a[1], a[2], a[3]
    b0, b1, b2, b3 = b[0], b[1], b[2], b[3]
    out[0] = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3
    # vector part: a0 b + b0 a - a x b
    out[1] = a0 * b1 + b0 * a1 - (a2 * b3 - a3 * b2)
    out[2] = a0 * b2 + b0 * a2 - (a3 * b1 - a1 * b3)
    out[3] = a0 * b3 + b0 * a3 - (a1 * b2 - a2 * b1)


@njit(cache=True, inline="always")
def qdag(a, out):
    out[0] = a[0]; out[1] = -a[1]; out[2] = -a[2]; out[3] = -a[3]


def neighbours(Nt, Ns):
    dims = (Nt, Ns, Ns, Ns)
    n = Nt * Ns ** 3
    idx = np.arange(n).reshape(dims)
    up = np.empty((4, n), np.int64); dn = np.empty((4, n), np.int64)
    for mu in range(4):
        up[mu] = np.roll(idx, -1, axis=mu).ravel()
        dn[mu] = np.roll(idx, 1, axis=mu).ravel()
    return up, dn


@njit(cache=True)
def seed_rng(s):
    np.random.seed(s)


@njit(cache=True)
def kp_x0(alpha):
    """Kennedy-Pendleton: x0 in [-1,1] with density sqrt(1-x0^2) exp(alpha x0)."""
    if alpha < 1e-8:
        # (practically unreachable) Haar: x0 has density sqrt(1-x^2): sample a uniform 4-vector
        v = np.random.normal(0.0, 1.0, 4)
        return v[0] / np.sqrt(np.sum(v * v))
    while True:
        r1 = 1.0 - np.random.random(); r2 = 1.0 - np.random.random()
        r3 = np.random.random(); r4 = np.random.random()
        c = np.cos(2.0 * np.pi * r3)
        delta = (-np.log(r1) - np.log(r2) * c * c) / alpha
        if r4 * r4 <= 1.0 - 0.5 * delta:
            return 1.0 - delta


@njit(cache=True)
def staple(U, s, mu, up, dn, A, t1, t2, t3):
    A[:] = 0.0
    for nu in range(4):
        if nu == mu:
            continue
        sp = up[mu, s]; sn = up[nu, s]; smn = dn[nu, s]; spmn = dn[nu, sp]
        # U_nu(s+mu) U_mu(s+nu)^+ U_nu(s)^+
        qdag(U[sn, mu], t1); qmul(U[sp, nu], t1, t2); qdag(U[s, nu], t1); qmul(t2, t1, t3)
        A += t3
        # U_nu(s+mu-nu)^+ U_mu(s-nu)^+ U_nu(s-nu)
        qdag(U[spmn, nu], t1); qdag(U[smn, mu], t2); qmul(t1, t2, t3); qmul(t3, U[smn, nu], t1)
        A += t1


@njit(cache=True)
def line_rest(U, s, Nt, up, Q, t1):
    """Q = U_0(s+1) U_0(s+2) ... U_0(s+Nt-1) so that P(x) = (U_0(s) Q)_0."""
    s1 = up[0, s]
    Q[:] = U[s1, 0]
    for k in range(Nt - 2):
        s1 = up[0, s1]
        qmul(Q, U[s1, 0], t1)
        Q[:] = t1


@njit(cache=True)
def sweep(U, beta, h, nor, Nt, up, dn):
    n = U.shape[0]
    A = np.empty(4); Q = np.empty(4); t1 = np.empty(4); t2 = np.empty(4); t3 = np.empty(4)
    V = np.empty(4); X = np.empty(4)
    for it in range(1 + nor):
        for mu in range(4):
            for s in range(n):
                staple(U, s, mu, up, dn, A, t1, t2, t3)
                A *= beta
                if mu == 0 and h != 0.0:
                    line_rest(U, s, Nt, up, Q, t1)
                    A += h * Q
                # combined staple A = beta*A_plaq + h*Q; local weight exp(1/2 Re Tr(U A)) = exp(k (U V)_0)
                k = np.sqrt(A[0] ** 2 + A[1] ** 2 + A[2] ** 2 + A[3] ** 2)
                if k < 1e-300:
                    # zero combined staple (only possible at beta = 0, h-free link): heat-bath = Haar draw
                    if it == 0:
                        while True:
                            for c in range(4):
                                X[c] = np.random.normal(0.0, 1.0)
                            nn = np.sqrt(X[0] ** 2 + X[1] ** 2 + X[2] ** 2 + X[3] ** 2)
                            if nn > 1e-12:
                                break
                        U[s, mu, :] = X / nn
                    continue
                V[:] = A / k
                if it == 0:
                    x0 = kp_x0(k)
                    r = np.sqrt(max(0.0, 1.0 - x0 * x0))
                    # uniform direction
                    while True:
                        u1 = 2.0 * np.random.random() - 1.0; u2 = 2.0 * np.random.random() - 1.0
                        u3 = 2.0 * np.random.random() - 1.0
                        nn = u1 * u1 + u2 * u2 + u3 * u3
                        if 1e-12 < nn <= 1.0:
                            break
                    nn = np.sqrt(nn)
                    X[0] = x0; X[1] = r * u1 / nn; X[2] = r * u2 / nn; X[3] = r * u3 / nn
                    qdag(V, t1); qmul(X, t1, t2)          # U = X V^+
                    U[s, mu, :] = t2
                else:
                    # overrelaxation: U -> V^+ U^+ V^+ (keeps Re Tr(U A) fixed)
                    qdag(V, t1); qdag(U[s, mu], t2); qmul(t1, t2, t3); qmul(t3, t1, t2)
                    U[s, mu, :] = t2
    # reunitarise (guards rounding drift)
    for s in range(n):
        for mu in range(4):
            nrm = np.sqrt(np.sum(U[s, mu] ** 2))
            U[s, mu, :] /= nrm


@njit(cache=True)
def plaquette(U, up):
    n = U.shape[0]
    t1 = np.empty(4); t2 = np.empty(4); t3 = np.empty(4)
    tot = 0.0
    for s in range(n):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                # U_mu(s) U_nu(s+mu) U_mu(s+nu)^+ U_nu(s)^+
                qmul(U[s, mu], U[up[mu, s], nu], t1)
                qdag(U[up[nu, s], mu], t2); qmul(t1, t2, t3)
                qdag(U[s, nu], t2); qmul(t3, t2, t1)
                tot += t1[0]
    return tot / (6.0 * n)


@njit(cache=True)
def polyakov_sites(U, Nt, up):
    n = U.shape[0]; ns = n // Nt
    out = np.empty(ns)
    Q = np.empty(4); t1 = np.empty(4)
    for s in range(ns):          # sites with t = 0 are the first Ns^3 indices (t is the slowest axis)
        line_rest(U, s, Nt, up, Q, t1)
        qmul(U[s, 0], Q, t1)
        out[s] = t1[0]
    return out


@njit(cache=True)
def plaquette_planes(U, up):
    """(spatial-temporal average, spatial-spatial average)."""
    n = U.shape[0]
    t1 = np.empty(4); t2 = np.empty(4); t3 = np.empty(4)
    ts = 0.0; ss = 0.0
    for s in range(n):
        for mu in range(4):
            for nu in range(mu + 1, 4):
                qmul(U[s, mu], U[up[mu, s], nu], t1)
                qdag(U[up[nu, s], mu], t2); qmul(t1, t2, t3)
                qdag(U[s, nu], t2); qmul(t3, t2, t1)
                if mu == 0:
                    ts += t1[0]
                else:
                    ss += t1[0]
    return ts / (3.0 * n), ss / (3.0 * n)


class SU2Source:
    def __init__(self, Nt, Ns, beta, h, seed, start="cold", nor=2):
        self.Nt, self.Ns, self.beta, self.h, self.nor = Nt, Ns, float(beta), float(h), nor
        self.up, self.dn = neighbours(Nt, Ns)
        n = Nt * Ns ** 3
        seed_rng(int(seed))
        rng = np.random.default_rng(seed)
        if start == "cold":
            self.U = np.zeros((n, 4, 4)); self.U[:, :, 0] = 1.0
        else:
            a = rng.normal(size=(n, 4, 4)); self.U = a / np.linalg.norm(a, axis=-1, keepdims=True)

    def sweep(self):
        sweep(self.U, self.beta, self.h, self.nor, self.Nt, self.up, self.dn)

    def plaquette(self):
        return plaquette(self.U, self.up)

    def polyakov(self):
        return polyakov_sites(self.U, self.Nt, self.up).mean()
