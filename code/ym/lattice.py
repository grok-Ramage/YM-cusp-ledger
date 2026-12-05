"""SU(N) (N=2,3) pure-gauge Wilson-action Monte Carlo, numpy only.

Conventions
-----------
* Links U[mu, t, x, y, z] in SU(N), stored as complex (..., N, N) matrices.
  Direction mu=0 is the (Euclidean) time direction, extent Lt.
* Wilson action S = beta * sum_p (1 - (1/N) Re Tr U_p),  beta = 2N/g^2.
* Plaquette observable P = (1/N) Re Tr U_p.
* Update: heat-bath on SU(2) subgroups (Kennedy-Pendleton for the SU(2)
  sampling step; Cabibbo-Marinari embedding for SU(3)) followed by
  microcanonical overrelaxation.  Links of one direction on one checkerboard
  parity are updated simultaneously: their staples never contain each other.
"""
import numpy as np

# ---------------------------------------------------------------- helpers

def dag(m):
    return np.conj(np.swapaxes(m, -1, -2))


def shift(f, mu, s):
    """Field value at x + s*mu (periodic). f has lattice axes 0..3 first."""
    return np.roll(f, -s, axis=mu)


def quat_to_mat(a):
    """a[...,4] -> SU(2) matrix a0 + i a.sigma (unnormalised allowed)."""
    m = np.empty(a.shape[:-1] + (2, 2), dtype=np.complex128)
    m[..., 0, 0] = a[..., 0] + 1j * a[..., 3]
    m[..., 0, 1] = a[..., 2] + 1j * a[..., 1]
    m[..., 1, 0] = -a[..., 2] + 1j * a[..., 1]
    m[..., 1, 1] = a[..., 0] - 1j * a[..., 3]
    return m


def mat_to_quat(r):
    """Projection of an arbitrary 2x2 complex matrix onto R x SU(2) span."""
    a = np.empty(r.shape[:-2] + (4,))
    a[..., 0] = 0.5 * (r[..., 0, 0] + r[..., 1, 1]).real
    a[..., 1] = 0.5 * (r[..., 0, 1] + r[..., 1, 0]).imag
    a[..., 2] = 0.5 * (r[..., 0, 1] - r[..., 1, 0]).real
    a[..., 3] = 0.5 * (r[..., 0, 0] - r[..., 1, 1]).imag
    return a


def random_su2_quat(rng, shape):
    a = rng.normal(size=shape + (4,))
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def kp_sample_x0(rng, alpha):
    """Kennedy-Pendleton: sample x0 in [-1,1] with density
    sqrt(1-x0^2) exp(alpha x0), vectorised over alpha (all > 0)."""
    n = alpha.size
    x0 = np.empty(n)
    todo = np.arange(n)
    for _ in range(10000):
        if todo.size == 0:
            break
        al = alpha[todo]
        r1 = 1.0 - rng.random(todo.size)
        r2 = 1.0 - rng.random(todo.size)
        r3 = rng.random(todo.size)
        r4 = rng.random(todo.size)
        delta = (-np.log(r1) - np.log(r2) * np.cos(2 * np.pi * r3) ** 2) / al
        ok = r4 * r4 <= 1.0 - 0.5 * delta
        x0[todo[ok]] = 1.0 - delta[ok]
        todo = todo[~ok]
    if todo.size:
        raise RuntimeError("Kennedy-Pendleton did not converge")
    return x0


def su2_heatbath_element(rng, r, beta_eff):
    """Given 2x2 block r (M,2,2) of U*A, return g in SU(2) (M,2,2) drawn from
    dP(g) ~ exp(beta_eff * Re Tr(g r)) dg  (beta_eff = beta/N)."""
    a = mat_to_quat(r)
    k = np.linalg.norm(a, axis=-1)
    k = np.maximum(k, 1e-300)
    V = quat_to_mat(a / k[:, None])
    alpha = 2.0 * beta_eff * k          # weight exp(alpha * x0)
    x0 = kp_sample_x0(rng, alpha)
    # remaining components uniform on sphere of radius sqrt(1-x0^2)
    v = rng.normal(size=(x0.size, 3))
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    v *= np.sqrt(np.maximum(0.0, 1.0 - x0 * x0))[:, None]
    X = quat_to_mat(np.concatenate([x0[:, None], v], axis=1))
    return X @ dag(V)


def su2_overrelax_element(r):
    a = mat_to_quat(r)
    k = np.maximum(np.linalg.norm(a, axis=-1), 1e-300)
    Vd = dag(quat_to_mat(a / k[:, None]))
    return Vd @ Vd


def reunitarize(U):
    """Project to SU(N) (Gram-Schmidt rows + fix det)."""
    N = U.shape[-1]
    if N == 2:
        return quat_to_mat(mat_to_quat(U) / np.linalg.norm(mat_to_quat(U), axis=-1, keepdims=True))
    u0 = U[..., 0, :]
    u0 = u0 / np.linalg.norm(u0, axis=-1, keepdims=True)
    u1 = U[..., 1, :]
    u1 = u1 - np.sum(np.conj(u0) * u1, axis=-1, keepdims=True) * u0
    u1 = u1 / np.linalg.norm(u1, axis=-1, keepdims=True)
    u2 = np.conj(np.cross(u0, u1))
    return np.stack([u0, u1, u2], axis=-2)


class Lattice:
    def __init__(self, N, dims, beta, seed=0, start="cold", n_or=2):
        self.N = N
        self.dims = tuple(dims)  # (Lt, Lx, Ly, Lz)
        assert all(d % 2 == 0 for d in dims)
        self.beta = float(beta)
        self.n_or = n_or
        self.rng = np.random.default_rng(seed)
        shape = (4,) + self.dims
        if start == "cold":
            self.U = np.broadcast_to(np.eye(N, dtype=np.complex128), shape + (N, N)).copy()
        else:
            self.U = self.random_links(shape)
        g = np.indices(self.dims).sum(axis=0) % 2
        self.masks = [g == 0, g == 1]
        self.subgroups = [(0, 1)] if N == 2 else [(0, 1), (1, 2), (0, 2)]
        self.nsweep = 0

    def random_links(self, shape):
        if self.N == 2:
            return quat_to_mat(random_su2_quat(self.rng, shape))
        z = self.rng.normal(size=shape + (3, 3)) + 1j * self.rng.normal(size=shape + (3, 3))
        q, r = np.linalg.qr(z)
        d = np.diagonal(r, axis1=-2, axis2=-1)
        q = q * (d / np.abs(d))[..., None, :]
        det = np.linalg.det(q)
        q[..., :, 0] /= det[..., None]  # det -> 1 (keeps Haar up to phase fix)
        return reunitarize(q)

    # staple A such that the local action is -(beta/N) Re Tr(U_mu(x) A(x))
    def staple(self, mu):
        U = self.U
        A = np.zeros(self.dims + (self.N, self.N), dtype=np.complex128)
        for nu in range(4):
            if nu == mu:
                continue
            Unu_xpmu = shift(U[nu], mu, 1)
            Umu_xpnu = shift(U[mu], nu, 1)
            A += Unu_xpmu @ dag(Umu_xpnu) @ dag(U[nu])
            Unu_xpmu_mnu = shift(Unu_xpmu, nu, -1)
            Umu_xmnu = shift(U[mu], nu, -1)
            Unu_xmnu = shift(U[nu], nu, -1)
            A += dag(Unu_xpmu_mnu) @ dag(Umu_xmnu) @ Unu_xmnu
        return A

    def _update(self, kind):
        be = self.beta / self.N
        for mu in range(4):
            for m in self.masks:
                A = self.staple(mu)[m]
                Us = self.U[mu][m]
                R = Us @ A
                for (i, j) in self.subgroups:
                    idx = [i, j]
                    r = R[:, idx][:, :, idx]
                    if kind == "hb":
                        g = su2_heatbath_element(self.rng, r, be)
                    else:
                        g = su2_overrelax_element(r)
                    Us[:, idx, :] = g @ Us[:, idx, :]
                    R[:, idx, :] = g @ R[:, idx, :]
                self.U[mu][m] = Us

    def sweep(self):
        self._update("hb")
        for _ in range(self.n_or):
            self._update("or")
        self.nsweep += 1
        if self.nsweep % 10 == 0:
            self.U = reunitarize(self.U)

    # ------------------------------------------------------------ observables
    def plaquette_field(self, mu, nu):
        U = self.U
        P = U[mu] @ shift(U[nu], mu, 1) @ dag(shift(U[mu], nu, 1)) @ dag(U[nu])
        return np.trace(P, axis1=-2, axis2=-1).real / self.N

    def plaquette(self):
        s = 0.0
        for mu in range(4):
            for nu in range(mu + 1, 4):
                s += self.plaquette_field(mu, nu).mean()
        return s / 6.0

    def line(self, mu, R):
        L = self.U[mu].copy()
        for k in range(1, R):
            L = L @ shift(self.U[mu], mu, k)
        return L

    def wilson_loop_field(self, mu, nu, R, T, lines=None):
        """(1/N) Re Tr of R (along mu) x T (along nu) loop at every site."""
        Lmu = lines[(mu, R)] if lines else self.line(mu, R)
        Lnu = lines[(nu, T)] if lines else self.line(nu, T)
        W = Lmu @ shift(Lnu, mu, R) @ dag(shift(Lmu, nu, T)) @ dag(Lnu)
        return np.trace(W, axis1=-2, axis2=-1).real / self.N

    def polyakov_field_dir(self, mu):
        """(1/N) Tr of the product of links along direction mu (closing around the lattice),
        as a field over the 3 transverse directions.  mu = 0 equals polyakov_field()."""
        L = np.take(self.U[mu], 0, axis=mu).copy()
        for t in range(1, self.dims[mu]):
            L = L @ np.take(self.U[mu], t, axis=mu)
        return np.trace(L, axis1=-2, axis2=-1) / self.N

    def polyakov_field(self):
        """(1/N) Tr of the product of time links, field over spatial sites."""
        L = self.U[0][0].copy()
        for t in range(1, self.dims[0]):
            L = L @ self.U[0][t]
        return np.trace(L, axis1=-2, axis2=-1) / self.N
