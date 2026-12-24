"""Best fits of the original Tractor (dstndstn/tractor) to the scenes of a reference file, rewritten into it.

    tractor_reference.py tests/fixtures/tractor_reference.npz

Run it where the original is installed, e.g. in the Legacy Surveys' image (docker.io/legacysurvey/legacypipe). The file holds
scenes of ShapePipe's Tractor photometry: pixels, inverse variances, PSF, sources and starting parameters. The original draws
the galaxies here, and its derivatives and our priors lead a bounded Levenberg-Marquardt fit to the minimum. Written back are
the target's fluxes (`flux`), their variances with every parameter free (`flux_var`), and its shape (`theta`)."""
import sys

import numpy as np
from tractor import Image, Tractor, Catalog, PixPos, NullWCS, ConstantSky, Fluxes, LinearPhotoCal, ParamList
from tractor.psf import PixelizedPSF
from tractor.sersic import SersicGalaxy, SersicIndex
from tractor.galaxy import disable_galaxy_cache
from tractor.smarter_dense_optimizer import SmarterDenseOptimizer

BANDS, SIG = "ugriz", (1.0, 1.0, 1.5, 1.5, 0.25, 0.25)
NP = 6 + len(BANDS)


class Shape(ParamList):
    """Our parameters: log of the circularized half-light radius in pixels, and g1, g2.  A pixel is one degree, so that positions in pixels have unit derivatives."""
    getName = staticmethod(lambda: "Shape")
    getNamedParams = staticmethod(lambda: dict(logre=0, e1=1, e2=2))

    def __init__(self, *a):
        super().__init__(*a)
        self.stepsizes, self.maxstep = [0.01] * 3, [1.0, 0.1, 0.1]
        self.lowers, self.uppers = [np.log(0.02), -0.9, -0.9], [np.log(120.0), 0.9, 0.9]

    def getAllStepSizes(self, *a, **k):
        return [0.01, 0.01 if self.e1 <= 0 else -0.01, 0.01 if self.e2 <= 0 else -0.01]

    def isLegal(self):
        return self.e1**2 + self.e2**2 <= 0.9**2 * (1 + 1e-6)

    @property
    def re(self):
        e = min(np.hypot(self.e1, self.e2), 0.9999)
        return np.exp(self.logre) * np.sqrt((1 + e) / (1 - e))

    def getRaDecBasis(self):
        g = self.e1**2 + self.e2**2
        return np.exp(self.logre) / np.sqrt(max(1 - g, 1e-3)) * np.array([[1 + self.e1, self.e2], [self.e2, 1 - self.e1]])


class Index(SersicIndex):
    mu = None

    def __init__(self, val=0):
        super().__init__(val)
        self.lower, self.upper, self.maxstep = 0.5, 6.0, 0.25

    def getLogPrior(self):
        return (0.0 if self.mu is None else -0.5 * ((self.val - self.mu) / SIG[3]) ** 2) if self.isLegal() else -np.inf

    def getLogPriorDerivatives(self):
        return None if self.mu is None else ([[0]], [0], [[1 / SIG[3]]], [[-(self.val - self.mu) / SIG[3]]], [[self.mu]])


def build(z, i):
    act = np.flatnonzero(z["active"][i])
    S = z["data"].shape[-1]
    x0, y0, start = z["x0"][i][act].astype(float), z["y0"][i][act].astype(float), z["theta0"][i][act].astype(float)
    pad = max(0, int(np.ceil(max(-x0.min(), -y0.min(), x0.max() - S + 1, y0.max() - S + 1))) + 8 if min(x0.min(), y0.min()) < 7 or max(x0.max(), y0.max()) > S - 8 else 0)
    N = S + 2 * pad
    tims = []
    for b, band in enumerate(BANDS):
        d, w = np.zeros((N, N), np.float32), np.zeros((N, N), np.float32)
        d[pad:pad + S, pad:pad + S], w[pad:pad + S, pad:pad + S] = z["data"][i, b], np.sqrt(np.maximum(z["ivar"][i, b], 0))
        p = z["psf"][b]
        tims.append(Image(data=d, inverr=w, psf=PixelizedPSF((p / p.sum()).astype(np.float32)), wcs=NullWCS(pixscale=3600.0), sky=ConstantSky(0.0), photocal=LinearPhotoCal(1.0, band=band), name=band))
    srcs = []
    for x, y, t in zip(x0, y0, start):
        pos, shape, n = PixPos(x + pad, y + pad), Shape(*t[[2, 4, 5]]), Index(t[3])
        pos.lowers, pos.uppers = [x + pad - 6, y + pad - 6], [x + pad + 6, y + pad + 6]
        pos.addGaussianPrior("x", x + pad, SIG[0]), pos.addGaussianPrior("y", y + pad, SIG[1])
        shape.addGaussianPrior("logre", t[2], SIG[2])
        n.mu = t[3]
        shape.addGaussianPrior("e1", 0.0, 0.25), shape.addGaussianPrior("e2", 0.0, 0.25)
        s = SersicGalaxy(pos, Fluxes(order=list(BANDS), **{b: 1.0 for b in BANDS}), shape, n)
        s.halfsize = int(np.ceil(max(x + pad, y + pad, N - x - pad, N - y - pad))) + 8  # the whole image, wherever the source moves
        srcs.append(s)
    tr = Tractor(tims, Catalog(*srcs), optimizer=SmarterDenseOptimizer())
    tr.freezeParam("images")
    return tr, act, pad


def set_theta(tr, z, i, act, pad, theta):
    """Shapes from (dx, dy, log re, n, g1, g2); fluxes from a linear solve."""
    p = np.array(tr.getParams()).reshape(-1, NP)
    p[:, 0], p[:, 1] = z["x0"][i][act] + pad + theta[:, 0], z["y0"][i][act] + pad + theta[:, 1]
    p[:, 7], p[:, 8], p[:, 9], p[:, 10] = theta[:, 2], theta[:, 4], theta[:, 5], theta[:, 3]
    p[:, 2:7] = 1.0
    tr.setParams(p.ravel())
    solve_fluxes(tr)


def solve_fluxes(tr):
    p = np.array(tr.getParams()).reshape(-1, NP)
    gram = []
    for b, tim in enumerate(tr.images):
        w = tim.getInvError()
        T = np.stack([(q.patch * w).ravel() if (q := s.getUnitFluxModelPatch(tim)) is not None and q.shape == w.shape else np.zeros(w.size) for s in tr.catalog]).astype(float)
        G = T @ T.T
        d = np.diag(G).copy()
        G[np.diag_indices(len(d))] += np.where(d > 0, 1e-6 * d, 1.0)
        p[:, 2 + b] = np.linalg.solve(G, T @ (tim.getImage() * w).ravel().astype(float))
        gram.append(G)
    p[:, 2:7][p[:, 2:7] == 0] = 1e-6
    tr.setParams(p.ravel())
    return gram


def theta_of(tr, z, i, act, pad):
    p = np.array(tr.getParams()).reshape(-1, NP)
    return np.c_[p[:, 0] - z["x0"][i][act] - pad, p[:, 1] - z["y0"][i][act] - pad, p[:, 7], p[:, 10], p[:, 8], p[:, 9]], p[:, 2:7]


def clip(p):
    p = p.reshape(-1, NP)
    g = np.hypot(p[:, 8], p[:, 9])
    s = np.where(g > 0.9, 0.9 / np.maximum(g, 1e-9), 1.0)
    p[:, 8] *= s
    p[:, 9] *= s
    return p.ravel()


def minimize(tr, steps=80, tol=1e-3):
    """Bounded Levenberg-Marquardt on the original's own models, derivatives and priors."""
    lo = np.array([-np.inf if v is None else v for v in tr.getLowerBounds()])
    hi = np.array([np.inf if v is None else v for v in tr.getUpperBounds()])
    lam, best, small, k = 1e-3, tr.getLogProb(), 0, 0
    for k in range(steps):
        p = np.array(tr.getParams())
        r = tr.optimizer.getUpdateDirection(tr, tr.getDerivs(), shared_params=False, get_A=True, priors=True)
        if r is None:
            break
        A, B, _, scale, _ = r
        A = A.astype(float)
        H, g = A.T @ A, A.T @ B.astype(float)
        if len(g) != len(p):  # a parameter without derivative
            return best, k, False
        moved = False
        for _ in range(8):
            step = g / scale
            free = ~(((p <= lo + 1e-9) & (step < 0)) | ((p >= hi - 1e-9) & (step > 0)))
            X = np.zeros(len(p))
            f = np.flatnonzero(free)
            X[f] = np.linalg.solve(H[np.ix_(f, f)] + np.diag(lam * np.diag(H)[f] + 1e-12), g[f])
            tr.setParams(clip(np.clip(p + X / scale, lo, hi)))
            new = tr.getLogProb()
            if np.isfinite(new) and new > best:
                gain, best, lam, moved = new - best, new, max(lam * 0.2, 1e-7), True
                break
            lam *= 6
        if not moved:
            tr.setParams(p)
            return best, k, True
        small = small + 1 if gain < tol else 0
        if small >= 2:
            return best, k, True
    return best, k, False


def variances(tr):
    """Flux variances of every source with every parameter free."""
    A, _, _, scale, _ = tr.optimizer.getUpdateDirection(tr, tr.getDerivs(), shared_params=False, get_A=True, priors=True)
    f = np.isin(np.arange(len(scale)) % NP, range(2, 7))
    return (np.diag(np.linalg.pinv(A.astype(float).T @ A.astype(float)))[f] / scale[f] ** 2).reshape(-1, len(BANDS))


if __name__ == "__main__":
    z = dict(np.load(sys.argv[1]))
    disable_galaxy_cache()
    for i in range(len(z["data"])):
        tr, act, pad = build(z, i)
        set_theta(tr, z, i, act, pad, z["theta0"][i][act].astype(float))
        _, steps, converged = minimize(tr)
        solve_fluxes(tr)
        theta, flux = theta_of(tr, z, i, act, pad)
        print(i, len(act), "sources,", steps, "steps, converged" if converged else "steps, not converged", "; largest change of a flux", abs(flux[0] / z["flux"][i] - 1).max())
        z["theta"][i], z["flux"][i], z["flux_var"][i] = theta[0], flux[0], variances(tr)[0]
    np.savez_compressed(sys.argv[1], **z)
