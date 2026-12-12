"""Independent numerical oracle for controlled-outcome mediation bounds.

Usage
-----
    lo, hi = bounds(a, b, q, l, h, G)
    detail = solve(a, b, q, l, h, G, t=None)

Entries of a,b are marginal probabilities, q is the observed treated-arm
risk by mediator level. l and h are the actual coefficients in l*x <= y
<= h*x, not normalised sensitivity ratios. G bounds the within-level risk
ratio. Pass t only to fix a specific lower risk envelope. Scalars broadcast
to all mediator levels. l=0, h=inf and G=inf are allowed. Infinite G
means no upper ratio constraint, including at a zero minimum risk.

No formula for the sharp bounds, mass transfers or coupling is used here.
The oracle enumerates the vertices of the latent polytope, then solves
linear programmes (LPs). Any latent point can be replaced by a mixture of
vertices retaining its entire risk vector. Pooling all copies of one vertex
by averaging their risks then preserves the constraints and objective.

For a free envelope, the products of unknown masses and unknown lower
risks would give a bilinear formulation. Instead, find a feasible mixing
law maximising dispersion simultaneously at every likelihood-ratio kink,
and optimise the risks with these weights fixed. Check optimality with a
second set of LPs allowing arbitrary mixing laws, using the dual price of
the treated outcome moment. If any check fails this code raises an error.
This is floating-point validation, not a formal proof or interval solver.

Run this file directly for deterministic tests. Requires NumPy and SciPy.
"""
from itertools import combinations
from typing import NamedTuple

import numpy as np
from scipy.optimize import linprog

TOL = 3e-8
OPTIONS = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}


def _vector(x, m, label, allow_inf=False):
    value = np.broadcast_to(np.asarray(x, dtype=float), (m,)).copy()
    if np.any(np.isnan(value)) or np.any(value < 0) or (
        not allow_inf and not np.all(np.isfinite(value))
    ):
        raise ValueError(f"Invalid {label}")
    return value


def _check(x, y, label):
    if not np.allclose(x, y, atol=TOL, rtol=TOL):
        raise ArithmeticError(f"{label}: {x!r} vs {y!r}")


def vertices(l, h):
    """Return two arrays X,Y of latent mediator vertices, one vertex per row.

    A vertex has at most two occupied levels. If three or more were occupied,
    the corresponding two-vectors (x_i,y_i) would be linearly dependent.
    Small opposite rescalings along a dependence preserve both marginal sums
    and the homogeneous inequalities, contradicting extremality. On each
    pair of levels eliminate both sums and intersect all active line pairs.
    """
    L, H = (np.atleast_1d(x) for x in np.broadcast_arrays(l, h))
    m = len(L)
    L, H = _vector(L, m, "l"), _vector(H, m, "h", True)
    if m == 0 or np.any(L > H):
        raise ValueError("Inconsistent slope intervals")
    records = {}

    def record(point):
        point[np.abs(point) < 1e-14] = 0
        records[tuple(np.round(point.ravel(), 13))] = point

    for i in range(m):
        if L[i] <= 1 <= H[i]:
            point = np.zeros((2, m))
            point[:, i] = 1
            record(point)
    for i, j in combinations(range(m), 2):
        # In coordinates z=(x_i,y_i) the other column is (1,1)-z.
        rows = [(-1, 0, 0), (0, -1, 0), (1, 0, 1), (0, 1, 1),
                (L[i], -1, 0), (-L[j], 1, 1 - L[j])]
        if np.isfinite(H[i]):
            rows.append((-H[i], 1, 0))
        if np.isfinite(H[j]):
            rows.append((H[j], -1, H[j] - 1))
        rows = np.array(rows, dtype=float)
        rows /= np.max(np.abs(rows[:, :2]), axis=1)[:, None]
        A, d = rows[:, :2], rows[:, 2]
        for p, s in combinations(range(len(d)), 2):
            active = A[[p, s]]
            if abs(np.linalg.det(active)) < 1e-14:
                continue
            z = np.linalg.solve(active, d[[p, s]])
            if np.all(A @ z <= d + 2e-13):
                point = np.zeros((2, m))
                point[:, i] = np.clip(z, 0, 1)
                point[:, j] = 1 - point[:, i]
                record(point)
    if not records:
        raise ValueError("Empty latent polytope")
    V = np.array(list(records.values()))
    return V[:, 0], V[:, 1]


def _lp(c, Aeq, beq, Aub=None, bub=None, box=(0, None)):
    fit = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=box, method="highs", options=OPTIONS)
    if not fit.success:
        raise ValueError(f"LP failed: {fit.message}")
    if Aeq is not None:
        _check(Aeq @ fit.x, beq, "LP equality residual")
    return fit


def _weights(X, Y, moments, rhs):
    """Find one law, then compare its support values to individual LP maxima.

    The functions E[(x_i-k*y_i)^+] are piecewise linear in k. Their kinks
    are in the same finite set for every law on the vertices. k=0 and the
    negative half-line are fixed by the means. Beyond the last finite kink
    the value is constant, including any terms with y_i=0.
    """
    scores = []
    for x, y in zip(X.T, Y.T):
        active = (x > 0) & (y > 0)
        for k in np.unique(np.round(x[active] / y[active], 13)):
            scores.append(np.maximum(x - k*y, 0) / max(1., k))
        # If no positive finite kink exists the function is fixed by E[x].
    c = sum(scores, np.zeros(len(X)))
    w = _lp(-c, moments, rhs).x
    for score in scores:
        _check(w @ score, -_lp(-score, moments, rhs).fun, "dispersion maximum")
    return w


class Result(NamedTuple):
    """Weights and risks give a feasible witness for each numerical endpoint."""
    lower: float
    upper: float
    X: np.ndarray
    Y: np.ndarray
    weights: np.ndarray
    risk_lower: np.ndarray
    risk_upper: np.ndarray
    dual_lower: float
    dual_upper: float


def solve(a, b, q, l, h, G, t=None):
    """Compute both endpoints and return witnesses and independent dual checks.

    For each sign s and coordinate i take a dual price p for the observed
    moment E[yr]=b*q. For any feasible latent law,

        E[s*x*r] = p*b*q + E[(s*x-p*y)*r].

    Let d=s*x-p*y. With free envelope write u=G*t in [0,1], so u/G<=r<=u.
    There is no restriction lost by using t<=1/G, since risks are at most 1.
    For each fixed u the final expectation is at least
    u*E[min(d/G,d)]. Minimise that coefficient by an LP over *all* mixing
    laws, then take the smaller of zero and the optimum. With fixed t,
    use min(d*t,d*min(1,G*t)) directly. Thus a feasible common witness
    matching this bound certifies the numerical endpoint for the joint
    problem, even though its dual check relaxes the common-law constraint.
    """
    a = np.asarray(a, dtype=float)
    if a.ndim != 1 or a.size == 0:
        raise ValueError("Expected a nonempty vector a")
    m = len(a)
    a, b = _vector(a, m, "a"), _vector(b, m, "b")
    q = _vector(np.where(b > 0, q, 0.), m, "observed risk")
    G = _vector(G, m, "G", True)
    L, H = _vector(l, m, "l"), _vector(h, m, "h", True)
    if np.any(q > 1) or np.any(G < 1) or np.any(L > H):
        raise ValueError("Invalid risks or ratio constraints")
    if max(abs(a.sum()-1), abs(b.sum()-1)) > 1e-9:
        raise ValueError("Marginals must sum to 1")
    if t is not None:
        t = _vector(t, m, "lower risk")
        if np.any(t > 1):
            raise ValueError("Invalid lower risk")
    X, Y = vertices(L, H)
    n = len(X)
    moments = np.vstack((np.ones(n), X.T, Y.T))
    rhs = np.r_[1., a, b]
    w = _weights(X, Y, moments, rhs)

    def endpoint(s):
        R, certificate = np.empty_like(X), 0.
        for i, (x, y, g) in enumerate(zip(X.T, Y.T, G)):
            # Bound the envelope variable u or fix it to one. When fixed,
            # the multipliers lo, hi are the prescribed risk limits.
            if t is None:
                lo, hi, interval = 1/g, 1., (0, 1)
            else:
                lo = t[i]
                hi = min(1., g*lo) if np.isfinite(g) else 1.
                interval = (1, 1)
            A = np.vstack((np.c_[-np.eye(n), np.full(n, lo)],
                           np.c_[np.eye(n), np.full(n, -hi)]))
            obs = np.r_[w*y, 0.][None, :]
            target = np.array([b[i]*q[i]])
            fit = _lp(np.r_[s*w*x, 0.], obs, target, A,
                      np.zeros(2*n), [(0, 1)]*n + [interval])
            R[:, i] = fit.x[:-1]
            price = fit.eqlin.marginals[0]
            d = s*x - price*y
            local = _lp(np.minimum(d*lo, d*hi), moments, rhs).fun
            cert = price*target[0] + min(interval[0]*local, interval[1]*local)
            _check(fit.fun, cert, f"unrestricted dual bound for level {i}")
            certificate += cert
            if R[:, i].min() < lo*fit.x[-1] - TOL or R[:, i].max() > hi*fit.x[-1] + TOL:
                raise ArithmeticError("Witness outside risk envelope")
        _check(w @ (Y*R), b*q, "observed risks")
        value = float(np.sum(w @ (X*R)))
        _check(value, s*certificate, "joint dual certificate")
        return value, R, float(s*certificate)

    lower, Rlo, dlo = endpoint(1)
    upper, Rhi, dhi = endpoint(-1)
    return Result(lower, upper, X, Y, w, Rlo, Rhi, dlo, dhi)


def bounds(a, b, q, l, h, G, t=None):
    """Return (lower, upper) using the same arguments as solve()."""
    return solve(a, b, q, l, h, G, t)[:2]


def _self_test():
    """Boundary laws, a published table, and heterogeneous feasible instances."""
    _check(bounds([1], [1], [.6], 0, np.inf, 4), [.6, .6], "single state")
    a = np.array([.3, .7])
    b = np.array([.7, .3])
    q = np.array([.15, .85])
    _check(bounds(a, b, q, 0, np.inf, 1), a@q, "no risk variation")
    _check(bounds(a, a, q, 1, 1, 5), a@q, "equal conditional laws")
    _check(bounds(a, b, q, 0, np.inf, np.inf), [0, 1], "disjoint arms")
    _check(bounds(a, b, q, 0, np.inf, 2, t=[.1, .6]), [.45, .76], "fixed t")
    _check(bounds([1,0], [0,1], [np.nan,.5], 0, np.inf, 1), [0,1], "absent level")
    A, B = np.array([751, 1167])/1918, np.array([365, 1523])/1888
    Q = np.array([332, 1426])/np.array([365, 1523])
    for L, H in [(0, 2*B/A), (.5*B/A, np.inf), (.5*B/A, 2*B/A)]:
        result = solve(A, B, Q, L, H, 2)
        if not result.lower <= A@Q <= result.upper:
            raise AssertionError("Constant-risk witness not bracketed")
    rng = np.random.default_rng(67103)
    for j in range(24):
        m = 2 + j % 4
        a, b = rng.dirichlet(np.ones(m), 2)
        l, h = b/a*rng.uniform(.1, 1, m), b/a*rng.uniform(1, 5, m)
        if j % 3 == 0:
            l[:] = 0
        if j % 3 == 1:
            h[:] = np.inf
        q, g = rng.random(m), rng.uniform(1, 8, m)
        free = bounds(a, b, q, l, h, g)
        fixed = bounds(a, b, q, l, h, g, t=q/np.sqrt(g))
        if np.any(np.diff([free[0], fixed[0], a@q, fixed[1], free[1]]) < -TOL):
            raise AssertionError("Nested envelope check failed")
        perm = rng.permutation(m)
        _check(bounds(*(v[perm] for v in (a,b,q,l,h,g))), free, "permutation")
    print("Passed boundary, published marginal and deterministic random LP checks.")


if __name__ == "__main__":
    _self_test()
