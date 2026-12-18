"""Independent matrix checks for the conditional links and Table 1.
Numerical diagnostics only. Execution uses NumPy, without network access.
"""

import json
from math import sqrt, cos, pi, log, tanh
from itertools import combinations
import numpy as np

rng = np.random.default_rng(32091)
errs = {}


def check(key, val, ceiling=False):
    z = np.asarray(val)
    if not np.isfinite(z).all():
        raise ArithmeticError(key)
    e = max(0.0, float(np.max(z.real if ceiling else abs(z))))
    if e > 2e-11:
        raise ArithmeticError((key, e))
    errs[key] = max(e, errs.get(key, 0.0))


def adj(m):
    return m.conj().T


def pure(v):
    return np.outer(v, v.conj())


def ev(x, s):
    return np.trace(x @ s).real


def state(n):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    s = M @ adj(M)
    return s / np.trace(s)


u = np.roll(np.eye(3), 1, axis=0)
eye = np.eye(3)
q = 0.75
k = sqrt(q * (1 - q))
w = np.exp(2j * pi / 3)
v = np.vstack([sqrt(q) * eye, sqrt(1 - q) * u])
z = np.diag([1, 0])
x = np.ones((2, 2)) / 2
filters = [np.diag(np.sqrt(f)) for f in [[0.75, 0.25, 0.50], [0.25, 0.75, 0.50]]]
B = [d @ d for d in filters]


def pull(test):
    return [adj(v @ d) @ np.kron(test, eye) @ v @ d for d in filters]


def compare(A, s):
    a = [ev(m, s) for m in A]
    b = [ev(m, s) for m in B]
    return np.array(a) / b, a[0] * b[1] - a[1] * b[0]


def check_flags():
    check("normalization", sum(B) - eye)
    A = pull(z)
    for a, b in zip(A, B):
        check("path compression", a - q * b)
    s = pure(np.array([1, 0, 1]) / sqrt(2))
    check(
        "interference split",
        compare(pull(x), s)[0] - (0.5 + k * np.array([sqrt(6) / 5, sqrt(2) / 3])),
    )
    for i in range(3):
        check("basis inputs", compare(pull(x), pure(eye[i]))[0] - 0.5)
    # A reference-only filter preserves the ratio at any positive mass.
    for _ in range(60):
        rho = state(12)
        ref = state(4)
        for a, b in zip(A, B):
            check(
                "correlated reference",
                ev(np.kron(a, ref), rho) - q * ev(np.kron(b, ref), rho),
            )
    # If the future pulse is conditioned on the input, invariance can fail.
    angles = np.array([0.0, pi / 3, pi / 2])
    W = np.vstack([np.diag(np.cos(angles / 2)), u @ np.diag(np.sin(angles / 2))])
    check("controlled pulse", adj(W) @ np.kron(z, eye) @ W - np.diag([1, 0.75, 0.5]))


def finite():
    P = [
        pure(np.roll([0, 1, -(w**k)], j) / sqrt(2)) for j in range(3) for k in range(3)
    ]
    check(
        "SIC Gram",
        np.array([[ev(a, b) for a in P] for b in P]) - (0.75 * np.eye(9) + 0.25),
    )
    nodes = P + [(a + b) / 2 for a, b in combinations(P, 2)]
    for test in (x, z, state(2)):
        A = pull(test)
        obs = np.array([compare(A, s)[1] for s in nodes])
        delta = max(abs(obs))
        if test is x and delta < 0.001:
            raise ArithmeticError("X gap undetected")
        if test is z:
            check("path residuals", obs)
        H = np.diag(obs[:9])
        for t, (i, j) in enumerate(combinations(range(9), 2)):
            H[i, j] = H[j, i] = 2 * obs[9 + t] - (obs[i] + obs[j]) / 2
        for _ in range(100):
            s = state(3)
            c = np.array([(4 * ev(p, s) - 1) / 3 for p in P])
            check("SIC expansion", sum(d * p for d, p in zip(c, P)) - s)
            check("purity", np.dot(c, c) - (4 * ev(s, s) - 1) / 3)
            f, R = compare(A, s)
            check("bilinear interpolation", c @ H @ c - R)
            check("finite bound", abs(R) - 25 * delta, True)
            check("uniform link", abs(f[0] - f[1]) - 400 * delta / 3, True)
    return len(nodes)


def sensitivity():
    for _ in range(200):
        s, t = state(3), state(3)
        bs = np.array([ev(b, s) for b in B])
        bt = np.array([ev(b, t) for b in B])
        ds = log(bs[0] / bs[1]) - log(bt[0] / bt[1])
        r = bs / bt
        weights = lambda a: a * bs / (a * bs + (1 - a) * bt)
        sep = tanh(abs(ds) / 4)
        opt = weights(1 / (1 + sqrt(np.prod(r))))
        check("optimal mixing", abs(opt[0] - opt[1]) - sep)
        rand = weights(rng.random())
        check("mixture bound", abs(rand[0] - rand[1]) - sep, True)


def readers(g):
    r = sqrt(g * (1 - g)) / k
    l, h = 0.0, 1.0
    for _ in range(70):
        j = (l + h) / 2
        base = np.array([j / (1 - q + q * j), 1, j])
        base /= np.linalg.norm(base)
        if base @ u @ base < r:
            l = j
        else:
            h = j
    F = np.diag([1.0, 1.0, 0])
    target = 0.760015779687 if g == 0.80 else 0.896744400753
    for i in range(3):
        lam = w**i
        tau = pure(base * lam ** (-np.arange(3)))
        rho = v @ tau @ adj(v)
        check("qutrit coherence", np.trace(rho[3:, :3]) - sqrt(g * (1 - g)) * lam)
        D = rho[:3, :3] - rho[3:, 3:]
        best = lambda d: (1 + sum(abs(np.linalg.eigvalsh(d)))) / 2
        check("separate readout", best(D) - g)
        check("common score", 1 - q + ev(F, D) - target)
        # Average conjugations by the cyclic group to dephase.
        avg = (tau + u @ tau @ adj(u) + adj(u) @ tau @ u) / 3
        check("dephasing invariance", np.trace(u @ (avg - tau)))
        check("constant guess", best(q * avg - (1 - q) * u @ avg @ adj(u)) - q)
    return target


def geometry():
    for n in range(1, 16):
        shift = np.diag(np.ones(n - 1), -1)
        check(
            "compression disk",
            np.linalg.eigvalsh((shift + adj(shift)) / 2)[-1] - cos(pi / (n + 1)),
        )
    for n, target in ((14, 0.01086), (15, 0.00946)):
        if round(k * (1 - cos(pi / n)), 5) != target:
            raise ArithmeticError("dimension")
    for s in (-1.0, 1.0):
        t = np.array([[3, s], [s, 1]]) / 4
        check("assignment", ev(z, t) - 0.75)
        check("X assignment", ev(x, t) - (0.5 + s * 0.25))
        if np.linalg.eigvalsh(t)[0] < 0:
            raise ArithmeticError("positivity")


def trial_fits():
    """Simulate the four counts and compare to an independent bisection."""
    from fit import fit

    P = [
        pure(np.roll([0, 1, -(w**k)], j) / sqrt(2)) for j in range(3) for k in range(3)
    ]
    ns = 10000
    for _ in range(50):
        E = state(2)
        A = pull(E)
        truth = np.asarray(
            [[ev(y, p) for a, b in zip(A, B) for y in (a, b - a)] for p in P]
        )
        data = np.array([rng.multinomial(ns, row) for row in truth])
        c, loss, _ = fit(data.tolist())
        c, loss = float(c), float(loss)
        arr = data / ns
        eta = np.max(np.abs(truth - arr))
        a0 = arr[:, ::2]
        b0 = a0 + arr[:, 1::2]
        # Here both flags are frequent. Bisection uses no pair formula.
        if b0.min() <= 0:
            raise ArithmeticError("unexpected missing flag")
        lo, hi = 0.0, 1.0
        for __ in range(60):
            mid = (lo + hi) / 2
            if ((a0 - mid) / b0).max() <= ((a0 + mid) / b0).min():
                hi = mid
            else:
                lo = mid
        check("estimated minimum", hi - loss)
        check("fit value", np.abs(a0 - c * b0).max() - loss)
        for i in range(2):
            evs = np.linalg.eigvalsh(A[i] - c * B[i])
            check("joint bound", max(abs(evs)) - 3 * (loss + eta), True)
            BH = sum(b0[j, i] * (4 * p - eye) / 3 for j, p in enumerate(P))
            check(
                "selector reconstruction", np.linalg.norm(BH - B[i], 2) - 6 * eta, True
            )
            # Extreme conditional deviations are generalized eigenvalues.
            W = np.linalg.inv(filters[i])
            spectrum = np.linalg.eigvalsh(W @ A[i] @ W)
            check("conditional fit", max(abs(spectrum - c)) - 12 * (loss + eta), True)
        for __ in range(10):
            f, _ = compare(A, state(3))
            check("two flags", abs(f[0] - f[1]) - 16 * (loss + eta), True)


if __name__ == "__main__":
    check_flags()
    sensitivity()
    geometry()
    trial_fits()
    print(
        json.dumps(
            dict(
                settings=finite(),
                cyclic_scores=[readers(0.80), readers(0.90)],
                errors=errs,
            ),
            indent=2,
            allow_nan=False,
        )
    )
