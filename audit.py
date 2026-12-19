"""Direct polar integration and finite differences of the normalized seven probabilities."""

import numpy as np
from numpy.polynomial.legendre import leggauss

b = 0.25
roots = np.exp(2j * np.pi * np.arange(6) / 6)
dots = np.r_[roots, 0]


def need(ok, why):
    if not ok:
        raise ValueError(why)


def grid(n, m):
    r, s = leggauss(n)
    r = (r + 1) / 2
    phi = 2 * np.pi * (np.arange(m) + 0.33) / m
    return np.repeat(r, m), np.tile(phi, n), np.repeat(r * s / m, m)


def design(r, phi, t, p, order):
    return np.exp(1j * (phi - t * r**p * np.sin(order * phi)))


def check_mask(v, weights):
    need(np.max(abs(abs(v) - 1)) < 1e-10, "amplitude")
    need(abs(v @ weights) < 1e-10, "center")


def direct(a, t, p, n=60, m=288, step=1e-4):
    r, phi, weights = grid(n, m)
    pup = design(r, phi, t, p, 3)
    check_mask(pup, weights)
    k = r * np.exp(1j * phi)

    def measure(x):
        F = np.exp(1j * ((a * dots[:, None] + x) * np.conj(k)).real) @ (weights * pup)
        raw = b + abs(F) ** 2
        return raw / raw.sum()

    def grad(e):
        return (
            measure(-2 * step * e)
            - 8 * measure(-step * e)
            + 8 * measure(step * e)
            - measure(2 * step * e)
        ) / (12 * step)

    G = np.stack([grad(1), grad(1j)], axis=1)
    probs = measure(0)
    need(max(probs[:-1]) - min(probs[:-1]) < 1e-10, "sample rates")
    return np.linalg.eigvalsh(G.T @ (G / probs[:, None]))


def estimates(a, n, m):
    # Compute the representations by angular grid permutations, with no Bessel functions.
    r, phi, weights = grid(n, m)
    z = r * np.exp(1j * phi)
    code = np.array([np.ones_like(z), 1j * z.real, 1j * z.imag]) * np.exp(
        1j * a * z.real
    )
    code = code.reshape(3, n, m)
    result = []
    for order in range(6):
        raw = (
            sum(
                np.exp(-1j * order * j * np.pi / 3) * np.roll(code, j * m // 6, axis=2)
                for j in range(6)
            )
            / 6
        )
        W = raw.reshape(3, -1)
        if not order:
            W -= (W @ weights)[:, None]
        M = (W * weights) @ W.T.conj()
        D = M[0, 0].real
        need(
            D > 0 and abs(M[2, 0].real) < 1e-12 and abs(M[1, 0].imag) < 1e-12,
            "projection",
        )
        A = abs(M[1, 0]) / np.sqrt(D)
        B = np.sqrt(M[1, 1].real - abs(M[1, 0]) ** 2 / D)
        T = np.sqrt(M[2, 2].real - abs(M[2, 0]) ** 2 / D)
        t = np.linspace(0, np.pi / 2, 25001)
        c, s = np.cos(t), np.sin(t)
        q = D * c * c
        result.append(
            max(
                12
                * q
                * ((A * c + B * s) ** 2 + (T * s) ** 2)
                / ((b + q) * (7 * b + 6 * q))
            )
        )
    return np.array(result)


def test():
    r, phi, w = grid(36, 180)
    valid = design(r, phi, 1.2, 2, 3)
    for bad, tag in [(valid * 0.99, "amplitude"), (np.ones_like(valid), "center")]:
        try:
            check_mask(bad, w)
        except ValueError as e:
            need(str(e) == tag, "wrong reason")
            print("rejected", tag)
        else:
            raise ArithmeticError("bad mask accepted")
    for a, t, p, reference in [
        (1.6, 1.2, 2, 0.05232307520301784),
        (1.9, 1.5, 1, 0.04368371432214733),
    ]:
        print("radius", a)
        for n, m, step in [(36, 180, 1e-3), (60, 288, 1e-4)]:
            F = direct(a, t, p, n, m, step)
            vals = estimates(a, n, m)
            print(n, m, "direct scores", *[("%.14f" % v) for v in F])
            print("sector samples", *[("%.10f" % v) for v in vals])
            need(max(abs(F - reference)) < 1e-9, "normalized probabilities")
            need(max(vals) + 0.001 < min(F), "separation")
            need(max(abs(vals[1:3] - vals[5:3:-1])) < 1e-10, "mirror sectors")


if __name__ == "__main__":
    test()
