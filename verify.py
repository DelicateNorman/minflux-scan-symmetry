"""Enclosures for sixfold pupils, threefold trials and small-radius constants."""

from flint import arb as R, acb as C, ctx
from math import factorial, comb

ctx.prec = 144
ii = C(0, 1)


def need(x, why):
    if not x:
        raise ValueError(why)


def optical(r):
    # Phi(r), its derivative, and radial/transverse Hessian entries.
    if r.is_zero():
        return R(1), R(0), R(-1) / 4, R(-1) / 4
    phi = 2 * r.bessel_j(1) / r
    q = -2 * r.bessel_j(2) / r
    return phi, q, -phi - 3 * q / r, q / r


def gram(a, m):
    om = C(1, R(3).sqrt()) / 2
    # Only the diagonals and field/derivative cross entries are needed.
    D = B = E = A = H = C(0)
    for j in range(6):
        co = (om**j).real
        si = (om**j).imag
        if j == 0:
            v, q, g, lateral = optical(R(0))
            x = y = R(0)
        else:
            length = (2 - 2 * co).sqrt()
            x = (1 - co) / length
            y = -si / length
            v, q, g, lateral = optical(a * length)
        phase = om ** (m * j) / 6
        D += phase * v
        B += phase * q * x
        E += phase * q * y
        A -= phase * (lateral * co + (g - lateral) * x * (co * x + si * y))
        H -= phase * (lateral * co + (g - lateral) * y * (-si * x + co * y))
    if m == 0:
        v, q, _, _ = optical(a)
        D -= v * v
        B -= v * q
        A -= q * q
    need(
        D.imag.contains(0) and D.real > 0 and E.real.contains(0) and B.imag.contains(0),
        "parity",
    )
    D = D.real
    return (
        D,
        abs(B.real) / D.sqrt(),
        (A.real - B.real * B.real / D).sqrt(),
        (H.real - E.imag * E.imag / D).sqrt(),
    )


def upper(a, m, bound, n=4096):
    D, A, B, T = gram(a, m)
    # t=cos(beta), sqrt(1-t^2)=sin(beta); avoid an interval straddling zero in sqrt.
    for i in range(n):
        u = R(i).union(R(i + 1)) * R.pi() / (2 * n)
        x = u.cos()
        y = u.sin()
        s = D * x * x
        r = A * x + B * y
        v = r * r + T * T * y * y
        b = R(1) / 4
        need(12 * s * v / ((b + s) * (7 * b + 6 * s)) < bound, ("sector", m, i))
    print("sector", m, "below", bound.str(7), "on", n, "intervals")


def jet(a, t, p, N=30, mult=3):
    # Constant Laurent terms after multiplying by 1, i k_x, i k_y.
    F = G = H = C(0)
    for j in range(N + 1):
        for idx in range(j + 1):
            mask = (
                (R(1) if j == 0 else (t / 2) ** j)
                * comb(j, idx)
                * (-1) ** idx
                / factorial(j)
            )
            for n in range(N + 1):
                d = 2 + p * j + n
                c = mask * (ii * a / 2) ** n / factorial(n)
                for h in (-1, 0, 1):
                    m = 1 + mult * (2 * idx - j) + n - h
                    if m % 2 or not 0 <= m // 2 <= n:
                        continue
                    v = c * comb(n, m // 2)
                    if not h:
                        F += 2 * v / d
                    else:
                        G += ii * v / (d + 1)
                        H -= h * v / (d + 1)
    ex = t ** (N + 1) / factorial(N + 1)
    ey = a ** (N + 1) / factorial(N + 1)
    err = ex + ey + ex * ey
    add = C(R(0, err), R(0, err))
    return F + add, G + add, H + add


def score(a, t, p, mult=3, N=30):
    g, h, j = jet(a, t, p, N, mult)
    s = abs(g) ** 2
    x = (g.conjugate() * h).real
    y = (g.conjugate() * j).real
    return 12 * (x * x + y * y) / ((s + R(".25")) * (R("1.75") + 6 * s))


def constants():
    # Cauchy estimate in §5 and symmetry margin in §6.
    b = R(1) / 4
    rad = R(1) / 5
    field = R("3.06")
    need(2 * rad.exp() * (1 + b) < field, "field")
    low = 1 - rad**2 / (9 * b) * field**2
    total = 1 + 6 * low
    need(
        low > 0
        and R(7) / 3 * (6 * field**4 / (total * low) + 36 * field**4 / total**2) < 500,
        "extension",
    )
    need(500 / (rad**2 - R(".1") ** 2) < 17000, "Cauchy")
    err = R(17000) / 500**2
    v = R(".96")
    need(1 - 2 * err > v**4 and 4 * v**3 > 3 and 14 * (1 - v) < 3, "concentration")
    margin = 2 * v**3 - 4 * err - 16 * err - 7 * (4 * err / 3) ** 2
    need(margin > R(".35"), "projection")
    print("projection margin", margin.str(10))


if __name__ == "__main__":
    constants()
    for a, t, p, ceiling, floor in [
        ("1.6", "1.2", 2, ".0511", ".05232"),
        ("1.9", "1.5", 1, ".0264", ".04368"),
    ]:
        print("scan", a)
        for order in range(4):
            upper(R(a), order, R(ceiling))
        val = score(R(a), R(t), p)
        need(val > R(floor) > R(ceiling), "trial separates")
        print("threefold", val.str(16))
    print("gain at small radii divided by a^8 after normalization")
    for r in [".1", ".01", ".001"]:
        a = R(r)
        gain = (
            (score(a, a**4 / 640, 4, 6) - score(a, R(0), 4, 6))
            * R(7 * 81)
            / 192
            / a**10
        )
        need(gain > 0, "small trial")
        print(r, gain.str(10))
    print("limit", (R(3) / 4505600).str(14))
