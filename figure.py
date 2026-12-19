"""Show pupil, center-region intensity, and optimality separation."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from audit import roots, grid, design

navy, teal, orange = "#142f4b", "#046958", "#ca5624"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.edgecolor": "#91a7b3",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 4.2), layout="constrained")
for ax, title in zip(
    (a, b, c), ["Pupil phase", "Intensity and gradients", "Per-photon information"]
):
    ax.set_title(title, weight="bold", pad=11, loc="left", fontsize=13)


def angles(N):
    u = -1 + (np.arange(N) + 0.5) * 2 / N
    z = u[None, :] + 1j * u[:, None]
    return u, z


u, z = angles(460)
P = design(abs(z), np.angle(z), 1.5, 1, 3)
a.imshow(
    np.ma.masked_where(abs(z) > 1, np.angle(P)),
    cmap="twilight",
    extent=(-1, 1, -1, 1),
    origin="lower",
    vmin=-np.pi,
    vmax=np.pi,
)
a.set_axis_off()
P[abs(z) > 1] = 0
xy = np.linspace(-3.35, 3.35, 320)
F = np.exp(1j * np.outer(xy, u))
g = F @ P @ F.T * 4 / np.pi / len(u) ** 2
b.imshow(
    abs(g) ** 2,
    extent=(xy[0], xy[-1], xy[0], xy[-1]),
    origin="lower",
    cmap=LinearSegmentedColormap.from_list(
        "light", [navy, "#226d85", "#56b3a6", "#f8e288"]
    ),
)
r, t, w = grid(50, 240)
k = r * np.exp(1j * t)
p = design(r, t, 1.5, 1, 3)
s = 1.9 * roots
E = np.exp(1j * (s[:, None] * k.conj()).real) * (w * p)[None, :]
grad = 2 * np.real(
    (E @ np.stack([1j * k.real, 1j * k.imag], axis=1)) * E.sum(axis=1).conj()[:, None]
)
b.plot(
    *np.array([np.r_[s, s[0]].real, np.r_[s, s[0]].imag]),
    color="white",
    alpha=0.6,
    lw=1,
    ls=":",
)
b.scatter(s.real, s.imag, color="white", edgecolor=navy, s=32)
b.scatter(0, 0, color="white", s=25, marker="+")
b.quiver(
    s.real,
    s.imag,
    grad[:, 0],
    grad[:, 1],
    color="white",
    width=0.008,
    scale_units="xy",
    angles="xy",
    scale=0.16,
    headwidth=4,
)
b.set_axis_off()
labels = ["Sixfold ceiling", "Threefold trial"]
for i, (param, x, y) in enumerate([(1.6, 0.0511, 0.05232), (1.9, 0.0264, 0.04368)]):
    for off, score, color, name, op in zip(
        [-0.19, 0.19], [x, y], [navy, orange], labels, ["<", ">"]
    ):
        c.bar(i + off, score, color=color, width=0.34, label=name if not i else None)
        c.text(
            i + off,
            score + 0.0015,
            op + ("%.5f" % score).lstrip("0"),
            fontsize=9,
            ha="center",
            color=color,
        )
c.set(
    xticks=[0, 1],
    xticklabels=["a = 1.6", "a = 1.9"],
    ylim=(0, 0.073),
    yticks=[0, 0.02, 0.04, 0.06],
)
c.grid(axis="y", alpha=0.22)
c.set_axisbelow(True)
c.legend(loc="upper right", frameon=False, ncol=2, fontsize=9, handlelength=1)
fig.savefig("pupils.png", dpi=165)
