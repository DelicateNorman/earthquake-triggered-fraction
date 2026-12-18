"""Illustrate the full-history rule at the benchmark settings."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

navy, red, green, gray = "#172F48", "#BF4B2B", "#047363", "#536777"
t = np.array([0, 1.5, 2.9])
v = np.array([1.6, 1.2, 4 / 3])


def hidden(j, i):
    return t[i] - t[j] < 2 * v[j] / v[i]


assert hidden(0, 1) and hidden(1, 2) and not hidden(0, 2)

fig, (ax, bar) = plt.subplots(
    2, 1, figsize=(9.4, 5.5), sharex=True, gridspec_kw={"height_ratios": [2.3, 1]}
)
fig.subplots_adjust(left=0.14, right=0.96, top=0.8, bottom=0.135, hspace=0.35)
fig.text(
    0.058,
    0.925,
    "An unrecorded shock can hide the next one",
    size=19,
    color=navy,
    weight="bold",
)
fig.text(
    0.06,
    0.86,
    "Three events, no other activity. The third clears the first event’s threshold but fails the second’s.",
    size=11,
    color=gray,
)
for a in (ax, bar):
    a.spines[["top", "right", "left"]].set_visible(False)
    a.spines["bottom"].set_color("#ADBAC6")
    a.tick_params(colors=gray, length=0, pad=7)
    a.grid(axis="x", lw=0.7, c="#E3EAEF", zorder=0)
    a.set_axisbelow(True)
    a.set_xlim(-0.12, 4.2)
    a.axvline(t[2], color=navy, lw=1, ls=":")
ax.set_ylim(0.91, 2.12)
ax.set_yticks([1, 1.2, 1.4, 1.6, 1.8, 2])
ax.set_ylabel(r"Weight  $V=\exp(\gamma X)$", color=navy, labelpad=14)
for i, col in enumerate([green, red]):
    tt = np.linspace(t[i] + 0.1, 4.2, 512)
    ax.plot(tt, 2 * v[i] / (tt - t[i]), color=col, lw=2.4)
ax.text(0.13, 1.72, "1   recorded", weight="bold", color=green)
ax.text(1.08, 1.015, "2   missed", weight="bold", color=red)
ax.text(3.44, 1.50, "3   missed", weight="bold", color=red)
ax.text(0.41, 1.975, "Threshold from 1", color=green)
ax.text(3.11, 1.975, "Threshold from 2", color=red)
ax.scatter(t, v, s=95, color=[green, red, red], edgecolors="white", lw=1.3, zorder=5)
for i, (col, y) in enumerate([(green, 1), (red, 0)]):
    width = 2 * v[i] / v[2]
    bar.barh(y, width, left=t[i], color=col, height=0.6)
    bar.text(
        t[i] + 0.12,
        y,
        f"{t[i]:.1f} – {t[i] + width:.1f} s",
        color="white",
        weight="bold",
        va="center",
    )
bar.set_title(
    "Times when a target with event 3’s weight is hidden",
    loc="left",
    color=navy,
    size=11,
    weight="bold",
)
bar.text(2.95, 1, "3 arrives at 2.9 s", color=navy, va="center")
bar.set_yticks([1, 0], ["By event 1", "By event 2"])
bar.set_ylim(-0.58, 1.6)
bar.set_xlabel("Time since event 1 (s)", color=navy, labelpad=6)
fig.savefig("shadows.png", dpi=160)
