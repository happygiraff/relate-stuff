"""
Plots of swapped-segment phasing error (segment tables from phase_errors).

plot_segments draws one row per individual along the chromosome, each swapped
segment as a bar shaded by length (darker = longer), with a panel below giving
how many individuals are swapped at each SNP. plot_cluster_close_up zooms into
the shared region of one clustered length to show the jittered switch points.
"""
import matplotlib.pyplot as plt
import numpy as np

from phase_errors import swapped_at
from snp_keys import bp_label

# Text and axis inks, the same values as plot_tree.py so the plots match.
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

# Ordinal one-hue ramp, light to dark (validated: monotone lightness, light end
# clears 2:1 on white). Shortest length gets the lightest step.
LENGTH_RAMP = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]
COUNT_COLOR = "#1b64be"


def length_colors(lengths):
    """Map each distinct segment length to a ramp step, shortest lightest."""
    lengths = sorted(set(lengths))
    if len(lengths) > len(LENGTH_RAMP):
        raise ValueError(f"at most {len(LENGTH_RAMP)} distinct lengths can be shaded, got {len(lengths)}")
    # Spread the used steps over the ramp so few lengths still contrast.
    steps = np.linspace(0, len(LENGTH_RAMP) - 1, len(lengths)).round().astype(int)
    return {length: LENGTH_RAMP[i] for length, i in zip(lengths, steps)}


def _style(ax):
    """Recessive axes: no top/right spines, hairline vertical grid."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(AXIS)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def plot_segments(positions, segments, n_individuals, title=None):
    """Segments per individual along the chromosome, and individuals swapped per SNP.

    positions: sorted SNP positions (bp) for the count panel, e.g. the masked
    .haps positions.
    segments: table from :func:`phase_errors.choose_segments`.
    Returns the figure. Segments too short to see at chromosome scale are
    marked by a dot at their centre.
    """
    positions = np.asarray(positions)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True,
                                      gridspec_kw={"height_ratios": [3.2, 1], "hspace": 0.08})
    for length, color in length_colors(segments["length_bp"]).items():
        s = segments[segments["length_bp"] == length]
        top.hlines(s["individual"], s["start"] / 1e6, s["end"] / 1e6, color=color, lw=3.2)
        top.scatter((s["start"] + s["end"]) / 2e6, s["individual"], s=10, color=color,
                    edgecolor="white", linewidth=0.6, zorder=3, label=bp_label(length))
    top.set_ylim(n_individuals - 0.5, -0.5)
    top.set_ylabel("individual", color=INK_2)
    top.legend(title="segment length", ncols=segments["length_bp"].nunique(), loc="lower left",
               bbox_to_anchor=(0, 1), frameon=False, markerscale=2.2, alignment="left",
               labelcolor=INK, title_fontsize=9)

    n = swapped_at(positions, segments, n_individuals).sum(axis=1)
    bottom.fill_between(positions / 1e6, n, step="post", color=COUNT_COLOR, alpha=0.25, lw=0)
    bottom.step(positions / 1e6, n, where="post", color=COUNT_COLOR, lw=1)
    bottom.set_ylim(0, max(n.max() * 1.1, 1))
    bottom.set_title(f"max {n.max()} individuals, mean {n.mean():.1f}", loc="right",
                     fontsize=9, color=INK_2, pad=3)
    bottom.set_ylabel("individuals swapped\nat each SNP", color=INK_2)
    bottom.set_xlabel("position (Mb)", color=INK_2)
    for ax in (top, bottom):
        _style(ax)
    if title:
        fig.suptitle(title, x=0.125, ha="left", va="bottom", y=0.99, fontsize=11, color=INK)
    return fig


def plot_cluster_close_up(segments, length, ax=None, title=None):
    """Zoom into the clustered segments of one `length`, individuals sorted by start.

    segments: table from a clustered run of :func:`phase_errors.choose_segments`.
    Draws on `ax` (a new figure if None) and returns the axes.
    """
    c = segments[(segments["cluster"] >= 0) & (segments["length_bp"] == length)].sort_values("start")
    if c.empty:
        raise ValueError(f"no clustered segments of length {length}")
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 3.5))
    color = length_colors(segments["length_bp"])[length]
    lo, hi = c["start"].min(), c["end"].max()
    pad = 0.08 * (hi - lo)
    ax.hlines(np.arange(len(c)), c["start"] / 1e6, c["end"] / 1e6, color=color, lw=2.4)
    ax.set_xlim((lo - pad) / 1e6, (hi + pad) / 1e6)
    ax.set_ylim(len(c) - 0.5, -0.5)
    ax.set_yticks([])
    ax.set_ylabel(f"{len(c)} individuals\n(sorted by start)", color=INK_2)
    ax.set_xlabel("position (Mb)", color=INK_2)
    ax.ticklabel_format(axis="x", useOffset=False)
    ax.set_title(title or f"{bp_label(length)} segments", loc="left", fontsize=10, color=INK)
    _style(ax)
    return ax