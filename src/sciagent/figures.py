"""Report figures (matplotlib). They only draw values computed elsewhere.

Design: small multiples, one panel per sampling group (at most 4 per row), so no colour is
needed to tell groups apart (a real dataset can have many groups). One series colour;
samples flagged by the check that the figure shows get a ring and their name. The report's
tables carry the same numbers (the table view). Colours are from the reference palette of
the dataviz guidance (light surface).
"""

import math
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")  # draw to files only, no window
import matplotlib.pyplot as plt  # noqa: E402 (must come after choosing the backend)

from sciagent.guards import NO_SITES, TOO_FEW_SITES  # noqa: E402
from sciagent.pairchecks import PairFlag, PairRow  # noqa: E402
from sciagent.pca import PcaResult  # noqa: E402
from sciagent.samplechecks import (  # noqa: E402
    SampleFlag,
    SampleRow,
    less_heterozygous,
    same_group,
)
from sciagent.samplesheet import SampleRecord  # noqa: E402

SURFACE = "#fcfcfb"
SERIES = "#2a78d6"
TEXT = "#0b0b0b"
TEXT_SECONDARY = "#52514e"
GRID = "#e4e3df"
COLUMNS = 4  # panels per row
NO_GROUP = "(no group)"


def _style(ax) -> None:
    """Recessive axes and grid, text in text colours."""
    ax.set_facecolor(SURFACE)
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_SECONDARY)
    ax.tick_params(colors=TEXT_SECONDARY, labelsize=8)


def _panels(n: int, title: str):
    """A grid of n panels (at most COLUMNS per row) sharing their axes; unused panels are
    hidden. Returns (figure, list of the n axes)."""
    n = max(n, 1)
    columns, rows = min(n, COLUMNS), math.ceil(n / COLUMNS)
    fig, grid = plt.subplots(
        rows, columns, figsize=(3.2 * columns + 0.6, 3.0 * rows + 0.4),
        sharex=True, sharey=True, squeeze=False,
    )  # fmt: skip
    fig.patch.set_facecolor(SURFACE)
    fig.suptitle(title, color=TEXT, fontsize=10, x=0.01, ha="left")
    axes = list(grid.flat)
    for ax in axes[n:]:
        ax.set_visible(False)
    return fig, axes[:n]


def _message(ax, text: str) -> None:
    """Write a message in the middle of an empty panel."""
    ax.text(0.5, 0.5, text, ha="center", va="center", color=TEXT_SECONDARY, transform=ax.transAxes)


def _mark(ax, x: list[float], y: list[float], names: list[str], ringed: set[str]) -> None:
    """Dots for all samples; a ring and the name for the ringed ones (identity not by colour)."""
    ax.scatter(x, y, s=28, color=SERIES, edgecolor=SURFACE, linewidth=1, zorder=3)
    for xi, yi, name in zip(x, y, names, strict=True):
        if name in ringed:
            ax.scatter([xi], [yi], s=110, facecolor="none", edgecolor=TEXT, linewidth=1.2, zorder=4)
            ax.annotate(
                name, (xi, yi), xytext=(6, 4), textcoords="offset points", fontsize=7, color=TEXT
            )


def _save(fig, path: Path) -> Path:
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)
    return path


def heterozygosity_figure(
    rows: list[SampleRow], flags: list[SampleFlag], path: Path, missingness_limit: float
) -> Path:
    """F_HOM against missingness, one panel per group with values. Rings: heterozygosity flags."""
    groups = sorted({r.group for r in rows if r.het_f is not None})
    ringed = {f.sample for f in flags if f.check == "heterozygosity"}
    fig, axes = _panels(
        len(groups), "Excess homozygosity (F_HOM) against missingness, per sampling group"
    )
    if not groups:
        site_status = next(
            (r.het_status for r in rows if r.het_status.startswith((TOO_FEW_SITES, NO_SITES))), None
        )
        _message(
            axes[0],
            site_status.capitalize() if site_status else "No sampling group could be assessed",
        )
    for ax, group in zip(axes, groups, strict=False):
        mine = [r for r in rows if r.group == group and r.het_f is not None]
        _style(ax)
        ax.axvline(missingness_limit, color=TEXT_SECONDARY, linewidth=1, linestyle="--")
        x, y = [r.missingness for r in mine], [r.het_f for r in mine]
        _mark(ax, x, y, [r.sample for r in mine], ringed)
        ax.set_title(group, color=TEXT, fontsize=9, loc="left")
        ax.set_xlabel("missingness (retained sites)", color=TEXT_SECONDARY, fontsize=8)
    axes[0].set_ylabel("F_HOM (negative = more heterozygous)", color=TEXT_SECONDARY, fontsize=8)
    return _save(fig, path)


def depth_figure(
    rows: list[SampleRow], flags: list[SampleFlag], path: Path, not_run: str | None = None
) -> Path:
    """Mean depth per sample, one panel per group, samples sorted by depth. Samples without
    depth are left out of the panels (their table row shows a dash). Rings: missingness flags.
    not_run: why the sample checks did not run (too few sites, T13), shown in an empty figure."""
    with_depth = [r for r in rows if not math.isnan(r.mean_depth)]
    groups = sorted({r.group or NO_GROUP for r in with_depth})
    ringed = {f.sample for f in flags if f.check == "missingness"}
    title = "Mean read depth per sample (retained sites), per sampling group"
    fig, axes = _panels(len(groups), title)
    if not groups:
        _message(
            axes[0],
            not_run.capitalize() if not_run else "No depth values (no retained sites or no DP)",
        )
    for ax, group in zip(axes, groups, strict=False):
        in_group = [r for r in with_depth if (r.group or NO_GROUP) == group]
        mine = sorted(in_group, key=lambda r: r.mean_depth)
        _style(ax)
        x, y = [r.mean_depth for r in mine], list(range(1, len(mine) + 1))
        _mark(ax, x, y, [r.sample for r in mine], ringed)
        ax.set_title(group, color=TEXT, fontsize=9, loc="left")
        ax.set_xlabel("mean depth (reads)", color=TEXT_SECONDARY, fontsize=8)
        ax.set_xlim(left=0)  # depth is a magnitude: start at 0, so small differences look small
    axes[0].set_ylabel("samples, sorted by depth", color=TEXT_SECONDARY, fontsize=8)
    return _save(fig, path)


def kinship_figure(
    pairs: list[PairRow],
    flags: list[PairFlag],
    path: Path,
    bin_edges: dict[str, float],
    status: str = "assessed",
) -> Path:
    """KING kinship of every pair as a dot (spread vertically so dots do not overlap), with
    the degree-bin boundaries (T9). Rings and names: pairs with a pair flag.
    status: the pair checks' status; when not "assessed", an empty figure shows why."""
    fig, axes = _panels(1, "KING-robust kinship of every pair of samples, with degree bins (T9)")
    ax = axes[0]
    fig.set_size_inches(9.0, 3.6)
    values = [p for p in pairs if math.isfinite(p.kinship) and p.degree != "not assessed"]
    if not values:
        _message(ax, status.capitalize() if status != "assessed" else "No kinship values")
        return _save(fig, path)
    _style(ax)
    ax.grid(axis="y", visible=False)
    for name, edge in bin_edges.items():
        ax.axvline(edge, color=TEXT_SECONDARY, linewidth=1, linestyle="--")
        ax.annotate(name, (edge, 1.0), xycoords=("data", "axes fraction"), xytext=(3, -10),
                    textcoords="offset points", fontsize=7, color=TEXT_SECONDARY)  # fmt: skip
    # Spread the dots vertically so they do not hide each other. The spread has no meaning;
    # a fixed seed makes the figure the same on every run.
    spread = np.random.default_rng(0).random(len(values)).tolist()
    flagged_pairs = {(f.sample_a, f.sample_b) for f in flags if f.sample_b}
    names = [f"{p.sample_a} - {p.sample_b}" for p in values]
    ringed = {names[i] for i, p in enumerate(values) if (p.sample_a, p.sample_b) in flagged_pairs}
    _mark(ax, [p.kinship for p in values], spread, names, ringed)
    ax.set_yticks([])
    ax.set_ylabel("pairs, spread vertically\n(no meaning)", color=TEXT_SECONDARY, fontsize=8)
    ax.set_xlabel("KING-robust kinship coefficient", color=TEXT_SECONDARY, fontsize=8)
    return _save(fig, path)


# Categorical colours for sampling groups, in fixed order (dataviz reference palette, light
# mode, validated 2026-11-23). Three colours are below 3:1 contrast with the background, so
# the same information is also in the report as a table (PC1 to PC4 per sample).
GROUP_COLOURS = [
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#eda100",
    "#e87ba4",
    "#008300",
    "#6250d6",
    "#e34948",
]
OTHER_GROUPS = "#8b8a86"  # a 9th group and beyond share one neutral colour, never a new hue
SEX_MARKERS = {"M": "^", "F": "o"}  # anything else (unknown, empty): a square
UNKNOWN_SEX_MARKER = "s"


def pca_figure(
    pca: PcaResult,
    rows: dict[str, SampleRecord],
    path: Path,
    pcs: tuple[int, int],
    has_sex: bool,
) -> Path:
    """PC x against PC y, two panels side by side (ticket 23, Q12): "All individuals
    (relatives kept)" and "Unrelated individuals; relatives projected (open markers)". Colour =
    sampling group, marker shape = sex (when the sheet has it), the same in both panels; each
    panel has its own axis scales. If the unrelated PCA is not assessed, or lacks PC y, its
    panel says so.

    pca: the PcaResult (pca.unrelated is the unrelated PCA); rows: sample -> sheet row
    (sampling_group, sex); pcs: 1-based PCs; has_sex: does the sheet have a sex column (shapes
    and their legend only then). A sex value outside M and F is drawn as "sex unknown" (sheet
    findings report invalid values).
    DISPLAY CHOICE (Claude, ticket 17): a 9th sampling group and beyond share one grey, named
    in the legend as "other groups (N)"; the report's table gives every sample's group.
    """
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.6))
    fig.patch.set_facecolor(SURFACE)
    fig.suptitle(f"PCA: PC{pcs[0]} against PC{pcs[1]}", color=TEXT, fontsize=10, x=0.01, ha="left")
    groups = sorted({rows[s].sampling_group for s in pca.samples})
    colour = {
        g: (GROUP_COLOURS[k] if k < len(GROUP_COLOURS) else OTHER_GROUPS)
        for k, g in enumerate(groups)
    }
    _pca_panel(left, pca, rows, pcs, has_sex, colour, "All individuals (relatives kept)")
    unrelated = pca.unrelated
    title = "Unrelated individuals; relatives projected (open markers)"
    drawn = unrelated is not None and unrelated.status == "assessed"
    if not drawn:
        reason = "not run" if unrelated is None else unrelated.status
        _empty_panel(right, title, reason.replace(": ", ":\n", 1))
    elif len(unrelated.eigenvalues) < pcs[1]:
        _empty_panel(right, title, f"PC{pcs[1]} does not exist in this PCA")
    else:
        _pca_panel(right, unrelated, rows, pcs, has_sex, colour, title)
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", color=colour[g], label=g)
        for g in groups[: len(GROUP_COLOURS)]
    ]
    if len(groups) > len(GROUP_COLOURS):
        extra = len(groups) - len(GROUP_COLOURS)
        handles.append(
            plt.Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                color=OTHER_GROUPS,
                label=f"other groups ({extra})",
            )
        )
    if has_sex:
        present = {SEX_MARKERS.get(rows[s].sex, UNKNOWN_SEX_MARKER) for s in pca.samples}
        handles += [
            plt.Line2D([], [], marker=m, linestyle="", color=TEXT_SECONDARY, label=label)
            for m, label in (("^", "male"), ("o", "female"), ("s", "sex unknown"))
            if m in present
        ]
    if drawn and unrelated.projected:
        handles.append(
            plt.Line2D([], [], marker="o", linestyle="", markerfacecolor="none",
                       color=TEXT_SECONDARY, label="projected relative")
        )  # fmt: skip
    left.legend(handles=handles, fontsize=7, frameon=False, loc="best")
    fig.tight_layout()
    return _save(fig, path)


def _empty_panel(ax, title: str, text: str) -> None:
    """A titled panel without data, saying why (e.g. the unrelated PCA not assessed)."""
    _style(ax)
    ax.set_title(title, color=TEXT, fontsize=9, loc="left")
    _message(ax, text)
    ax.set_xticks([])
    ax.set_yticks([])


def _pca_panel(
    ax,
    pca: PcaResult,
    rows: dict[str, SampleRecord],
    pcs: tuple[int, int],
    has_sex: bool,
    colour: dict[str, str],
    title: str,
) -> None:
    """One PCA panel: filled markers for the PCA samples, open markers for projected ones."""
    _style(ax)
    ax.set_title(title, color=TEXT, fontsize=9, loc="left")
    x, y = pca.coordinates[:, pcs[0] - 1], pca.coordinates[:, pcs[1] - 1]
    projected = set(pca.projected)
    for k, sample in enumerate(pca.samples):
        row = rows[sample]
        marker = SEX_MARKERS.get(row.sex, UNKNOWN_SEX_MARKER) if has_sex else "o"
        if sample in projected:
            ax.scatter([x[k]], [y[k]], s=36, marker=marker, facecolor="none",
                       edgecolor=colour[row.sampling_group], linewidth=1.2, zorder=4)  # fmt: skip
        else:
            ax.scatter([x[k]], [y[k]], s=36, marker=marker, color=colour[row.sampling_group],
                       edgecolor=SURFACE, linewidth=1, zorder=3)  # fmt: skip
    share = pca.variance_share
    ax.set_xlabel(f"PC{pcs[0]} ({share[pcs[0] - 1]:.1%} of variance)", color=TEXT, fontsize=8)
    ax.set_ylabel(f"PC{pcs[1]} ({share[pcs[1] - 1]:.1%} of variance)", color=TEXT, fontsize=8)


WITHIN_COLOUR, ACROSS_COLOUR = "#2a78d6", "#eb6834"  # categorical slots 1 and 2 (validated)
UNKNOWN_COLOUR = "#8b8a86"  # a pair with a sample without a sampling group


def kinship_heterozygosity_figure(pairs: list[PairRow], rows: list[SampleRow], path: Path) -> Path:
    """KING-robust kinship of every pair against the lower observed heterozygosity (H_O) of
    its two samples, coloured by within or across sampling groups (ticket 19). A small H_O
    is a small denominator in KING-robust, so pairs that are very negative because of it
    sit on the left; pairs across differentiated groups sit low at any H_O."""
    by_sample = {row.sample: row for row in rows}
    points: dict[str, tuple[list[float], list[float]]] = {
        "yes": ([], []),
        "no": ([], []),
        "unknown": ([], []),
    }
    for p in pairs:
        a, b = by_sample.get(p.sample_a), by_sample.get(p.sample_b)
        if a is None or b is None or not math.isfinite(p.kinship) or p.degree == "not assessed":
            continue
        low = less_heterozygous(a, b)
        if low is None:
            continue
        xs, ys = points[same_group(a, b)]
        xs.append(low.obs_het)
        ys.append(p.kinship)
    fig, (ax,) = _panels(1, "KING-robust kinship against the lower observed heterozygosity")
    _style(ax)
    for key, label, colour in (
        ("yes", "within a sampling group", WITHIN_COLOUR),
        ("no", "across groups", ACROSS_COLOUR),
        ("unknown", "sampling group unknown", UNKNOWN_COLOUR),
    ):
        xs, ys = points[key]
        if xs:
            ax.scatter(
                xs, ys, s=14, color=colour, edgecolor=SURFACE, linewidth=0.5, label=label, zorder=3
            )
    ax.axhline(0, color=TEXT_SECONDARY, linewidth=0.8)
    ax.set_xlabel("lower observed heterozygosity (H_O) of the pair", color=TEXT, fontsize=8)
    ax.set_ylabel("KING-robust kinship", color=TEXT, fontsize=8)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=7, frameon=False, loc="best")
    else:
        _message(ax, "no pair with a kinship and an observed heterozygosity")
    fig.set_size_inches(6.4, 4.4)
    return _save(fig, path)
