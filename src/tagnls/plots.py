"""Figures written after each run (matplotlib, PNG + SVG).

    species_profile    mol % of each species, one colour per sample (dot plot)
    composition        mol % by total acyl carbons and by double bonds (bars)
    fa_profile         FA composition implied by the TAG table (bars)
    <sample>_tag_fa    TAG mass x FA scan matrix of one sample (heatmap, QC)
    log2_change        log2(sample / reference) per species (diverging heatmap)

Colours follow a validated categorical order (identity), a single-hue blue ramp
(magnitude) and a blue-grey-red diverging scale (sign).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

from .db import parse_fa  # noqa: E402

SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUES = LinearSegmentedColormap.from_list(
    "blues", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
DIVERGING = LinearSegmentedColormap.from_list("bgr", ["#1757ac", "#84b9f3", "#efefef", "#f39a9a", "#c42f30"])

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "legend.frameon": False,
})


def _tag_key(tag: str):
    return parse_fa(tag) if ":" in tag and " " not in tag else parse_fa(tag.split(" ")[0])


def _save(fig, out: Path, name: str, formats) -> list[Path]:
    paths = []
    for fmt in formats:
        p = out / f"{name}.{fmt}"
        fig.savefig(p, dpi=200, bbox_inches="tight")
        paths.append(p)
    plt.close(fig)
    return paths


def _long_tags(results) -> pd.DataFrame:
    rows = []
    for r in results:
        t = r.tags[r.tags.amount_rf > 0]
        rows.append(pd.DataFrame({"sample": r.name, "tag": t.tag, "species": t.species,
                                  "pct": t.profile_pct}))
    df = pd.concat(rows, ignore_index=True)
    df["acyl_carbons"] = [_tag_key(t)[0] for t in df.tag]
    df["double_bonds"] = [_tag_key(t)[1] for t in df.tag]
    return df


def species_profile(results, out, formats, min_pct=1.0):
    df = _long_tags(results)
    samples = [r.name for r in results]
    keep = df.groupby("species").pct.max()
    keep = set(keep[keep >= min_pct].index)
    main = df[df.species.isin(keep)]
    other = (df[~df.species.isin(keep)].groupby("sample", as_index=False).pct.sum()
               .assign(species=f"Other species (< {min_pct:g} %)"))
    order = (main.drop_duplicates("species").assign(k=lambda d: [_tag_key(t) for t in d.tag])
                 .sort_values(["k", "species"]).species.tolist())
    if len(other) and other.pct.sum() > 0:
        order.append(other.species.iloc[0])
        main = pd.concat([main, other], ignore_index=True)
    ypos = {s: i for i, s in enumerate(order)}
    n = len(samples)
    fig, ax = plt.subplots(figsize=(6.4, 0.28 * len(order) + 1.2))
    for i, s in enumerate(samples):
        d = main[main["sample"] == s]
        off = (i - (n - 1) / 2) * min(0.18, 0.7 / max(n, 1))
        ax.scatter(d.pct, [ypos[x] + off for x in d.species], s=26, color=SERIES[i % 8],
                   edgecolor="white", linewidth=0.8, zorder=3, label=s)
    ax.set_yticks(range(len(order)), order)
    ax.invert_yaxis()
    ax.set_xlabel("mol % of TAG")
    ax.set_xlim(left=0)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.grid(axis="y", color=GRID, linewidth=0.4, linestyle=":")
    ax.set_axisbelow(True)
    if n > 1:
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=min(n, 4), handletextpad=0.2)
    ax.set_title("TAG species", loc="left", fontsize=11, pad=22 if n > 1 else 6)
    return _save(fig, out, "species_profile", formats)


def _grouped_bars(ax, table: pd.DataFrame, samples, xlabel):
    x = np.arange(len(table.index))
    n = len(samples)
    w = 0.8 / n
    for i, s in enumerate(samples):
        vals = table[s].to_numpy() if s in table else np.zeros(len(x))
        ax.bar(x + (i - (n - 1) / 2) * w, vals, width=w * 0.92, color=SERIES[i % 8], label=s,
               edgecolor="white", linewidth=0.6)
    ax.set_xticks(x, [str(i) for i in table.index])
    ax.set_xlabel(xlabel)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def composition(results, out, formats):
    df = _long_tags(results)
    samples = [r.name for r in results]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.2), gridspec_kw={"width_ratios": [2.2, 1]})
    by_c = df.pivot_table(index="acyl_carbons", columns="sample", values="pct", aggfunc="sum").fillna(0)
    by_d = df.pivot_table(index="double_bonds", columns="sample", values="pct", aggfunc="sum").fillna(0)
    _grouped_bars(axes[0], by_c, samples, "total acyl carbons")
    _grouped_bars(axes[1], by_d, samples, "total double bonds")
    axes[0].set_ylabel("mol % of TAG")
    axes[0].set_title("By chain length", loc="left", fontsize=11)
    axes[1].set_title("By unsaturation", loc="left", fontsize=11)
    if len(samples) > 1:
        axes[0].legend(loc="upper left", ncol=min(len(samples), 4))
    fig.tight_layout()
    return _save(fig, out, "composition", formats)


def fa_profile(results, out, formats):
    samples = [r.name for r in results]
    t = pd.concat([r.fa_profile.assign(sample=r.name) for r in results])
    table = t.pivot_table(index="fa", columns="sample", values="profile_pct", aggfunc="sum").fillna(0)
    table = table.loc[sorted(table.index, key=parse_fa)]
    fig, ax = plt.subplots(figsize=(max(4.0, 0.55 * len(table) * max(1, len(samples)) ** 0.5 + 1.5), 3.2))
    _grouped_bars(ax, table, samples, "fatty acid")
    ax.set_ylabel("mol % of acyl chains")
    ax.set_title("Fatty acids in TAG", loc="left", fontsize=11)
    if len(samples) > 1:
        ax.legend(loc="upper left", ncol=min(len(samples), 4))
    fig.tight_layout()
    return _save(fig, out, "fa_profile", formats)


def tag_fa_heatmap(result, out, formats):
    # only TAG masses with at least one candidate species (matches of noise peaks
    # at masses no FA combination explains are left out)
    ft = result.features[(result.features.abundance > 0) & result.features.tag.isin(result.tags.tag)]
    m = ft.pivot_table(index="tag", columns="fa", values="abundance", aggfunc="sum")
    m = m.loc[sorted(m.index, key=parse_fa), sorted(m.columns, key=parse_fa)]
    fig, ax = plt.subplots(figsize=(0.45 * len(m.columns) + 2.2, 0.22 * len(m) + 1.2))
    data = np.log10(m.to_numpy(float))
    im = ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=BLUES, interpolation="nearest")
    ax.set_xticks(range(len(m.columns)), m.columns)
    ax.set_yticks(range(len(m.index)), m.index)
    ax.set_xlabel("neutral-loss scan (FA)")
    ax.set_ylabel("TAG (C:D)")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(m.columns)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(m.index)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02)
    unit = result.tags["unit"].iloc[0] if "unit" in result.tags and len(result.tags) else "IS units"
    cb.set_label(f"log10 FA abundance ({unit})")
    cb.outline.set_visible(False)
    ax.set_title(f"{result.name}: FA detected at each TAG mass", loc="left", fontsize=11)
    return _save(fig, out, f"{result.name}_tag_fa", formats)


def log2_change(results, reference, out, formats, min_pct=1.0, clip=3.0):
    df = _long_tags(results)
    w = df.pivot_table(index="species", columns="sample", values="pct", aggfunc="sum")
    w = w[w.max(axis=1) >= min_pct]
    others = [r.name for r in results if r.name != reference]
    tags = df.drop_duplicates("species").set_index("species").tag
    w = w.loc[sorted(w.index, key=lambda s: (_tag_key(tags[s]), s))]
    lfc = np.log2(w[others].div(w[reference], axis=0))
    fig, ax = plt.subplots(figsize=(1.0 * len(others) + 3.2, 0.24 * len(lfc) + 1.4))
    data = lfc.to_numpy(float).clip(-clip, clip)
    im = ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=DIVERGING,
                   norm=TwoSlopeNorm(0, -clip, clip), interpolation="nearest")
    for (i, j), v in np.ndenumerate(lfc.to_numpy(float)):
        if not np.isfinite(v):
            ax.text(j, i, "new" if np.isinf(v) and v > 0 else ("absent" if np.isinf(v) else "n.d."),
                    ha="center", va="center", fontsize=7, color=INK2)
    ax.set_xticks(range(len(others)), [f"{o} / {reference}" for o in others])
    ax.set_yticks(range(len(lfc.index)), lfc.index)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(others)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(lfc.index)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.04)
    cb.set_label(f"log2 fold change (clipped at ±{clip:g})")
    cb.outline.set_visible(False)
    ax.set_title(f"Change relative to {reference}", loc="left", fontsize=11)
    if not np.isfinite(lfc.to_numpy(float)).all():
        fig.text(0.01, -0.01, "n.d.: species not quantified individually in one of the samples "
                 "(absent, or part of a group)", fontsize=7.5, color=INK2, ha="left", va="top")
    return _save(fig, out, "log2_change", formats)


def make_all(results, out: Path, formats=("png", "svg"), min_pct=1.0, reference=None) -> list[Path]:
    out = Path(out)
    paths = []
    paths += species_profile(results, out, formats, min_pct)
    paths += composition(results, out, formats)
    paths += fa_profile(results, out, formats)
    for r in results:
        paths += tag_fa_heatmap(r, out, formats)
    if reference and len(results) > 1:
        if reference not in [r.name for r in results]:
            raise ValueError(f"plots.reference = {reference!r} is not a sample name")
        paths += log2_change(results, reference, out, formats, min_pct)
    return paths
