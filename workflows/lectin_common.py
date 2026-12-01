"""Shared helpers for the manuscript analyses and figures.

The analysis scripts read the saved tables and write to ``lectin_provenance/outputs/{article_figures,article_tables}``.
Run from the repository root, inside ``firesimulations/md-analysis:2.11.0-r1``.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, BLUE, TEAL, ORANGE = "#172d3c", "#526572", "#28658c", "#007b73", "#b65327"
PURPLE, GOLD, RED, LIGHT, GRID = "#6b4c9a", "#b08a1a", "#a8323e", "#dbe5ea", "#e0e7eb"
CATEGORICAL = [BLUE, ORANGE, TEAL, PURPLE, GOLD, RED, "#4d4d4d", "#7aa6c2"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titleweight": "bold",
    "axes.titlesize": 10, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": "#9aaab2", "pdf.fonttype": 42,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.facecolor": "white",
})


def paths(paper_dir: str):
    base = ROOT / paper_dir / "outputs"
    fig, tab = base / "article_figures", base / "article_tables"
    fig.mkdir(parents=True, exist_ok=True)
    tab.mkdir(parents=True, exist_ok=True)
    return fig, tab


def panel(ax, letter, title, grid="y"):
    ax.set_title(f"{letter}   {title}", loc="left", pad=10)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.65)
    ax.tick_params(length=0, pad=4)


def save_fig(fig, directory: Path, name: str):
    fig.set_dpi(400)
    fig.savefig(directory / f"{name}.png", dpi=400, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(directory / f"{name}.pdf", bbox_inches="tight", pad_inches=0.12,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def save_table(frame: pd.DataFrame, directory: Path, name: str):
    frame.to_csv(directory / f"{name}.csv", index=False, lineterminator="\n")


def dump_numbers(numbers: dict, directory: Path, name="results_summary"):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)
    def keys(o):
        if isinstance(o, dict):
            return {(" | ".join(map(str, k)) if isinstance(k, tuple) else str(k)): keys(v) for k, v in o.items()}
        if isinstance(o, list):
            return [keys(v) for v in o]
        return o
    (directory / f"{name}.json").write_text(json.dumps(keys(numbers), indent=2, default=conv) + "\n")


def boot_ci(values, n_boot=2000, seed=2026, stat=np.mean, alpha=0.05):
    values = np.asarray(values, float)
    values = values[~np.isnan(values)]
    if len(values) == 0:
        return (np.nan, np.nan, np.nan)
    rng = np.random.default_rng(seed)
    draws = [stat(rng.choice(values, len(values))) for _ in range(n_boot)]
    return (float(stat(values)), float(np.percentile(draws, 100 * alpha / 2)),
            float(np.percentile(draws, 100 * (1 - alpha / 2))))


def fmt(x, d=3):
    return "NA" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{d}f}"
