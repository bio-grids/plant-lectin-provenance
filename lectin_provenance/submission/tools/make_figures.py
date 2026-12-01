"""Re-draw the figures in the shared publication style (figure_style/pubstyle.py).

Main Figures 1-4 and 7 come from publication_figures.py (already in pubstyle). Main Figures 5-6 and the
supplementary figures come from the manuscript analysis scripts, which are executed unchanged under a style shim:
pubstyle rcParams, 183 mm maximum width, white panel letters on black discs, output redirected to the figures folder.
Tables written by those scripts are redirected to a scratch folder so canonical tables are never overwritten.

Run (repo root): docker run --rm -u $(id -u):$(id -g) -v $PWD:/workspace -w /workspace \
    firesimulations/md-analysis:2.11.0-r1 python lectin_provenance/submission/tools/make_figures.py
"""
from __future__ import annotations

import json
import os
import runpy
import re
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "figure_style"))
os.chdir(ROOT)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import pubstyle as ps
import workflows.lectin_common as C

MAIN, SUPP = ROOT / "lectin_provenance/figures/main", ROOT / "lectin_provenance/figures/supplementary"
SCRATCH = Path(tempfile.mkdtemp())
MAXW = ps.W2
ps.apply()

# ---- redirect outputs, restyle panels, cap figure width
NAMES = {"fig_07_expanded_pocket_benchmark": ("main", "Figure_05_pocket_benchmark"),
         "fig_11_afdb_pocket_overlays": ("main", "Figure_06_pocket_overlays"),
         "fig_02_corpus_timeline_access": ("supp", "Figure_S2_corpus_structure"),
         "fig_05_sequence_identity_matrix": ("supp", "Figure_S3_candidate_sequence_relationships"),
         "fig_06_family_phylogenies": ("supp", "Figure_S4_family_phylogenies"),
         "fig_04_plddt_calibration": ("supp", "Figure_S5_control_set_pocket_confidence"),
         "fig_10_hmm_baseline": ("supp", "Figure_S6_profile_hmm_baseline"),
         "fig_12_homologue_filtered_recognition": ("supp", "Figure_S7_homologue_filtered_recognition"),
         "fig_09_fragment_sweep_and_leakage": ("supp", "Figure_S8_peptide_length_sweep"),
         "fig_03_rank_acceptability": ("supp", "Figure_S9_rank_uncertainty")}


SUPPLEMENT_NUMBERS = json.loads(Path(__file__).with_name("supplement_numbering.json").read_text())["Figure"]


def save_fig(fig, directory, name):
    where, out = NAMES[name]
    if where == "supp":
        out = re.sub(r"^Figure_S(\d+)_", lambda match: f"Figure_S{SUPPLEMENT_NUMBERS[match[1]]}_", out)
    ps.save(fig, MAIN if where == "main" else SUPP, out)


def panel(ax, letter, title, grid="y"):
    """Place a panel badge and title above the axes."""
    ps.panel_badge(ax, letter.lower(), dx=0.0, dy=1.075)
    ax.annotate(title, (0, 1), xycoords="axes fraction", xytext=(11, 7.5), textcoords="offset points",
                fontsize=7, ha="left", va="bottom", annotation_clip=False)
    if grid:
        ax.grid(axis=grid, color=ps.GRID, lw=0.5)
    ax.tick_params(length=2.5, pad=2)


C.save_fig, C.panel = save_fig, panel
C.save_table = lambda frame, directory, name: frame.to_csv(SCRATCH / f"{name}.csv", index=False)
_dump = C.dump_numbers
C.dump_numbers = lambda numbers, directory, name="results_summary": _dump(numbers, SCRATCH, name)

_subplots, _figure = plt.subplots, plt.figure


def _cap(kw):
    fs = kw.get("figsize")
    if fs and fs[0] > MAXW:
        k = MAXW / fs[0]
        kw["figsize"] = (fs[0] * k, fs[1] * k * 1.12)
    return kw


plt.subplots = lambda *a, **kw: _subplots(*a, **_cap(kw))
plt.figure = lambda *a, **kw: _figure(*a, **_cap(kw))

DEFAULT_SCRIPTS = ["pocket_benchmark_analysis", "build_exhibits", "plot_trees",
                   "hmm_baseline_analyze", "homologue_filter_figure", "fragment_study_analyze"]
SCRIPTS = sys.argv[1:] or DEFAULT_SCRIPTS
ANALYSES = ROOT / "lectin_provenance/src/analyses"
PATCHES = {"pocket_benchmark_analysis": [
    ('a.legend(fontsize=6.3, loc="lower left", ncols=2, title="squares: original control; circles: expansion; hollow: secondary stratum", title_fontsize=6.3)',
     'a.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncols=3, title="squares: original control; circles: expansion; hollow: secondary stratum", title_fontsize=6)'),
    ('fontsize=7)\na.set_ylabel("Pocket C', 'fontsize=5.5, rotation=45, ha="right")\na.set_ylabel("Pocket C'),
    ('"Ginkbi-\\nlobin"', '"Ginkbilobin"'), ('"Chitinase-\\nlike"', '"Chitinase-like"'), ('"GNA-\\nlike"', '"GNA-like"'),
    ('\\nn={int(', ' n={int(')],
    "build_exhibits": [
        ('a.set_xticks(range(len(ct)), [f"{int(i.left)}–{int(i.right)-1}" for i in ct.index], rotation=35, ha="right", fontsize=7.5)',
         'a.set_xticks(range(len(ct)), [f"{int(i.left)}–{int(i.right)-1}" for i in ct.index], rotation=35, ha="right", fontsize=6)'),
        ('a.set_ylabel("Included records"); a.legend(fontsize=7); panel(a, "A", "Publication years of included records")',
         'a.set_ylabel("Included records", fontsize=6.5); a.legend(fontsize=6, frameon=False); panel(a, "A", "Publication years of included records")'),
        ('a.set_yticks(range(len(per)), per.index, fontsize=7.5); a.set_xlabel("Included records per dossier")',
         'a.set_yticks(range(len(per)), per.index, fontsize=5.8); a.set_xticks([0, 1, 2, 3]); a.tick_params(axis="x", labelsize=6); a.set_xlabel("Included records per dossier", fontsize=6.5)'),
    ]}


def run(s):
    src = (ANALYSES / f"{s}.py").read_text()
    for a, b in PATCHES.get(s, []):
        if a not in src:
            print("patch not found:", a[:50])
        src = src.replace(a, b)
    g = {"__name__": "__main__", "__file__": str(ANALYSES / f"{s}.py")}
    exec(compile(src, str(ANALYSES / f"{s}.py"), "exec"), g)


def publication_figures() -> None:
    from lectin_provenance.src.analyses import publication_figures as figures

    names = {
        "fig_01_evidence_alluvial_and_mass_ledger": "Figure_01_provenance_framework",
        "fig_02_endpoint_matrix_and_concentration": "Figure_02_endpoint_evidence",
        "fig_03_sequence_recognition": "Figure_03_sequence_recognition",
        "fig_04_candidate_identification_dashboard": "Figure_04_peptide_identification",
        "fig_05_rank_uncertainty_and_readiness": "Figure_07_rank_uncertainty",
    }
    figure_output = figures.FIG
    with tempfile.TemporaryDirectory() as temporary:
        figures.FIG = Path(temporary)
        try:
            for draw in (figures.fig1, figures.fig2, figures.fig3, figures.fig4, figures.fig5):
                draw()
            for source, target in names.items():
                for suffix in (".pdf", ".png", ".svg"):
                    shutil.copyfile(figures.FIG / (source + suffix), MAIN / (target + suffix))
        finally:
            figures.FIG = figure_output


def build_all() -> None:
    from PIL import Image

    publication_figures()
    for name in ("pocket_benchmark_analysis", "build_exhibits", "hmm_baseline_analyze", "fragment_study_analyze"):
        print("running", name, flush=True)
        run(name)
    for name in ("fig_supp_redraw.py", "fig_overlays.py", "fig_workflow.py", "fig_graphical_abstract.py"):
        runpy.run_path(str(Path(__file__).with_name(name)), run_name="__main__")
    for folder in (MAIN, SUPP):
        for png in folder.glob("Figure_*.png"):
            svg = png.with_suffix(".svg")
            svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
            with Image.open(png) as im:
                im.convert("RGB").save(png.with_suffix(".tiff"), compression="tiff_lzw", dpi=(450, 450))


if SCRIPTS == ["all"]:
    build_all()
elif SCRIPTS == ["publication"]:
    publication_figures()
else:
    for name in SCRIPTS:
        print("running", name, flush=True)
        run(name)
