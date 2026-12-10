"""Visualisation for the white-dwarf planet-survival campaign.

Loads ``data/planet_survival_results.csv`` and draws the campaign figures.  All
outcome maps share one categorical encoding:

* **Surface contact**     (planet engulfed)                                -> red
* **Reached WD endpoint** (survived to WD + 100 yr)                        -> green
* **Model stop**          (double averaging no longer valid, undetermined) -> light grey, hatched
* **Settings disagree**   (outcome changes with the coupling resolution)   -> orange outline

Every cell also carries a text label, so the maps stay readable in grayscale and
for colour-blind viewers.  The palette and fonts match the HTML talk
(``AMUSE presentation/html_slides``).

Figures are sized in inches for the space they occupy on a 1280 x 720 slide
(about 96 px per inch), so the font sizes in :data:`THEME` read at roughly
17-20 px on the slide.  :func:`make_figures` saves them at 300 dpi with tight
bounding boxes so no label, legend or title is clipped.
"""

from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

DATADIR = Path(__file__).resolve().parents[1] / "data"
RESULTS_CSV = DATADIR / "planet_survival_results.csv"

# ------------------------------------------------------------------ theme
# Colours copied from the CSS variables of the HTML slides.
THEME = dict(
    ink="#1c2433", muted="#5d6878", accent="#1f4e8c", accent2="#c0582b",
    ok="#2f855a", bad="#b83232", stop_face="#eef0f3", stop_edge="#a7afba",
    grid="#dde3ea", background="#ffffff",
    font=["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    tick=13, label=14.5, title=15.5, cell=11, legend=12.5,
)

# Shared outcome encoding.
OUTCOME = {
    "Surface contact":     dict(face=THEME["bad"], edge="none", hatch="", text="contact",
                                tc="#ffffff", legend="surface contact (engulfed)"),
    "Reached WD endpoint": dict(face=THEME["ok"], edge="none", hatch="", text="WD",
                                tc="#ffffff", legend="reached WD + 100 yr (survives)"),
    "Model stop":          dict(face=THEME["stop_face"], edge=THEME["stop_edge"], hatch="///",
                                text="stop", tc=THEME["muted"],
                                legend="model stop (averaging invalid)"),
    "Settings disagree":   dict(face="#fdf3ee", edge=THEME["accent2"], hatch="",
                                text="flip", tc=THEME["accent2"],
                                legend="n1 and n2 disagree"),
}

# short labels for the n1/n2 outcome codes shown inside "disagree" cells
_SHORT = {
    "surface_contact": "contact",
    "completed_window": "WD",
    "sampled_double_averaging_limit": "stop",
}


@contextmanager
def slide_style():
    """Matplotlib settings that match the HTML slide theme."""
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": THEME["font"],
        "font.size": THEME["tick"],
        "axes.titlesize": THEME["title"],
        "axes.titleweight": "bold",
        "axes.titlecolor": THEME["ink"],
        "axes.titlepad": 10,
        "axes.labelsize": THEME["label"],
        "axes.labelcolor": THEME["ink"],
        "axes.edgecolor": THEME["grid"],
        "xtick.labelsize": THEME["tick"],
        "ytick.labelsize": THEME["tick"],
        "xtick.color": THEME["ink"],
        "ytick.color": THEME["ink"],
        "legend.fontsize": THEME["legend"],
        "legend.frameon": False,
        "figure.facecolor": THEME["background"],
        "axes.facecolor": THEME["background"],
        "savefig.facecolor": THEME["background"],
        "hatch.linewidth": 0.7,
        "hatch.color": THEME["stop_edge"],
        "mathtext.fontset": "custom",
        "mathtext.rm": THEME["font"][0],
        "mathtext.it": THEME["font"][0] + ":italic",
    }
    with mpl.rc_context(rc):
        yield


def load_data():
    """Return the results CSV as a DataFrame."""
    return pd.read_csv(RESULTS_CSV)


def _summaries(df):
    """One row per (suite, case): the case-level outcome is identical on every level."""
    return df[df.record_type == "Numerical summary"].drop_duplicates(["suite", "case"])


def _cell(ax, x, y, case_result, label=None, w=0.92, h=0.88, fontsize=None):
    s = OUTCOME[case_result]
    lw = 2.0 if case_result == "Settings disagree" else 0.8
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=s["face"],
                           edgecolor=s["edge"], hatch=s["hatch"], lw=lw, zorder=2))
    t = ax.text(x, y, label if label is not None else s["text"], ha="center", va="center",
                color=s["tc"], fontsize=fontsize or THEME["cell"], zorder=3, linespacing=1.05,
                fontweight="bold" if case_result != "Model stop" else "normal")
    t._cell_size = (w, h)          # used by _fit_cell_text
    return t


def _fit_cell_text(fig, margin=0.86, min_size=6.5):
    """Shrink cell labels until each fits inside its cell (after the final layout)."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        for t in ax.texts:
            if not hasattr(t, "_cell_size"):
                continue
            w, h = t._cell_size
            x, y = t.get_position()
            (x0, y0), (x1, y1) = ax.transData.transform([(x - w / 2, y - h / 2), (x + w / 2, y + h / 2)])
            while t.get_fontsize() > min_size:
                bb = t.get_window_extent(renderer)
                if bb.width <= margin * (x1 - x0) and bb.height <= margin * (y1 - y0):
                    break
                t.set_fontsize(t.get_fontsize() - 0.5)


def _flip_label(row):
    n1 = _SHORT.get(row.n1_outcome, "?")
    n2 = _SHORT.get(row.n2_outcome, "?")
    return f"n1 {n1}\nn2 {n2}"


def _style_grid_axes(ax):
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0, pad=6)


def _outcome_legend(fig, keys, ncol=2):
    handles = [Patch(facecolor=OUTCOME[k]["face"],
                     edgecolor=OUTCOME[k]["edge"] if OUTCOME[k]["edge"] != "none" else OUTCOME[k]["face"],
                     hatch=OUTCOME[k]["hatch"], lw=1.5, label=OUTCOME[k]["legend"])
               for k in keys]
    return fig.legend(handles=handles, loc="outside lower center", ncol=ncol,
                      handlelength=1.6, handleheight=1.1, columnspacing=1.4)


# ---------------------------------------------------------------- figure 1
def survey_map(data, ax=None):
    """Main survey: initial distance x mutual inclination -> outcome."""
    sv = _summaries(data[data.suite == "survey"])
    a0s = [0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.5, 5.0]
    incls = [0, 30, 45, 60, 70, 80, 90, 120]

    if ax is None:
        fig, ax = plt.subplots(figsize=FIGURES["survey_map"][1], layout="constrained")

    x_of = {"isolated": 0.0}
    for k, i in enumerate(incls):
        x_of[str(int(i))] = k + 1.35          # small gap after the control column
    y_of = {a: len(a0s) - 1 - k for k, a in enumerate(a0s)}

    for _, r in sv.iterrows():
        key = "isolated" if pd.isna(r.inclination_deg) else str(int(r.inclination_deg))
        label = _flip_label(r) if r.case_result == "Settings disagree" else None
        _cell(ax, x_of[key], y_of[r.a0_AU], r.case_result, label=label,
              fontsize=THEME["cell"] - (2 if label else 0))

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels(["no\nBD"] + [f"{i}°" for i in incls])
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([f"{a:g}" for a in a0s])
    ax.set_xlabel("initial mutual inclination  $i_0$")
    ax.set_ylabel("initial planet semi-major axis  $a_0$ [au]")
    ax.set_xlim(-0.55, max(x_of.values()) + 0.55)
    ax.set_ylim(-0.55, len(a0s) - 0.45)
    ax.set_aspect("equal")
    _style_grid_axes(ax)

    counts = sv.case_result.value_counts()
    ax.set_title(
        f"{len(sv)} cases · {counts.get('Surface contact', 0)} contact · "
        f"{counts.get('Reached WD endpoint', 0)} WD · "
        f"{counts.get('Model stop', 0)} stop · "
        f"{counts.get('Settings disagree', 0)} flip",
        fontsize=THEME["label"], fontweight="normal", color=THEME["muted"])
    _outcome_legend(ax.figure, list(OUTCOME))
    return ax


# ---------------------------------------------------------------- figure 2
def tide_grid(data, ax=None):
    """Isolated-planet control: does the tide model flip the outcome?  a0 x tide."""
    iso = _summaries(data[data["case"].str.contains("isolated")])
    a0s = [1.0, 1.2, 1.5]
    variants = ["baseline", "weak_star", "star_tv300", "hurley", "friction_off"]
    labels = ["$t_V$=1 yr", "$t_V$=10 yr", "$t_V$=300 yr", "Hurley\n(envelope)",
              "friction\noff"]

    if ax is None:
        fig, ax = plt.subplots(figsize=FIGURES["tide_grid"][1], layout="constrained")

    x_of = {v: k for k, v in enumerate(variants)}
    y_of = {a: len(a0s) - 1 - k for k, a in enumerate(a0s)}
    by = {(r.a0_AU, r.tide_variant): r for _, r in iso.iterrows()}

    for a in a0s:
        for v in variants:
            r = by.get((a, v))
            if r is None:
                ax.text(x_of[v], y_of[a], "not run", ha="center", va="center",
                        color=THEME["stop_edge"], fontsize=THEME["cell"] - 1, style="italic")
                continue
            _cell(ax, x_of[v], y_of[a], r.case_result)

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels(labels, fontsize=THEME["tick"] - 1)
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([f"{a:g}" for a in a0s])
    ax.set_xlabel("stellar tide prescription")
    ax.set_ylabel("$a_0$ [au]")
    ax.set_xlim(-0.55, len(variants) - 0.45)
    ax.set_ylim(-0.55, len(a0s) - 0.45)
    ax.set_aspect("equal")
    _style_grid_axes(ax)
    ax.set_title("Star + planet only (no brown dwarf)", fontsize=THEME["label"],
                 fontweight="normal", color=THEME["muted"])
    return ax


# ---------------------------------------------------------------- figure 3
def _threshold_rows(data):
    """Planet at 1 au, 1.2 Msun Z=0.02 track, constant tV = 300 yr, e_in = 0.001."""
    sel = data[(data.a0_AU == 1.0) & (data.tide_variant == "star_tv300")
               & (data.initial_star_MSun == 1.2) & (data.Z == 0.02)
               & (data.initial_e_in == 0.001)
               & (data.initial_a_out_AU.isna() | (data.initial_a_out_AU == 15.0))
               & ~data.suite.isin(["wd-evolution", "validation"])]
    return _summaries(sel)


def inclination_threshold(data, ax=None):
    """Kozai onset: outcome vs mutual inclination at a0 = 1 au, a_out = 15 au,
    tV = 300 yr, across companion eccentricity and argument of periapse."""
    sub = _threshold_rows(data)
    incls = [0, 30, 40, 42, 44, 46, 48, 50, 60]
    rows = [("circular", 0.001, None), ("0.1, ω=0°", 0.1, 0.0), ("0.1, ω=90°", 0.1, 90.0),
            ("0.3, ω=0°", 0.3, 0.0), ("0.3, ω=90°", 0.3, 90.0)]

    if ax is None:
        fig, ax = plt.subplots(figsize=FIGURES["inclination_threshold"][1], layout="constrained")

    x_of = {"isolated": 0.0}
    x_of.update({i: k + 1.35 for k, i in enumerate(incls)})
    y_of = {lab: len(rows) - 1 - k for k, (lab, _, _) in enumerate(rows)}

    def row_label(r):
        if pd.isna(r.inclination_deg):
            return "circular"
        for lab, e, w in rows:
            if np.isclose(r.initial_e_out, e) and (w is None or np.isclose(r.initial_omega_out_deg, w)):
                return lab
        return None

    for _, r in sub.iterrows():
        lab = row_label(r)
        if lab is None:
            continue
        x = x_of["isolated"] if pd.isna(r.inclination_deg) else x_of.get(int(r.inclination_deg))
        if x is None:
            continue
        flip = r.case_result == "Settings disagree"
        _cell(ax, x, y_of[lab], r.case_result, label=_flip_label(r) if flip else None,
              fontsize=THEME["cell"] - (2.5 if flip else 1))

    # threshold marker between 40 and 42 degrees
    xt = 0.5 * (x_of[40] + x_of[42])
    ax.plot([xt, xt], [-0.55, len(rows) - 0.45], color=THEME["ink"], lw=1.6, ls=(0, (4, 3)),
            zorder=4, clip_on=False)
    ax.text(xt, len(rows) - 0.35, "40°–42°", ha="center", va="bottom", color=THEME["ink"],
            fontsize=THEME["tick"] - 1, fontweight="bold")

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels(["no\nBD"] + [f"{i}°" for i in incls])
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([lab for lab, _, _ in rows])
    ax.set_xlabel("initial mutual inclination  $i_0$")
    ax.set_ylabel("brown-dwarf $e_{\\rm out}$, $\\omega_{\\rm out}$")
    ax.set_xlim(-0.55, max(x_of.values()) + 0.55)
    ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.set_aspect("equal")
    _style_grid_axes(ax)
    ax.set_title("$a_0$ = 1 au, $a_{\\rm out}$ = 15 au, $t_V$ = 300 yr", pad=26,
                 fontsize=THEME["label"], fontweight="normal", color=THEME["muted"])
    return ax


# ---------------------------------------------------------------- figure 4
GEOMETRY_MODELS = [
    # (case, suite, label)
    ("bd10.5-i40", "orbits", "10.5 au, 40°"),
    ("bd12-i40", "orbits", "12 au, 40°"),
    ("m1.1-z0.03-bd10.5-i40", "stellar", "10.5 au, 40°, 1.1 Msun, Z = 0.03"),
    ("bd40-i0", "orbits", "40 au, 0°"),
    ("bd40-i40", "orbits", "40 au, 40°"),
    ("bd10.5-i0", "orbits", "10.5 au, 0°"),
]


def geometry_scores(data, ax=None):
    """Microlensing compatibility score of surviving systems (initial BD orbit on the y axis)."""
    g = data[data.geometry_score.notna()]
    if ax is None:
        fig, ax = plt.subplots(figsize=FIGURES["geometry_scores"][1], layout="constrained")

    entries = []
    for case, suite, label in GEOMETRY_MODELS:
        rows = g[(g.case == case) & (g.suite == suite)].set_index("data_level")
        if "n2" not in rows.index:
            continue
        entries.append(dict(label=label, n2=rows.loc["n2", "geometry_score"] * 1e6,
                            n1=rows.loc["n1", "geometry_score"] * 1e6 if "n1" in rows.index else np.nan,
                            hits=int(rows.loc["n2", "geometry_hits"]),
                            draws=int(rows.loc["n2", "geometry_draws"]), wd=False))
    wd = g[(g.case == "bd10.5-i40-wd1myr") & (g.data_level == "n2")]
    if len(wd):
        r = wd.iloc[0]
        entries.insert(0, dict(label="10.5 au, 40°, first 1 Myr of WD", n2=r.geometry_score * 1e6,
                               n1=np.nan, hits=int(r.geometry_hits), draws=int(r.geometry_draws),
                               wd=True))

    y = np.arange(len(entries))[::-1]
    xmin, xmax = 1e-10, 1e4
    for yi, e in zip(y, entries):
        color = THEME["accent2"] if e["wd"] else THEME["accent"]
        ax.plot([xmin, e["n2"]], [yi, yi], color=color, lw=2.2, alpha=0.35, zorder=1,
                solid_capstyle="butt")
        ax.plot(e["n2"], yi, "o", ms=11, color=color, zorder=3)
        if np.isfinite(e["n1"]):
            ax.plot(e["n1"], yi, marker="D", ms=8, mfc="none", mec=THEME["ink"], mew=1.5, zorder=4)
        ax.text(1.02, yi, f"{e['hits']} / {e['draws']:,}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=THEME["tick"] - 0.5, color=THEME["muted"])
    ax.text(1.02, len(entries) - 0.45, "hits / draws", transform=ax.get_yaxis_transform(),
            va="bottom", ha="left", fontsize=THEME["tick"] - 0.5, color=THEME["ink"],
            fontweight="bold")

    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-0.6, len(entries) - 0.4)
    ax.set_yticks(y)
    ax.set_yticklabels([e["label"] for e in entries])
    ax.set_xlabel("geometry score × 10$^6$   (●  n2,   ◆ outline  n1)".replace("◆ outline", "open diamond"))
    ax.xaxis.grid(True, color=THEME["grid"], lw=0.8, zorder=0)
    ax.set_xticks([1e-9, 1e-6, 1e-3, 1, 1e3])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("initial brown-dwarf orbit (planet at 1 au)", loc="left",
                 fontsize=THEME["label"], fontweight="normal", color=THEME["muted"])
    return ax


# ---------------------------------------------------------------- export
FIGURES = {
    "survey_map": (survey_map, (7.0, 6.6)),
    "tide_grid": (tide_grid, (6.0, 3.6)),
    "inclination_threshold": (inclination_threshold, (7.6, 4.6)),
    "geometry_scores": (geometry_scores, (7.6, 4.4)),
}


def make_figures(data, figdir=None, dpi=300, formats=("png", "pdf")):
    """Build the campaign figures; save them to ``figdir`` if given."""
    figs = {}
    with slide_style():
        for name, (func, size) in FIGURES.items():
            fig, ax = plt.subplots(figsize=size, layout="constrained")
            func(data, ax)
            _fit_cell_text(fig)
            figs[name] = fig
            if figdir is not None:
                figdir = Path(figdir)
                figdir.mkdir(parents=True, exist_ok=True)
                for fmt in formats:
                    fig.savefig(figdir / f"{name}.{fmt}", dpi=dpi, bbox_inches="tight",
                                pad_inches=0.06)
    return figs
