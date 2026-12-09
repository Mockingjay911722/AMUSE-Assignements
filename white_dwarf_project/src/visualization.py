"""Visualisation for the white-dwarf planet-survival campaign.

Loads ``reference/planet_survival_results.csv`` and draws the three figures of the
short paper, all sharing one categorical outcome encoding:

* **Surface contact**  (planet engulfed)  -> red
* **Reached WD endpoint** (survived)      -> blue
* **Model stop**       (double-averaging broke down, undetermined) -> grey, hatched
* **Settings disagree** (outcome flips between n1 and n2)          -> crosshatched

The two physical outcomes carry colour; the two model limitations are texture-only,
so the figures stay honest in print / grayscale.
"""

from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

DATADIR = Path(__file__).resolve().parents[1] / "reference"
RESULTS_CSV = DATADIR / "planet_survival_results.csv"

# Shared outcome encoding.  "disagree" cells get their flip spelled out per cell.
OUTCOME = {
    "Surface contact":     dict(face="#e34948", edge="none",   hatch="",   text="contact", tc="#ffffff"),
    "Reached WD endpoint": dict(face="#2a78d6", edge="none",   hatch="",   text="WD",      tc="#ffffff"),
    "Model stop":          dict(face="#efede8", edge="#898781", hatch="///", text="stop",   tc="#52514e"),
    "Settings disagree":   dict(face="#ffffff", edge="#0b0b0b", hatch="xxx", text="flip",   tc="#0b0b0b"),
}

# short labels for the n1/n2 outcome codes shown inside "disagree" cells
_SHORT = {
    "surface_contact": "cont",
    "completed_window": "WD",
    "sampled_double_averaging_limit": "stop",
}


def load_data():
    """Return the results CSV as a DataFrame."""
    return pd.read_csv(RESULTS_CSV)


def _cell(ax, x, y, case_result, label=None, w=1.0, h=1.0):
    s = OUTCOME[case_result]
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=s["face"],
                           edgecolor=s["edge"], hatch=s["hatch"], lw=1.0, zorder=2))
    ax.text(x, y, label if label is not None else s["text"],
            ha="center", va="center", color=s["tc"], fontsize=8, zorder=3)


def _flip_label(row):
    n1 = _SHORT.get(row.n1_outcome, "?")
    n2 = _SHORT.get(row.n2_outcome, "?")
    return f"{n1}→{n2}"


def _style_axes(ax):
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#c3c2b7")
    ax.spines["bottom"].set_color("#c3c2b7")
    ax.tick_params(colors="#52514e", length=0)


# ---------------------------------------------------------------- figure 1
def survey_map(data, ax=None):
    """Main survey: initial distance x mutual inclination -> outcome."""
    sv = data[(data.suite == "survey") & (data.record_type == "Numerical summary")] \
             .drop_duplicates("case")
    a0s = [0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.5, 5.0]
    incls = [0, 30, 45, 60, 70, 80, 90, 120]

    if ax is None:
        fig, ax = plt.subplots(figsize=(11, 5.0))

    x_of = {"isolated": 0.0}
    for k, i in enumerate(incls):
        x_of[str(int(i))] = k + 2.0          # gap at x=1 before the numeric axis
    y_of = {a: len(a0s) - 1 - k for k, a in enumerate(a0s)}

    for _, r in sv.iterrows():
        key = "isolated" if pd.isna(r.inclination_deg) else str(int(r.inclination_deg))
        label = _flip_label(r) if r.case_result == "Settings disagree" else None
        _cell(ax, x_of[key], y_of[r.a0_AU], r.case_result, label=label)

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels(["no\ncompanion"] + [f"{i}°" for i in incls], fontsize=9)
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([f"{a:g}" for a in a0s], fontsize=9)
    ax.set_xlabel("mutual inclination", fontsize=10)
    ax.set_ylabel("initial planet semi-major axis  $a_0$ [au]", fontsize=10)
    ax.set_xlim(-0.9, len(incls) + 1.0)
    ax.set_ylim(-0.8, len(a0s) - 0.2)
    ax.set_aspect("equal")
    _style_axes(ax)

    counts = sv.case_result.value_counts()
    ax.set_title(
        f"Main survey (72 cases)  —  {counts.get('Surface contact', 0)} engulfed, "
        f"{counts.get('Reached WD endpoint', 0)} survived, "
        f"{counts.get('Model stop', 0)} undetermined, "
        f"{counts.get('Settings disagree', 0)} resolution-dependent",
        fontsize=10)
    return ax


# ---------------------------------------------------------------- figure 2
def tide_grid(data, ax=None):
    """Isolated-planet control: does the tide model flip the outcome?  a0 x tide."""
    iso = data[(data["case"].str.contains("isolated"))
               & (data.record_type == "Numerical summary")].drop_duplicates("case")
    a0s = [1.0, 1.2, 1.5]
    variants = ["baseline", "weak_star", "hurley", "friction_off", "star_tv300"]
    labels = ["baseline\ntV=1 yr", "weak star\ntV=10 yr", "Hurley\n(evolving)",
              "friction\noff", "constant\ntV=300 yr"]

    if ax is None:
        fig, ax = plt.subplots(figsize=(8.2, 3.2))

    x_of = {v: k for k, v in enumerate(variants)}
    y_of = {a: len(a0s) - 1 - k for k, a in enumerate(a0s)}
    by = {(r.a0_AU, r.tide_variant): r for _, r in iso.iterrows()}

    for a in a0s:
        for v in variants:
            r = by.get((a, v))
            if r is None:
                continue
            _cell(ax, x_of[v], y_of[a], r.case_result)

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([f"{a:g}" for a in a0s], fontsize=9)
    ax.set_xlabel("stellar tide model", fontsize=10)
    ax.set_ylabel("$a_0$ [au]", fontsize=10)
    ax.set_xlim(-0.7, len(variants) - 0.3)
    ax.set_ylim(-0.8, len(a0s) - 0.2)
    ax.set_aspect("equal")
    _style_axes(ax)
    ax.set_title("Isolated planet — the tide model changes the outcome", fontsize=10)
    return ax


# ---------------------------------------------------------------- figure 3
def inclination_threshold(data, ax=None):
    """Kozai onset: outcome vs mutual inclination at fixed a0=1 au, a_out=15 au,
    tV=300 yr, across companion eccentricity and periapse angle."""
    sub = data[(data.suite.isin(["kmt-inclinations", "kmt-eccentric"]))
               & (data.record_type == "Numerical summary")].drop_duplicates("case")
    incls = [0, 30, 40, 50]
    rows = [("e=0.001", None), ("e=0.1 ω=0°", 0.1), ("e=0.1 ω=90°", 0.1),
            ("e=0.3 ω=0°", 0.3), ("e=0.3 ω=90°", 0.3)]

    if ax is None:
        fig, ax = plt.subplots(figsize=(6.5, 4.4))

    def row_key(r):
        e = r.initial_e_out
        w = r.initial_omega_out_deg
        if e == 0.001:
            return "e=0.001"
        return f"e={e:g} ω={int(w)}°"

    x_of = {i: k for k, i in enumerate(incls)}
    y_of = {rl: len(rows) - 1 - k for k, (rl, _) in enumerate(rows)}
    by = {(row_key(r), int(r.inclination_deg)): r
          for _, r in sub.iterrows() if pd.notna(r.inclination_deg)}

    for rl, _ in rows:
        for i in incls:
            r = by.get((rl, i))
            if r is None:
                continue
            label = _flip_label(r) if r.case_result == "Settings disagree" else None
            _cell(ax, x_of[i], y_of[rl], r.case_result, label=label)

    ax.set_xticks(list(x_of.values()))
    ax.set_xticklabels([f"{i}°" for i in incls], fontsize=9)
    ax.set_yticks(list(y_of.values()))
    ax.set_yticklabels([rl for rl, _ in rows], fontsize=8)
    ax.set_xlabel("mutual inclination", fontsize=10)
    ax.set_ylabel("companion orbit", fontsize=10)
    ax.set_xlim(-0.7, len(incls) - 0.3)
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.set_aspect("equal")
    _style_axes(ax)
    ax.set_title("Kozai onset — engulfment begins between 40° and 50°", fontsize=10)
    return ax


def make_figures(data, figdir=None):
    """Build the three paper figures; save PNGs if ``figdir`` is given."""
    figs = {}

    fig, ax = plt.subplots(figsize=(11, 5.0))
    survey_map(data, ax)
    fig.tight_layout()
    figs["survey_map"] = fig

    fig, ax = plt.subplots(figsize=(8.2, 3.2))
    tide_grid(data, ax)
    fig.tight_layout()
    figs["tide_grid"] = fig

    fig, ax = plt.subplots(figsize=(6.5, 4.4))
    inclination_threshold(data, ax)
    fig.tight_layout()
    figs["inclination_threshold"] = fig

    if figdir is not None:
        figdir = Path(figdir)
        figdir.mkdir(parents=True, exist_ok=True)
        for name, f in figs.items():
            f.savefig(figdir / f"{name}.png", dpi=150, bbox_inches="tight")
            f.savefig(figdir / f"{name}.pdf", bbox_inches="tight")
    return figs
