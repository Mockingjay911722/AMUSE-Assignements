"""Step 7: campaign figures for the paper and the talk.

Reads ``data/planet_survival_results.csv`` and writes four figures with the
slide theme from ``src/visualization.py`` (300 dpi PNG + vector PDF, tight
bounding boxes so nothing is clipped):

1. ``survey_map``             main survey, a0 x mutual inclination -> outcome
2. ``tide_grid``              isolated planet, the tide model flips the outcome
3. ``inclination_threshold``  Kozai onset between 40 and 42 deg (a0 = 1 au, a_out = 15 au)
4. ``geometry_scores``        compatibility of survivors with KMT-2020-BLG-0414L

Usage (from anywhere inside ``white_dwarf_project/``)::

    python pipeline/07_visualization.py                     # -> figures/campaign/
    python pipeline/07_visualization.py --outdir DIR --show
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
while not (ROOT / "src" / "visualization.py").exists():
    ROOT = ROOT.parent
sys.path.insert(0, str(ROOT))

import matplotlib

parser = argparse.ArgumentParser(description="Make the planet-survival campaign figures.")
parser.add_argument("--outdir", type=Path, default=ROOT / "figures" / "campaign",
                    help="output directory (default: figures/campaign)")
parser.add_argument("--dpi", type=int, default=300, help="PNG resolution (default 300)")
parser.add_argument("--show", action="store_true", help="also open the figures on screen")
args = parser.parse_args()
if not args.show:
    matplotlib.use("Agg")

import matplotlib.pyplot as plt
from src.visualization import load_data, make_figures

data = load_data()
print(f"{len(data)} rows, {data.case.nunique()} unique cases, {len(data.columns)} columns")

figs = make_figures(data, args.outdir, dpi=args.dpi)
for name in figs:
    print(f"wrote {args.outdir / name}.png / .pdf")

# Resolution sensitivity: the survey cases whose outcome flips between n1 and n2
sv = data[(data.suite == "survey") & (data.record_type == "Numerical summary")].drop_duplicates("case")
cols = ["case", "a0_AU", "inclination_deg", "n1_outcome", "n2_outcome"]
print("\nResolution-dependent survey cases:")
print(sv[sv.case_result == "Settings disagree"][cols].to_string(index=False))

if args.show:
    plt.show()
