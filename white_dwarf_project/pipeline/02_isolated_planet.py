#!/usr/bin/env python3
"""02 — A planet around a mass-losing star (isolated adiabatic limit).

Converted from ``notebooks/02_isolated_planet.ipynb``.

Loads a saved SeBa stellar track (by default ``data/stellar_track_pilot.npz``
from ``01_stellar_evolution.py``), evolves an isolated 1.9 M_Earth planet under
adiabatic isotropic stellar mass loss ``a(M_star + m_p) = const``, computes the
geometric envelope-crossing boundary ``a_critical``, and saves summary figures
to ``figures/``.

Usage:
    python pipeline/02_isolated_planet.py
    python pipeline/02_isolated_planet.py --stellar-track data/stellar_track_pilot.npz --show
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np


def locate_project_root(project_root=None):
    """Find ``white_dwarf_project`` from this script, CWD, or an explicit path."""
    if project_root is not None:
        candidate = Path(project_root).expanduser().resolve()
        if (candidate / "notebooks" / "02_isolated_planet.ipynb").is_file():
            return candidate
        raise FileNotFoundError(f"Not a white_dwarf_project folder: {candidate}")

    script_root = Path(__file__).resolve().parents[1]
    if (script_root / "notebooks" / "02_isolated_planet.ipynb").is_file():
        return script_root

    cwd = Path.cwd().resolve()
    for parent in (cwd, *cwd.parents):
        for candidate in (parent, parent / "white_dwarf_project"):
            if (candidate / "notebooks" / "02_isolated_planet.ipynb").is_file():
                return candidate
    raise FileNotFoundError(
        "Run this script from the cloned project, "
        "or pass --project-root to your white_dwarf_project folder."
    )


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compute adiabatic orbital expansion and geometric crossing boundary for an isolated planet."
    )
    parser.add_argument(
        "--stellar-track",
        default="data/stellar_track_pilot.npz",
        help="Path to a saved SeBa NPZ track relative to white_dwarf_project (default: data/stellar_track_pilot.npz).",
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="Path to the white_dwarf_project directory (auto-detected by default).",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Display figures interactively in addition to saving them.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from amuse.units import units

    root = locate_project_root(args.project_root)
    relative = Path(args.stellar_track)
    track_path = (root / relative).resolve()
    if relative.is_absolute() or not track_path.is_relative_to(root):
        raise ValueError("Use a stellar-track path relative to white_dwarf_project.")
    if not track_path.is_file():
        raise FileNotFoundError(
            f"Missing stellar track: {args.stellar_track}. "
            "Run pipeline/01_stellar_evolution.py first, or copy the saved track into this project."
        )

    figure_dir = root / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)

    with np.load(track_path, allow_pickle=False) as loaded:
        track = {key: loaded[key].copy() for key in loaded.files}

    age_Gyr = track["time_Myr"] / 1000
    mass_MSun = track["mass_MSun"]
    radius_AU = track["radius_RSun"] * (1 | units.RSun).value_in(units.au)
    print("Using:", track_path.relative_to(root).as_posix())
    print("Loaded SeBa stellar track with", len(age_Gyr), "outputs")

    # 1. Mass-loss-driven orbital expansion
    planet_mass_MSun = (1.9 | units.MEarth).value_in(units.MSun)
    # Try a few starting distances around the giant-star scale.
    initial_semimajor_axes_AU = np.array([0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0])
    initial_eccentricity = 0.0  # Circular for this first comparison.

    # Adiabatic response. Eccentricity is constant in this approximation.
    expansion_factor = (mass_MSun[0] + planet_mass_MSun) / (mass_MSun + planet_mass_MSun)

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(age_Gyr, radius_AU, color="black", linewidth=2, label="Stellar radius")

    for a0 in initial_semimajor_axes_AU:
        a = a0 * expansion_factor
        q = a * (1 - initial_eccentricity)
        indices = np.flatnonzero(q <= radius_AU)
        label = f"$a_0={a0:g}$ au"
        line, = ax.plot(age_Gyr, q, label=label)
        if len(indices):
            i = int(indices[0])
            ax.scatter(age_Gyr[i], q[i], color=line.get_color(), marker="x", s=45)

    ax.set_yscale("log")
    ax.set_xlabel("Time since ZAMS [Gyr]")
    ax.set_ylabel("Distance [au]")
    ax.set_title("Adiabatic orbital expansion versus stellar envelope")
    ax.legend(ncol=2, frameon=False, fontsize=9)
    ax.grid(alpha=0.2)

    # Focusing on late stellar evolution while still keeping the main sequence visible.
    giant = np.flatnonzero(np.isin(track["stellar_type"], [2, 3, 4, 5, 6]))
    if len(giant):
        ax.set_xlim(max(0, age_Gyr[giant[0]] - 0.1), age_Gyr[-1] + 0.05)

    figure_path = figure_dir / "isolated_planet_pilot.pdf"
    fig.savefig(figure_path, bbox_inches="tight")
    print("Saved:", figure_path)
    if args.show:
        plt.show()
    else:
        plt.close(fig)

    # 2. Geometric crossing boundary
    # For fixed eccentricity, crossing occurs when:
    #   a_0 * (1 - e_0) * (M_star,0 + m_p) / (M_star(t) + m_p) <= R_star(t)
    critical_distance = (
        radius_AU
        * (mass_MSun + planet_mass_MSun)
        / ((mass_MSun[0] + planet_mass_MSun) * (1 - initial_eccentricity))
    )
    i_critical = int(np.argmax(critical_distance))
    a_critical_AU = float(critical_distance[i_critical])
    print(f"Pilot geometric crossing boundary: a0 > {a_critical_AU:.3f} au")
    print("This excludes tides, brown-dwarf perturbations, and detailed envelope physics.")

    print("\nInitial orbit outcomes (sampled stellar track):")
    for a0 in initial_semimajor_axes_AU:
        q = a0 * (1 - initial_eccentricity) * expansion_factor
        crossing = np.flatnonzero(q <= radius_AU)
        label = (
            f"crosses envelope at {age_Gyr[crossing[0]]:.3f} Gyr"
            if len(crossing)
            else "no sampled envelope crossing"
        )
        print(f"  a0 = {a0:4.1f} au: {label}")

    # Inspect the most restrictive saved state.
    print("Most restrictive point in stellar evolution:")
    print(f"Time: {age_Gyr[i_critical]:.6f} Gyr")
    print(f"Stellar mass: {mass_MSun[i_critical]:.4f} Msun")
    print(f"Stellar radius: {radius_AU[i_critical]:.4f} AU")
    print(f"Orbital expansion factor: {expansion_factor[i_critical]:.4f}")
    print(f"Critical initial distance: {critical_distance[i_critical]:.4f} AU")
    print(f"Stellar type: {track['stellar_type'][i_critical]}")

    # The maximum of this curve sets the boundary for the saved track.
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(
        age_Gyr,
        critical_distance,
        color="black",
        linewidth=2,
        label="Instantaneous critical initial distance",
    )
    ax.axhline(
        a_critical_AU,
        color="red",
        linestyle="--",
        label=f"Overall boundary = {a_critical_AU:.3f} AU",
    )
    ax.set_xlabel("Time since ZAMS [Gyr]")
    ax.set_ylabel("Critical initial semimajor axis [AU]")
    ax.set_xlim(5.5, age_Gyr[-1] + 0.02)
    ax.legend(frameon=False)

    boundary_figure_path = figure_dir / "isolated_planet_critical_distance.pdf"
    fig.savefig(boundary_figure_path, bbox_inches="tight")
    print("Saved:", boundary_figure_path)
    if args.show:
        plt.show()
    else:
        plt.close(fig)


if __name__ == "__main__":
    main()
