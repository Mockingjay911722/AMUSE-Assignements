#!/usr/bin/env python3
"""00 — Check the AMUSE environment.

Converted from ``notebooks/00_environment_check.ipynb``.

Verifies that the active Python environment can import the AMUSE framework,
launch a SeBa stellar-evolution worker for a 1 Myr test run, and locate the
optional community workers used later in the pipeline (Huayno and
SecularMultiple).

Usage:
    python pipeline/00_environment_check.py
"""

import argparse
import os
import sys
from importlib.util import find_spec
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Verify the AMUSE installation, SeBa worker, and optional community codes."
    )
    return parser.parse_args()


def main():
    parse_args()

    # Basic interpreter and AMUSE unit sanity check
    print("Python executable:", sys.executable)
    print("Current working directory:", Path.cwd())
    os.environ["OMPI_MCA_btl"] = "^uct"

    from amuse.community.seba import Seba
    from amuse.datamodel import Particle
    from amuse.units import units

    print("1 solar mass =", (1 | units.MSun).in_(units.kg))

    # Minimal 1 Myr SeBa worker smoke test
    print("Starting SeBa...", flush=True)
    # If this runs for more than 30 seconds, check the MPI/sockets channel configuration.
    stellar = Seba()
    try:
        print("Setting metallicity...", flush=True)
        stellar.parameters.metallicity = 0.02

        print("Creating star...", flush=True)
        star = stellar.particles.add_particle(Particle(mass=1.2 | units.MSun))

        print("Evolving star...", flush=True)
        stellar.evolve_model(1 | units.Myr)

        print("\nSuccess!")
        print("Age:", stellar.model_time.in_(units.Myr))
        print("Mass:", star.mass.in_(units.MSun))
        print("Radius:", star.radius.in_(units.RSun))
        print("Luminosity:", star.luminosity.in_(units.LSun))
    finally:
        stellar.stop()

    # Check availability of the orbital dynamics community workers used in steps 03–06
    for module in ("amuse.community.huayno", "amuse.community.secularmultiple"):
        try:
            found = find_spec(module) is not None
        except Exception as exc:
            found = f"Cannot check: {exc}"
        print(f"{module}: {found}")


if __name__ == "__main__":
    main()
