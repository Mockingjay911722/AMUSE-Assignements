"""Render selected, completed native orbit histories into separate MP4s."""

import math
from pathlib import Path
import subprocess
import sys


def _selected_runs(args, root, jobs):
    """Yield the run label, folder, relative MP4 name and registered job."""
    if args.run_dir is not None:
        folder = args.run_dir.expanduser().resolve()
        if not folder.is_dir():
            raise ValueError(f"No such run directory: {folder}")
        yield str(folder), folder, Path("orbit.mp4"), None
        return
    missing = 0
    for job in jobs:
        parts = (job["id"],) if "id" in job else (job["suite"], job["case"])
        key = Path(*parts, job["data_level"])
        folder = root / "runs" / key
        if folder.is_dir():
            yield key.as_posix(), folder, key.parent / (key.name + ".mp4"), job
        else:
            missing += 1
    if missing:
        print(f"{missing} selected job(s) have no saved run directory in {root}.")


def make_movies(args, *, root=None, jobs=None):
    """Inspect or encode runs serially, reporting corrupt results and skipped outcomes separately."""
    from movie_history import IneligibleRun, load_movie_history
    from orbit_movie import prepare_movie, render_movie

    frame_count = args.seconds * args.fps
    if not math.isfinite(frame_count) or frame_count <= 0 or args.height < 360 or args.height % 2:
        raise ValueError("Use a positive finite playback duration and an even height of at least 360 pixels.")
    frames = max(2, round(frame_count))
    selected = list(_selected_runs(args, root, jobs))
    if not selected:
        raise ValueError("No saved runs found for this selection. Supply a campaign --output or a native --run-dir.")
    exact_file = None
    if args.movie_file is not None:
        if len(selected) != 1 or args.movie_file.suffix.lower() != ".mp4":
            raise ValueError("--movie-file requires one selected run and a filename ending in .mp4.")
        exact_file = args.movie_file.expanduser().absolute()
    if args.movie_dir:
        movie_dir = args.movie_dir.expanduser().resolve()
    else:
        movie_dir = selected[0][1] if args.run_dir is not None else root / "movies"
    driver = args.driver.expanduser().resolve() if args.driver else None

    done = existing = skipped = failed = 0
    for label, folder, relative, job in selected:
        dest = exact_file or movie_dir / relative
        try:
            data, columns, metadata, endpoint = load_movie_history(folder, root=root, job=job, driver=driver)
            print(f"{label}: {endpoint}", flush=True)
            if not args.inspect and not args.overwrite and dest.is_file():
                print(f"  Keeping existing movie: {dest}")
                existing += 1
                continue
            rows, basis, parameters, orientation = prepare_movie(
                data, columns, metadata, frames=frames, fps=args.fps, inspect=args.inspect)
            if args.inspect:
                ages = data["age"]
                print(f"  {len(ages):,} saved orbital states, stellar age {ages[0]:.10g} to {ages[-1]:.10g} Myr")
                print(f"  Stellar timeline: {data['timeline_source']}")
                print(f"  {orientation}")
            else:
                render_movie(dest, data, rows, basis, parameters, endpoint, fps=args.fps,
                             height=args.height, title=args.title, overwrite=args.overwrite,
                             orientation_note=orientation)
                print(f"  Wrote {dest}", flush=True)
            done += 1
        except IneligibleRun as exc:
            skipped += 1
            print(f"{label}: skipped ({exc})")
        except FileExistsError as exc:
            if not args.overwrite and dest.is_file():
                print(f"  Keeping existing movie: {dest}")
                existing += 1
            else:
                failed += 1
                print(f"{label}: {exc}", file=sys.stderr)
        except (ValueError, KeyError, TypeError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
            failed += 1
            print(f"{label}: {exc}", file=sys.stderr)
    verb = "inspected" if args.inspect else "rendered"
    print(f"{done} {verb}, {existing} existing, {skipped} ineligible, {failed} failed.")
    if not (done or existing or failed):
        print("No eligible saved production runs reached surface contact or the white-dwarf endpoint.")
    return int(bool(failed) or not (done or existing))
