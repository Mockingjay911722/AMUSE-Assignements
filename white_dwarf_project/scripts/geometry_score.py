#!/usr/bin/env python3
"""Compare WD orbits with the five event-epoch observables of KMT-2020-BLG-0414 Wide-NE.

Zhang et al. (2024), Table 2 and Extended Data Table 1, doi:10.1038/s41550-024-02375-9.
Zang et al. (2021), section 4 and Table 4 (wide, u0>0), doi:10.1088/1674-4527/21/9/239.
The product of marginal Gaussian kernels ignores their covariance, the light-curve
selection function and priors implicit in the cited studies. The score serves as a
ranking diagnostic. Each draw uses one line of sight, one secular state, and
independent uniform mean anomalies for both double-averaged orbits. It fits no
mutual inclination.
"""
from bisect import bisect_left
import csv
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np


G = 39.4852492465  # same AU^3 / (MSun yr^2) as the orbital integrator
WD_TYPES = (10, 11, 12)
TAIL = "WD continuation"
# planet separation (AU), BD separation (AU), psi (rad), ds/dt (AU/yr), dalpha/dt (rad/yr)
TARGET = np.array([2.07, 22.3, -0.737, -0.08, 0.27])
LOW = np.array([0.11, 1.5, 0.015, 0.15, 0.11])
HIGH = np.array([0.22, 2.4, 0.015, 0.15, 0.11])
BASE = "campaign run_id data_level parent_id stage status reason window wd_mass_MSun".split()
COVERAGE = "secular_samples secular_span_yr max_saved_gap_yr seed".split()
METRICS = """draws log_score score mc_relative_error effective_draws all_1sigma_hits
all_1sigma_fraction separations_1sigma_fraction motion_1sigma_fraction
folded_psi_log_score geometry_weight_e_lt_0p2_fraction direct_log_score direct_mc_relative_error""".split()
COLUMNS = BASE + COVERAGE + METRICS + [
    "matched_time_bins", "total_time_bins", "matched_bin_fraction", "matched_bin_mask",
    "half_score_time_fraction"]
BIN_COLUMNS = BASE + ["seed", "time_bin", "wd_start_yr", "wd_end_yr",
                       "hard_fraction_low95", "hard_fraction_high95"] + METRICS


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_csv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", newline="", encoding="utf-8",
                                     dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        except BaseException:
            temp.unlink(missing_ok=True)
            raise
    os.replace(temp, path)


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def orbit_frame(states, side):
    """Read the actual saved periapse and orbital angular momentum, once per epoch."""
    a = np.atleast_1d(states[f"a_{side}_AU"])
    e = np.atleast_1d(states[f"e_{side}"])
    h, ev = [np.column_stack([states[f"{prefix}_{side}_{axis}"] for axis in "xyz"])
             for prefix in ("h", "ev")]
    hn, en = np.linalg.norm(h, axis=1), np.linalg.norm(ev, axis=1)
    if (not all(np.isfinite(v).all() for v in (a, e, hn, en)) or np.any(a <= 0)
            or np.any((e < 0) | (e >= 1)) or np.any(hn <= 0)
            or not np.allclose(en, e, rtol=2e-6, atol=1e-9)):
        raise ValueError(f"Invalid orbital elements or saved vectors on the {side} orbit")
    h = h / hn[:, None]
    peri = ev - dot(h, ev)[:, None] * h
    circular = en <= 1e-12
    if np.any(circular):
        normal = h[circular]
        peri[circular] = np.cross(normal, np.eye(3)[np.argmin(np.abs(normal), axis=1)])
    length = np.linalg.norm(peri, axis=1)
    if np.any(length <= 0) or not np.allclose(length[~circular], en[~circular], rtol=1e-5, atol=1e-10):
        raise ValueError(f"Nonperpendicular orbital vectors on the {side} orbit")
    peri /= length[:, None]
    return a, e, peri, np.cross(h, peri)


def solve_kepler(mean, e):
    """Solve for eccentric anomaly in elliptic two-body motion."""
    mean = np.remainder(mean, 2*np.pi)
    E = np.where(e < .8, mean, np.pi)
    for _ in range(12):
        delta = (E - e*np.sin(E) - mean) / (1 - e*np.cos(E))
        E -= delta
        if np.max(np.abs(delta)) < 1e-13:
            break
    bad = np.abs(E - e*np.sin(E) - mean) > 1e-13
    if np.any(bad):
        eb = np.broadcast_to(e, mean.shape)[bad]
        mb = mean[bad]
        lo, hi = mb - eb, mb + eb
        for _ in range(50):
            mid = (lo + hi) / 2
            left = mid - eb*np.sin(mid) < mb
            lo, hi = np.where(left, mid, lo), np.where(left, hi, mid)
        E[bad] = (lo + hi) / 2
    return E


def kepler_vectors(frame, index, mean, mass=None):
    a, e, peri, transverse = (v[index] for v in frame)
    E = solve_kepler(mean, e)
    cosE, sinE = np.cos(E), np.sin(E)
    beta = np.sqrt((1-e)*(1+e))
    r = (a*(cosE-e))[:, None]*peri + (a*beta*sinE)[:, None]*transverse
    if mass is None:
        return r
    speed = np.sqrt(G*mass/a) / (1-e*cosE)
    v = (-speed*sinE)[:, None]*peri + (speed*beta*cosE)[:, None]*transverse
    return r, v


def observables(rp, vp, rb, los):
    """Use one oriented sky plane; psi = PA_planet - PA_BD, alpha = PA_source - PA_planet."""
    p = rp - dot(rp, los)[:, None]*los
    b = rb - dot(rb, los)[:, None]*los
    sp, sb = np.linalg.norm(p, axis=1), np.linalg.norm(b, axis=1)
    psi = np.arctan2(dot(los, np.cross(b, p)), dot(b, p))
    with np.errstate(divide="ignore", invalid="ignore"):
        ds = dot(p, vp) / sp
        dalpha = -dot(los, np.cross(p, vp)) / sp**2
    return np.column_stack((sp, sb, psi, ds, dalpha))


def residuals(obs):
    diff = obs - TARGET
    diff[:, 2] = (diff[:, 2] + np.pi) % (2*np.pi) - np.pi
    return diff / np.where(diff < 0, LOW, HIGH)


def logsum(x):
    return np.logaddexp.reduce(x)


def wilson(hits, n):
    z = 1.959963984540054
    p = hits / n
    scale = 1 + z*z/n
    mid = (p + z*z/(2*n)) / scale
    radius = z/scale * math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    return max(0., mid-radius), min(1., mid+radius)


def sky_angle(p, b, los):
    return np.arctan2(dot(los, np.cross(b, p)), dot(b, p))


def wrapped_density(delta, rho):
    """Wrapped Cauchy angle density multiplied by 2*pi."""
    return (1-rho*rho) / ((1-rho)**2 + 4*rho*np.sin(delta/2)**2)


def guided_outer(frame, index, planet, outer, los, u):
    """Target the projected Jacobi angle; return new r and q(M)/p(M) for each proposal.

    q(psi) is a normalized wrapped Cauchy mixture. dpsi/dM in absolute value is
    abs(hhat.los) * a^2 sqrt(1-e^2) / s_out^2, by the projected area law.
    Both target kernels below use the exact WD-centred angle, including reflex.
    """
    a, e, peri, transverse = (v[index] for v in frame)
    normal = np.cross(peri, transverse)
    nh = dot(normal, los)
    p = planet - dot(planet, los)[:, None]*los
    pnorm = np.linalg.norm(p, axis=1)
    good = (np.abs(nh) > 1e-8) & (pnorm > 1e-12)
    phat = p / np.maximum(pnorm, 1e-15)[:, None]
    rho = np.exp(-.035)
    center = np.where(u[:, 0] < .85, TARGET[2], -TARGET[2])
    psi = center + 2*np.arctan((1-rho)/(1+rho)*np.tan(np.pi*(u[:, 1]-.5)))
    sky = np.cos(psi)[:, None]*phat - np.sin(psi)[:, None]*np.cross(los, phat)
    # Lift the ray in the sky back into the outer plane, avoiding division by nh.
    ray = np.abs(nh)[:, None]*sky - (np.sign(nh)*dot(sky, normal))[:, None]*los
    ray /= np.maximum(np.linalg.norm(ray, axis=1), 1e-300)[:, None]
    radius = a*(1-e)*(1+e)/(1+e*dot(ray, peri))
    candidate = radius[:, None]*ray
    if not good.all():
        candidate[~good] = outer[~good]  # coincident proposals give the uniform estimate
    def ratio(r):
        b = r - dot(r, los)[:, None]*los
        theta = sky_angle(p, b, los)
        density = .85*wrapped_density(theta-TARGET[2], rho) + .15*wrapped_density(theta+TARGET[2], rho)
        jac = np.abs(nh)*a*a*np.sqrt((1-e)*(1+e))/np.maximum(dot(b, b), 1e-300)
        return np.where(good, density*jac, 1.)
    return candidate, ratio(outer), ratio(candidate)


def kernel(obs):
    dev = residuals(obs)
    dev[~np.isfinite(dev)] = np.inf
    square = dev*dev
    fixed = square[:, 0] + square[:, 1] + square[:, 3] + square[:, 4]
    lw = -.5*(fixed + square[:, 2])
    folded = (np.abs(obs[:, 2]) - abs(TARGET[2])) / LOW[2]
    lf = -.5*(fixed + folded*folded)
    return lw, lf, np.abs(dev) <= 1.


def sample_bin(frames, masses, planet_mass, bounds, interval, n, seed, bin_index):
    rng = np.random.default_rng(np.random.SeedSequence([seed, bin_index]))
    guide_rng = np.random.default_rng(np.random.SeedSequence([seed, bin_index, 1]))
    lsum = lsum2 = lfold = llowe = direct = direct2 = -np.inf
    nhit = nsep = nmotion = 0
    for start in range(0, n, 16384):
        size = min(n - start, 16384)
        # Reserve a time variate at endpoints too, to align common random numbers.
        u = rng.random((size, 5))
        if bounds is None:
            index = slice(0, 1)
        else:
            times = interval[0] + (interval[1] - interval[0])*u[:, 0]
            index = np.searchsorted(bounds, times)
        mass = masses[index]
        rp, vp = kepler_vectors(frames[0], index, 2*np.pi*u[:, 1], mass + planet_mass)
        rout = kepler_vectors(frames[1], index, 2*np.pi*u[:, 2])
        reflex = (planet_mass/(mass + planet_mass))[:, None]*rp
        z, az = 2*u[:, 3]-1, 2*np.pi*u[:, 4]
        s = np.sqrt((1-z)*(1+z))
        los = np.column_stack((s*np.cos(az), s*np.sin(az), z))
        raw, folded, inside = kernel(observables(rp, vp, rout+reflex, los))
        direct, direct2 = np.logaddexp(direct, logsum(raw)), np.logaddexp(direct2, logsum(2*raw))
        guided, ratio0, ratio1 = guided_outer(frames[1], index, rp, rout, los, guide_rng.random((size, 2)))
        extra, extra_fold, _ = kernel(observables(rp, vp, guided+reflex, los))
        # One uniform and one guided phase per independent draw (balance heuristic).
        # E_p[f/(1+q/p)] + E_q[f/(1+q/p)] = E_p[f]. Compute the variance per pair.
        lw = np.logaddexp(raw - np.log1p(ratio0), extra - np.log1p(ratio1))
        lf = np.logaddexp(folded - np.log1p(ratio0), extra_fold - np.log1p(ratio1))
        lsum, lsum2 = np.logaddexp(lsum, logsum(lw)), np.logaddexp(lsum2, logsum(2*lw))
        lfold = np.logaddexp(lfold, logsum(lf))
        is_low = np.broadcast_to(frames[0][1][index] < .2, (size,))
        if np.any(is_low):
            llowe = np.logaddexp(llowe, logsum(lw[is_low]))
        nhit += int(np.all(inside, axis=1).sum())
        nsep += int(np.all(inside[:, :2], axis=1).sum())
        nmotion += int(np.all(inside[:, 3:], axis=1).sum())
    if not np.isfinite(lsum) or not np.isfinite(direct):
        raise ValueError("No finite projected geometry")
    return dict(n=n, total=lsum, second=lsum2, direct=direct, direct2=direct2,
                folded=lfold, lowe=llowe, hits=nhit, sep=nsep, motion=nmotion)


def summarize(parts):
    """Time-stratified mean, its MC standard error, and concentration of the weights."""
    n = np.asarray([p["n"] for p in parts])
    logn, count = np.log(n), len(parts)
    def moments(first, second):
        per_bin = np.array([p[first] for p in parts]) - logn
        per_bin2 = np.array([p[second] for p in parts]) - logn
        scale = per_bin.max()
        mu = np.exp(per_bin - scale)
        second_per_n = np.exp(per_bin2 - logn - 2*scale)
        var_mean = np.maximum(0., (n*second_per_n - mu*mu)/(n-1))
        return scale + np.log(mu.mean()), np.sqrt(var_mean.sum())/mu.sum(), mu.sum()**2/second_per_n.sum()
    meanlog, rel, eff = moments("total", "second")
    logdirect, direct_rel, _ = moments("direct", "direct2")

    conditional_low = logsum(np.array([p["lowe"] for p in parts]) - logn) - math.log(count) - meanlog
    def fraction(key):
        return float(np.mean([p[key]/p["n"] for p in parts]))
    return dict(draws=int(n.sum()), log_score=meanlog, score=np.exp(meanlog),
                mc_relative_error=rel, effective_draws=eff,
                direct_log_score=logdirect, direct_mc_relative_error=direct_rel,
                all_1sigma_hits=sum(p["hits"] for p in parts), all_1sigma_fraction=fraction("hits"),
                separations_1sigma_fraction=fraction("sep"), motion_1sigma_fraction=fraction("motion"),
                folded_psi_log_score=logsum(np.array([p["folded"] for p in parts]) - logn) - math.log(count),
                geometry_weight_e_lt_0p2_fraction=float(np.clip(np.exp(conditional_low), 0., 1.)))


def score_states(states, times, planet_mass, draws, seed, bins, row):
    masses = np.atleast_1d(states["mass_MSun"])
    if not np.isfinite(masses).all() or np.any(masses <= 0) or not np.isfinite(planet_mass) or planet_mass <= 0:
        raise ValueError("Masses must be finite and positive")
    frames = [orbit_frame(states, side) for side in ("in", "out")]
    bounds = None
    if times is None:
        edges, bins = np.zeros(2), 1
        span = gap = 0.
    else:
        t = np.asarray(times, dtype=float) - times[0]
        if len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
            raise ValueError("Invalid WD sampling times")
        span = t[-1]
        gap = np.diff(t).max()
        bounds = t[:-1] + np.diff(t)/2
        edges = np.linspace(0., span, bins+1)
    count, leftover = divmod(draws, bins)
    if count < 2:
        raise ValueError("Need at least two draws per time bin")
    common = {**row, "wd_mass_MSun": masses[-1], "seed": seed, "status": "scored"}
    parts, bin_rows = [], []
    for i in range(bins):
        interval = edges[i:i+2]
        part = sample_bin(frames, masses, planet_mass, bounds, interval,
                          count + int(i < leftover), seed, i)
        parts.append(part)
        if times is not None:
            lo, hi = wilson(part["hits"], part["n"])
            bin_rows.append(dict(**common, time_bin=i+1, wd_start_yr=interval[0], wd_end_yr=interval[1],
                                 hard_fraction_low95=lo, hard_fraction_high95=hi, **summarize([part])))
    out = dict(**common, secular_samples=len(masses), secular_span_yr=span, max_saved_gap_yr=gap,
               **summarize(parts))
    if times is not None:
        mask = "".join("1" if p["hits"] else "0" for p in parts)
        log_means = np.array([part["total"] - math.log(part["n"]) for part in parts])
        ordered = np.sort(np.exp(log_means - log_means.max()))[::-1]
        cumulative = np.cumsum(ordered)
        half = 0.5*cumulative[-1]
        index = int(np.searchsorted(cumulative, half))
        before = cumulative[index-1] if index else 0.
        half_time = (index + (half - before)/ordered[index]) / bins
        out.update(matched_time_bins=mask.count("1"), total_time_bins=bins, half_score_time_fraction=half_time,
                   matched_bin_mask=mask, matched_bin_fraction=mask.count("1")/bins)
    return out, bin_rows


def validate_native(folder):
    record, summary = [read_json(folder/name) for name in ("run.json", "summary.json")]
    if (record["status"] != "completed" or record["inputs"].get("pilot") or summary.get("pilot")
            or any(record[key] != summary[key] for key in ("outcome", "n_states", "n_saved"))):
        raise ValueError("Native completion, count or pilot fields disagree")
    return record, summary


def score_job(folder, row, continuation, seam, duration, args):
    record, summary = validate_native(folder)
    if (summary["outcome"] != "completed_window" or not summary["within_model_domain"]
            or not summary["reached_wd_endpoint"] or not record["inputs"]["physics"]["companion"]):
        return [{**row, "status": "skipped", "reason": summary["outcome"] + " or ineligible endpoint"}], []
    mass = record["inputs"]["cfg"]["m_planet_MSun"]
    cp = read_json(folder/"checkpoint.json")
    if (not cp["terminal"] or cp["time_yr"] != summary["end_time_yr"]
            or cp["n_states"] != summary["n_states"] or cp["n_saved"] != summary["n_saved"]):
        raise ValueError("Terminal checkpoint and run summary disagree")
    if not continuation:
        endpoint, _ = score_states(cp["state"], None, mass, args.draws, args.seed, 1,
                                   {**row, "window": "endpoint"})
        return [endpoint], []
    count = summary["n_saved"]
    history = np.load(folder/"history.npy", mmap_mode="r", allow_pickle=False)
    if history.ndim != 1 or not 1 <= count <= len(history):
        raise ValueError("Malformed native history allocation")
    t = history["time_yr"][:count]
    first = next((p["time_yr"] for p in summary["phase_records"] if p["stellar_type"] in WD_TYPES), None)
    if first is None:
        raise ValueError("Missing first white dwarf time")
    begin = bisect_left(t, first)
    states = history[begin:count]
    if (not len(states) or t[begin] != first or t[-1] != summary["end_time_yr"]
            or not np.isin(states["stellar_type"], WD_TYPES).all()):
        raise ValueError("WD endpoints or stellar types inconsistent with the history")
    if duration is not None and not np.isclose(t[-1]-first, duration, atol=.001, rtol=0):
        raise ValueError("Saved WD span disagrees with requested window")
    history_score, bins = score_states(states, states["time_yr"], mass, args.draws, args.seed, args.bins,
                                       {**row, "window": "wd_history"})
    if seam is None:
        seam = first + 100.
    wd_times = states["time_yr"]
    nearest = np.clip(np.searchsorted(wd_times, seam), 0, len(wd_times)-1)
    if nearest and abs(wd_times[nearest-1] - seam) < abs(wd_times[nearest] - seam):
        nearest -= 1
    if abs(wd_times[nearest] - seam) > 1e-4 or abs(seam-first-100.) > .001:
        return [history_score], bins
    snap, _ = score_states(states[nearest], None, mass, args.draws, args.seed, 1,
                           {**row, "window": "wd100"})
    return [history_score, snap], bins


def _unselected(path, keys, columns):
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as stream:
        table = csv.DictReader(stream)
        if table.fieldnames != columns:
            raise ValueError(f"Unrecognized score table in {path}")
        return [r for r in table if (r["run_id"], r["data_level"]) not in keys]


def score_campaign(root, jobs, *, draws=None, bins=10, seed=414):
    """Update just the selected scores, preserving previously scored job keys."""
    from types import SimpleNamespace
    from collect_results import PROJECT_RESULTS_CSV
    from model_runner import PLAN_SCHEMA, job_key, read_note
    from orbit_worker import case_lock
    if bins < 1 or seed < 0:
        raise ValueError("Expected bins >= 1 and seed >= 0.")
    plan = read_json(root / "plan.json")
    if plan.get("schema") != PLAN_SCHEMA or plan["pilot_age_myr"] is not None:
        raise ValueError(f"Scoring requires a production model campaign in {root}")
    registered = {job_key(j): j for j in plan["jobs"]}
    keys = {job_key(j) for j in jobs}
    if missing := keys - registered.keys():
        raise ValueError(f"Requested models are missing from the output directory: {sorted(missing)}")
    budgets = {}
    if draws is None:
        with PROJECT_RESULTS_CSV.open(newline="", encoding="utf-8") as stream:
            for r in csv.DictReader(stream):
                if r["geometry_draws"]:
                    budgets[r["case"], r["data_level"]] = int(r["geometry_draws"])
    root = Path(root)
    path, detail = root / "geometry_scores.csv", root / "geometry_scores_bins.csv"
    with case_lock(root / ".models.lock"):
        rows = _unselected(path, keys, COLUMNS)
        breakdown = _unselected(detail, keys, BIN_COLUMNS)
        failures = scored = 0
        for key in sorted(keys):
            job = registered[key]
            count = draws if draws is not None else budgets.get(key, 500_000)
            tail = job["stage"] == TAIL
            if count < 2 * (bins if tail else 1):
                raise ValueError("Need at least two geometry draws per bin or snapshot.")
            note = read_note(root, job)
            row = dict(campaign=str(root), run_id=key[0], data_level=key[1], stage=job["stage"],
                       parent_id=job.get("parent_id") or "")
            if note.get("status") != "completed":
                status = note.get("status", "pending")
                rows.append({**row, "status": "skipped", "reason": note.get("reason", status)})
                failures += status != "blocked"
                continue
            try:
                seam = note.get("seam_check", {})
                if tail and not seam.get("matched"):
                    raise ValueError("Missing verified WD+100 yr replay")
                options = SimpleNamespace(draws=count, seed=seed, bins=bins)
                scores, per_bin = score_job(root.joinpath("runs", *key), row, tail, seam.get("time_yr"),
                                            job["stellar"]["wd_after_yr"], options)
                rows.extend(scores)
                breakdown.extend(per_bin)
                scored += sum(r["status"] == "scored" for r in scores)
            except (OSError, ValueError, TypeError, KeyError, IndexError, EOFError) as err:
                rows.append({**row, "status": "invalid", "reason": str(err)})
                print(f"{'/'.join(key)}: {err}", flush=True)
                failures += 1
        write_csv(detail, BIN_COLUMNS, breakdown)
        write_csv(path, COLUMNS, rows)
        print(f"{scored} selected windows scored. Wrote {path} and {detail}.")
    return int(bool(failures))
