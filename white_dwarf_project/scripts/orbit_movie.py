"""Draw the saved secular orbits and stellar stage timeline for a planet-survival movie."""
import math
import os
from pathlib import Path
import tempfile

import numpy as np

# Many of these stages are not relevant to the movie, but I included them for completeness. We could always remove them, I don't think they will pop up in the timeline.
STAGES = {
    0: ("Main sequence", "#ffd38a", 0.08),
    1: ("Main sequence", "#ffd38a", 0.08),
    2: ("Hertzsprung gap", "#ffab67", 0.06),
    3: ("Red giant branch", "#e84b38", 0.26),
    4: ("Core helium burning", "#ffac67", 0.10),
    5: ("Early asymptotic giant branch", "#f37343", 0.14),
    6: ("Thermally pulsing asymptotic giant branch", "#ed523a", 0.24),
    7: ("Helium main sequence", "#e6e9ff", 0.08),
    8: ("Helium Hertzsprung gap", "#f5bd86", 0.08),
    9: ("Helium giant branch", "#ef6d47", 0.15),
    10: ("Helium white dwarf", "#d2e9ff", 0.12),
    11: ("Carbon–oxygen white dwarf", "#d2e9ff", 0.12),
    12: ("Oxygen–neon white dwarf", "#d2e9ff", 0.12),
}


def stage_info(code):
    return STAGES.get(code, (f"Stellar type {code}", "#daccc5", 0.08))


def select_rows(data, frames, closest_hold_frames=0, endpoint_hold_frames=0):
    """Give the short giant and WD stages time on screen, keeping chronological order."""
    code, age = data["stage"], data["age"]
    radius = data["radius"]
    cuts = np.flatnonzero(np.diff(code)) + 1
    starts, ends = np.r_[0, cuts], np.r_[cuts, len(code)]
    clearance = data["clearance"]
    closest = np.argmin(clearance if clearance is not None else data["q"] - radius)
    anchors = [closest, np.argmax(radius)]
    pace_weights, radius_pacing = {}, set()

    rgb = np.flatnonzero(code[starts] == 3)
    if len(rgb):
        first = rgb[0]
        start, end = starts[first], ends[first]
        tip = start + np.argmax(radius[start:end])
        anchors.append(tip)
        # Give the high-radius end of the RGB and the initial contraction their own time.
        swell = start + np.flatnonzero(radius[start:tip + 1] >= 0.35 * radius[tip])[0]
        pace_weights[swell] = 0.17 if swell > start else 0.32
        radius_pacing.add(swell)
        if swell > start:
            pace_weights[start] = 0.15
        if end < len(code) and code[end] == 4:
            he_end = ends[first + 1]
            window = min(2.0, 0.15 * (age[he_end - 1] - age[end]))
            settled = np.searchsorted(age, age[end] + window)
            if end < settled < he_end:
                pace_weights[end], pace_weights[settled] = 0.08, 0.06
                radius_pacing.add(end)

    is_wd = np.isin(code, (10, 11, 12))
    wd_starts = cuts[is_wd[cuts] & ~is_wd[cuts - 1]]
    if len(wd_starts):
        wd = wd_starts[0]
        prior = np.r_[0, cuts[cuts < wd]][-1]
        window = min(0.5, 0.25 * (age[wd] - age[prior]))  # Myr before WD formation
        tail = np.searchsorted(age, age[wd] - window)
        if prior < tail < wd:
            pace_weights[tail] = 0.19

    anchors = np.unique(anchors)
    detailed_cuts = np.union1d(cuts, np.array([index for index in pace_weights if index > 0], dtype=int))
    if frames >= 2 * (len(detailed_cuts) + 1) + len(anchors):
        cuts = detailed_cuts
    else:
        pace_weights, radius_pacing = {}, set()
    segments = np.split(np.arange(len(code)), cuts)
    interior = [anchors[(anchors > group[0]) & (anchors < group[-1])] for group in segments]
    minimum = sum(2 + len(pins) for pins in interior)
    if frames < minimum:
        # Short previews still show both endpoints. Prioritize closest approach,
        # maximum radius, then stage boundaries and evenly spaced samples.
        important = [0, len(code) - 1, closest, int(np.argmax(radius)), *cuts]
        important.extend(np.linspace(0, len(code) - 1, frames, dtype=int))
        selected = sorted(list(dict.fromkeys(important))[:frames])
        selected.extend([len(code) - 1] * (frames - len(selected)))
        return np.asarray(selected, dtype=int)

    available = frames - minimum
    end_hold = min(endpoint_hold_frames, available)
    hold = min(closest_hold_frames, available - end_hold) if clearance is not None else 0
    if end_hold and closest == len(code) - 1:
        hold = 0
    weights = np.array([pace_weights.get(group[0], stage_info(code[group[0]])[2])
                        for group in segments])
    extras = (available - hold - end_hold) * weights / weights.sum()
    whole_extras = extras.astype(int)
    counts = whole_extras + 2
    remainder = available - hold - end_hold - whole_extras.sum()
    counts[np.argsort(-(extras - whole_extras))[:remainder]] += 1
    rows = []
    for group, count, pins in zip(segments, counts, interior):
        times = age[group]
        sample = np.linspace(times[0], times[-1], count)
        if group[0] in radius_pacing and len(group) > 1:
            change = np.r_[0, np.cumsum(np.abs(np.diff(np.log(radius[group]))))]
            if change[-1] > 0:
                elapsed = (times - times[0]) / (times[-1] - times[0])
                progress = 0.6 * elapsed + 0.4 * change / change[-1]
                sample = np.interp(np.linspace(0, 1, count), progress, times)
        right = np.minimum(np.searchsorted(times, sample), len(group) - 1)
        left = np.maximum(right - 1, 0)
        nearest = np.where(times[right] - sample < sample - times[left], right, left)
        if group[0] <= closest <= group[-1]:
            pins = np.r_[pins, np.repeat(closest, hold)]
        rows.extend(np.sort(np.r_[group[nearest], pins]))
    rows.extend([len(code) - 1] * end_hold)
    return np.array(rows)


def playback_rates(ages, fps):
    """Estimate simulated years per video second over a short frame window."""
    frames = np.arange(len(ages))
    half_window = max(1, round(0.15 * fps))
    left = np.maximum(0, frames - half_window)
    right = np.minimum(len(ages) - 1, frames + half_window)
    return (ages[right] - ages[left]) * (1e6 * fps) / (right - left)


def format_playback_rate(years_per_second):
    for factor, unit_name in ((1e9, "Gyr"), (1e6, "Myr"), (1e3, "kyr")):
        if years_per_second >= factor:
            return f"{years_per_second / factor:.3g} {unit_name}/s"
    return f"{years_per_second:.3g} yr/s"


def _saved_vector(columns, prefix, side, rows):
    fields = [f"{prefix}_{side}_{axis}" for axis in "xyz"]
    if all(key in columns for key in fields):
        return np.column_stack([columns[key][rows] for key in fields])
    return None


def _normalized(vectors):
    return vectors / np.linalg.norm(vectors, axis=1)[:, None]


def _orbital_frame(columns, side, rows, normal):
    """Use a saved eccentricity vector when present, or the ascending node as a display convention."""
    peri = np.cross([0.0, 0.0, 1.0], normal)
    equatorial = np.linalg.norm(peri, axis=1) < 1e-12
    peri[equatorial] = (1.0, 0.0, 0.0)
    peri = _normalized(peri)
    eccentricity = _saved_vector(columns, "ev", side, rows)
    saved = np.zeros(len(rows), dtype=bool)
    if eccentricity is not None:
        # Continuation histories populate these vectors only on white-dwarf rows.
        direction = eccentricity - np.sum(eccentricity * normal, axis=1)[:, None] * normal
        saved = np.isfinite(direction).all(axis=1) & (np.linalg.norm(direction, axis=1) > 1e-12)
        peri[saved] = _normalized(direction[saved])
    return (peri, np.cross(normal, peri)), saved


def describe_basis(columns, data, rows):
    """Construct the overview projection using archived vectors or the saved mutual tilt."""
    companion = data["a_out"] is not None
    sides = ("in", "out") if companion else ("in",)
    normals = [_saved_vector(columns, "h", side, rows) for side in sides]
    if all(normal is not None for normal in normals):
        for normal in normals:
            if not np.isfinite(normal).all() or np.any(np.linalg.norm(normal, axis=1) == 0):
                raise ValueError("Invalid orbital angular momentum in saved history.")
        normals = [_normalized(normal) for normal in normals]
        note = "Saved orbital planes" if companion else "Saved orbital plane"
    else:
        z = np.tile([0., 0., 1.], (len(rows), 1))
        if companion:
            if data["inc"] is None:
                raise ValueError("The history needs orbital normals or saved mutual inclinations.")
            tilt = np.deg2rad(data["inc"][rows])
            if not np.isfinite(tilt).all() or np.any((tilt < 0) | (tilt > np.pi)):
                raise ValueError("Invalid mutual inclination in saved history.")
            normals = [np.column_stack((np.zeros(len(rows)), -np.sin(tilt), np.cos(tilt))), z]
            note = "Saved mutual tilt · schematic line of nodes"
        else:
            normals = [z]
            note = "Schematic orbital plane"
    frames, saved = zip(*[_orbital_frame(columns, side, rows, normal)
                          for side, normal in zip(sides, normals)])
    # Categorize zero eccentricity with a missing apsis; its direction is undefined.
    if all(mask.all() for mask in saved):
        note += " · Saved apsides"
    else:
        note += " · Schematic apsides where unsaved"
    return frames, note


def parameter_lines(data, metadata, basis):
    _, run = metadata
    cfg = run.get("inputs", {}).get("cfg", {})
    lines = [f"Planet   $a_0 = {data['a_in'][0]:.3g}$ au, $e_0 = {data['e_in'][0]:.3g}$"]
    if cfg.get("m_planet_MSun") is not None:
        planet_mass = cfg["m_planet_MSun"] * 332_946
        lines[0] += rf", $M_\mathrm{{p}} = {planet_mass:.3g}\,M_\oplus$"
    setup = []
    if data["a_out"] is not None:
        lines.append(f"Brown dwarf   $a_0 = {data['a_out'][0]:.3g}$ au, $e_0 = {data['e_out'][0]:.3g}$")
        if cfg.get("m_bd_MSun") is not None:
            dwarf_mass = cfg["m_bd_MSun"] * 1047.35
            lines[-1] += rf", $M_\mathrm{{BD}} = {dwarf_mass:.3g}\,M_\mathrm{{Jup}}$"
        inner_normal, outer_normal = (np.cross(x[0], y[0]) for x, y in basis)
        tilt = np.rad2deg(np.arccos(np.clip(inner_normal @ outer_normal, -1, 1)))
        setup.append(rf"Mutual inclination  $I_0 = {tilt:.3g}^\circ$")
    if cfg.get("tides_star", cfg.get("tides")) is False:
        setup.append("Stellar tidal friction off")
    elif cfg.get("stellar_tide_prescription") == 1:
        setup.append("Evolving-envelope stellar tides")
    elif cfg.get("tV_star_yr") is not None:
        setup.append(rf"Stellar viscous time  $t_{{\mathrm{{V}},\star}} = {cfg['tV_star_yr']:g}$ yr")
    if data["mass"] is not None:
        setup.append(rf"Initial stellar mass  ${data['mass'][0]:.3g}\,M_{{\odot}}$")
    if setup:
        lines.append("    ·    ".join(setup))
    return "\n".join(lines)


def prepare_movie(data, columns, metadata, *, frames, fps, inspect=False):
    """Select chronological states and construct their orbital frames. No encoder is needed here."""
    if inspect:
        rows = np.unique(np.linspace(0, len(data["age"]) - 1, min(100, len(data["age"])), dtype=int))
    else:
        hold = round(1.25 * fps)
        rows = select_rows(data, frames, hold, hold)
    basis, note = describe_basis(columns, data, rows)
    return rows, basis, parameter_lines(data, metadata, basis), note


def kepler_point(mean_anomaly, a, e):
    mean_anomaly %= 2 * math.pi
    if mean_anomaly == 0:
        return np.array([a * (1 - e), 0.0])
    if e == 0:
        return a * np.array([math.cos(mean_anomaly), math.sin(mean_anomaly)])
    # The equation is monotone for bound orbits, including high eccentricities.
    low, high = 0.0, 2 * math.pi
    for _ in range(37):
        u = (low + high) / 2
        if u - e * math.sin(u) < mean_anomaly:
            low = u
        else:
            high = u
    return a * np.array([math.cos(u) - e, math.sqrt(1 - e**2) * math.sin(u)])


def planet_phase(frame, endpoint_frame, fps, contact):
    """Illustrative mean anomaly in both panels, anchored at pericentre on contact."""
    motion_frame = min(frame, endpoint_frame)
    if contact:
        return (motion_frame - endpoint_frame) * 4.4 / fps
    return 0.7 + motion_frame * 4.4 / fps


def camera_projection(frame, total):
    progress = frame / max(total - 1, 1)
    azimuth = np.deg2rad(22 + 130 * progress)
    elevation = np.deg2rad(27 + 12 * np.sin(np.pi * progress))
    view = np.array([np.cos(elevation) * np.cos(azimuth),
                     np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
    right = np.array([-np.sin(azimuth), np.cos(azimuth), 0.0])
    return np.column_stack((right, np.cross(view, right), view))


class OrbitView:
    def __init__(self, axes, colors, limit, shade_depth=False, mark_pericentre=False):
        from matplotlib.patches import Circle
        from matplotlib.ticker import MaxNLocator

        self.min_radius = 0.016 * limit
        axes.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal")
        axes.tick_params(direction="in", top=True, right=True)
        for axis in (axes.xaxis, axes.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=5, symmetric=True))
        self.star = Circle((0, 0), self.min_radius, facecolor=STAGES[1][1], lw=0.6,
                           edgecolor="#333333", zorder=5)
        axes.add_patch(self.star)
        self.orbits = []
        for color in colors:
            below = axes.plot([], [], color=color, lw=1.1, alpha=0.36, zorder=1)[0] if shade_depth else None
            above, = axes.plot([], [], color=color, lw=1.2, zorder=3)
            body, = axes.plot([], [], marker="o", ms=5.7, color=color, mec="white",
                              mew=0.55, linestyle="none", zorder=6)
            self.orbits.append((below, above, body))
        if mark_pericentre:
            self.pericentre_line, = axes.plot([], [], linestyle="--", color="#7a612d", lw=0.85, zorder=2)
            self.pericentre_dot, = axes.plot([], [], "D", color="#7a612d", ms=4.2,
                                             mfc="white", mew=0.9, zorder=7)
            self.pericentre_label = axes.annotate("$q$", (0, 0), xytext=(0, 7), textcoords="offset points",
                                                   ha="center", color="#624a1f", zorder=7)

    def draw(self, orbits, star_radius, star_color, pericentre=None):
        for artists, orbit in zip(self.orbits, orbits):
            below, above, body = artists
            curve, point = orbit
            x, y = curve[:, :2].T
            if below is not None:
                foreground = curve[:, 2] >= 0
                below.set_data(np.where(foreground, np.nan, x), np.where(foreground, np.nan, y))
                above.set_data(np.where(foreground, x, np.nan), np.where(foreground, y, np.nan))
                body.set_zorder(6 if point[2] >= 0 else 2)
            else:
                above.set_data(x, y)
            body.set_data([point[0]], [point[1]])
        # A small display floor keeps the main-sequence star and WD visible.
        self.star.set_radius(max(star_radius, self.min_radius))
        self.star.set_facecolor(star_color)
        if pericentre is not None:
            self.pericentre_line.set_data([0, pericentre], [0, 0])
            self.pericentre_dot.set_data([pericentre], [0])
            self.pericentre_label.xy = (pericentre, 0)


STAGE_DETAILS = {
    0: "Hydrogen fuses into helium in the stellar core.",
    1: "Hydrogen fuses into helium in the stellar core.",
    2: "The core has exhausted its hydrogen and the star expands.",
    3: "Hydrogen burns in a shell around a growing helium core.",
    4: "Helium fuses into carbon and oxygen in the stellar core.",
    5: "Helium burns in a shell around a carbon–oxygen core.",
    6: "The helium-burning shell undergoes recurrent flashes.",
    7: "Helium fuses in the core of a stripped star.",
    8: "The helium core fuel is exhausted and the stripped star expands.",
    9: "A helium-burning shell surrounds the evolved core.",
    10: "The exposed helium remnant cools.",
    11: "The exposed carbon–oxygen remnant cools.",
    12: "The exposed oxygen–neon remnant cools.",
}


def timeline_stage_name(code):
    if code in (10, 11, 12):
        return "White dwarf"
    if code == 2:
        return "Hertzsprung Gap"
    return stage_info(code)[0]


def draw_stage_timeline(fig, intervals, contact_age, text_size, ink, dim):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    bounds, codes = intervals
    left, right = 0.075, 0.936
    edges = np.linspace(left, right, len(codes) + 1)
    bar_y, height = 0.160, 0.008
    renderer = fig.canvas.get_renderer()

    def position(age):
        # Stages get equal visual space. Within each stage, interpolate by
        # stellar age. The event and the moving cursor use this same mapping.
        i = np.clip(np.searchsorted(bounds[:-1], age, side="right") - 1, 0, len(codes) - 1)
        duration = bounds[i + 1] - bounds[i]
        fraction = np.clip((age - bounds[i]) / duration, 0, 1) if duration > 0 else 1
        return edges[i] + fraction * (edges[i + 1] - edges[i])

    contact_x = position(contact_age) if contact_age is not None else None
    labels_bottom = bar_y
    for i, code in enumerate(codes):
        x0, x1 = edges[i:i + 2]
        color = stage_info(code)[1]
        split = x1 if contact_x is None else np.clip(contact_x, x0, x1)
        for start, stop, alpha in ((x0, split, 1.0), (split, x1, 0.36)):
            if stop > start:
                fig.add_artist(Rectangle((start, bar_y), stop - start, height,
                                         transform=fig.transFigure, facecolor=color, alpha=alpha, lw=0))
        text = fig.text((x0 + x1) / 2, bar_y - 0.008, "", va="top", ha="center",
                        linespacing=0.98, fontsize=11 * text_size, color=dim)
        # Keep full stage names and wrap at word boundaries to suit the figure.
        lines = [""]
        for word in timeline_stage_name(code).split():
            line = (lines[-1] + " " + word).strip()
            text.set_text(line)
            if lines[-1] and text.get_window_extent(renderer).width > (x1 - x0 - 0.006) * fig.bbox.width:
                lines.append(word)
            else:
                lines[-1] = line
        text.set_text("\n".join(lines))
        labels_bottom = min(labels_bottom, text.get_window_extent(renderer).y0 / fig.bbox.height)
        if i:
            fig.add_artist(Line2D([x0, x0], [bar_y, bar_y + height], transform=fig.transFigure,
                                  color="white", lw=1.2 * text_size))

    cursor = Line2D([left, left], [bar_y - 0.003, bar_y + height + 0.003],
                    transform=fig.transFigure, color=ink, lw=1.7 * text_size, zorder=5)
    fig.add_artist(cursor)
    if contact_x is not None:
        event_color = "#9c302a"
        fig.add_artist(Line2D([contact_x], [bar_y + height + 0.004], transform=fig.transFigure,
                              ls="none", marker="v", ms=8 * text_size, mfc=event_color,
                              mec="white", mew=0.6 * text_size, zorder=6))
        event_y = min(0.103, labels_bottom - 0.016)
        label = fig.text(contact_x, event_y, f"▼  Surface contact at {contact_age:,.2f} Myr",
                         ha="center", va="center", color=event_color, fontsize=11.5 * text_size)
        if event_y < 0.080:
            label.set_position((right, 0.025))
            label.set_ha("right")
        else:
            half_width = 0.5 * label.get_window_extent(renderer).width / fig.bbox.width
            label.set_x(np.clip(contact_x, left + half_width, right - half_width))
    caption = fig.text(left, 0.055, "", ha="left", va="center", fontsize=14 * text_size, color=ink)

    def update(age, code):
        x = position(age)
        cursor.set_xdata([x, x])
        name = timeline_stage_name(code)
        detail = STAGE_DETAILS.get(code, "")
        caption.set_text(f"{name}   ·   {detail}" if detail else name)

    return update


def render_movie(output, data, rows, basis, parameters, endpoint, *,
                 fps=30, height=1080, title=None, overwrite=False, orientation_note=None):
    """Render a 16:9 H.264 movie and publish only a completely encoded video."""
    from matplotlib import rc_context
    from matplotlib.animation import FFMpegWriter, writers
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    output = Path(output)

    if not writers.is_available("ffmpeg"):
        raise ValueError("FFmpeg is required to encode the MP4. Install it and add it to PATH.")
    if output.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {output}. Choose a new path or use --overwrite.")
    output.parent.mkdir(parents=True, exist_ok=True)
    dpi = 120
    width = 2 * round(height * 16 / 18)
    text_size = max(1 / 3, height / 1080)
    ink, dim = "#161616", "#525252"
    outer_color, planet_color = "#a9522b", "#076b9b"
    with rc_context({
        "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
        "font.size": 13 * text_size, "axes.labelsize": 14 * text_size,
        "axes.titlesize": 17 * text_size, "axes.linewidth": 0.9,
        "xtick.labelsize": 12 * text_size, "ytick.labelsize": 12 * text_size,
        "axes.labelcolor": ink, "text.color": ink,
    }):
        fig = Figure(figsize=(width / dpi, height / dpi), dpi=dpi, facecolor="white")
        FigureCanvasAgg(fig)
        radius, mass = data["radius"], data["mass"]
        # Keep one physical scale per panel throughout playback.
        inner_max = float(np.max(data["a_in"] * (1 + data["e_in"])))
        companion = data["a_out"] is not None
        inner_limit = 1.17 * max(inner_max, float(radius.max()))
        outer_limit = inner_limit
        if companion:
            outer_max = float(np.max(data["a_out"] * (1 + data["e_out"])))
            outer_limit = max(1.17 * outer_max, inner_limit)
        panel_bottom = 0.230
        outer_ax, inner_ax = (fig.add_axes([x, panel_bottom, 0.365, 0.771 - panel_bottom])
                              for x in (0.109, 0.532))
        colors = (outer_color, planet_color) if companion else (planet_color,)
        overview = OrbitView(outer_ax, colors, outer_limit, shade_depth=True)
        closeup = OrbitView(inner_ax, (planet_color,), inner_limit, mark_pericentre=True)
        for ax, letter, heading, xlabel, ylabel in (
            (outer_ax, "(a)", "Full system" if companion else "Isolated system", "Projected $x$ (au)", "Projected $y$ (au)"),
            (inner_ax, "(b)", "Planet orbit, top-down", "Orbital-plane $x$ (au)", "Orbital-plane $y$ (au)"),
        ):
            ax.set_title(heading, pad=7 * text_size)
            ax.set(xlabel=xlabel, ylabel=ylabel)
            ax.tick_params(pad=3.5 * text_size)
            ax.xaxis.labelpad = 4 * text_size
            ax.text(0.04, 0.96, letter, transform=ax.transAxes, va="top", weight="bold", zorder=8)
        if title:
            fig.text(0.075, 0.976, title, va="top", weight="bold", fontsize=14 * text_size)
        fig.text(0.075, 0.947 if title else 0.970, parameters, va="top",
                 fontsize=15 * text_size, linespacing=1.15 if title else 1.4)
        stage_text = fig.text(0.075, 0.848, "", fontsize=15 * text_size)
        stellar_readout = fig.text(0.075, 0.816, "", fontsize=14 * text_size)
        age_text = fig.text(0.936, 0.954, "", fontsize=17 * text_size, ha="right", va="top")
        rate_text = fig.text(0.936, 0.886, "", ha="right", color=dim)
        distances_text = fig.text(0.936, 0.830, "", fontsize=15 * text_size, ha="right")
        handles = [artists[2] for artists in reversed(overview.orbits)]
        labels = ["Planet", "Brown dwarf"] if companion else ["Planet"]
        outer_ax.legend(handles, labels, loc="upper right", fontsize=11 * text_size,
                        frameon=False, handlelength=1.1, handletextpad=0.35)
        display_note = ""
        if orientation_note:
            display_note += "\n" + orientation_note
        outer_ax.text(0.035, 0.028, display_note, transform=outer_ax.transAxes,
                      fontsize=10.5 * text_size, color=dim)
        gap_text = inner_ax.text(0.96, 0.96, "", transform=inner_ax.transAxes, ha="right", va="top",
                                 fontsize=12 * text_size, color=ink, zorder=8)
        playback_stages = data["stage"][rows]
        rates = playback_rates(data["age"][rows], fps)
        last_row = len(data["age"]) - 1
        first_end_frame = int(np.searchsorted(rows, last_row))
        contact_run = endpoint == "Surface contact"
        contact_age = data["age"][-1] if contact_run else None
        update_timeline = draw_stage_timeline(fig, data["timeline"], contact_age, text_size, ink, dim)
        anomalies = np.linspace(0, 2 * np.pi, 225)
        cos_e, sin_e = np.cos(anomalies), np.sin(anomalies)
        a_in, e_in = data["a_in"][rows], data["e_in"][rows]
        inner_axes = np.stack(basis[0], axis=1)
        if companion:
            a_out, e_out = data["a_out"][rows], data["e_out"][rows]
            outer_axes = np.stack(basis[1], axis=1)
        in_plane_projection = np.eye(3)[:2]

        def orbit(a, e, phase):
            curve = a * np.column_stack((cos_e - e, np.sqrt(1 - e**2) * sin_e))
            return curve, kepler_point(phase, a, e)

        def project(orbit_state, axes):
            curve, point = orbit_state
            return curve @ axes, point @ axes

        writer = FFMpegWriter(fps=fps, codec="libx264",
                              extra_args=["-crf", "19", "-pix_fmt", "yuv420p", "-movflags", "+faststart"])
        with tempfile.TemporaryDirectory(dir=output.parent, prefix=".orbit-movie-") as directory:
            pending = Path(directory) / "movie.mp4"
            try:
                with writer.saving(fig, str(pending), dpi):
                    for frame, row in enumerate(rows):
                        code = playback_stages[frame]
                        stage, star_color, _ = stage_info(code)
                        at_endpoint = row == last_row and bool(endpoint)
                        motion_frame = first_end_frame if at_endpoint else frame
                        projection = camera_projection(motion_frame, len(rows))
                        t = motion_frame / fps
                        phase = planet_phase(frame, first_end_frame, fps, contact_run)
                        planet = orbit(a_in[frame], e_in[frame], phase)
                        views = [project(planet, inner_axes[frame] @ projection)]
                        if companion:
                            dwarf = orbit(a_out[frame], e_out[frame], 2.3 + t * 0.88)
                            views.insert(0, project(dwarf, outer_axes[frame] @ projection))
                        overview.draw(views, radius[row], star_color)
                        q = data["q"][row]
                        closeup.draw((project(planet, in_plane_projection),), radius[row], star_color, pericentre=q)
                        if data["clearance"] is not None:
                            gap = data["clearance"][row]
                            gap_text.set_text(f"Pericentre clearance   {gap:.3g} au" if abs(gap) >= 1e-10
                                              else "Pericentre clearance   ≈ 0 au")
                        if at_endpoint and contact_run:
                            # The planet itself now marks q. Keep the event visible
                            # even when the overview projects it behind the stellar disc.
                            closeup.pericentre_dot.set_visible(False)
                            overview.orbits[-1][2].set_zorder(6)
                        is_white_dwarf = code in (10, 11, 12)
                        stage_text.set_text(endpoint if at_endpoint else ("White dwarf" if is_white_dwarf else stage))
                        radius_label = f"{radius[row]:.3g}"
                        if radius[row] < 0.001:
                            mantissa, exponent = f"{radius[row]:.2e}".split("e")
                            radius_label = rf"${mantissa}\times10^{{{int(exponent)}}}$"
                        mass_label = "" if mass is None else rf"Mass  ${mass[row]:.3f}\,M_\odot$    ·    "
                        stellar_readout.set_text(f"{mass_label}Radius  {radius_label} au")
                        age_precision = 5 if is_white_dwarf else 4
                        age_text.set_text(f"Stellar age   {data['age'][row]:,.{age_precision}f} Myr")
                        rate_text.set_text("End of run" if at_endpoint else format_playback_rate(rates[frame]))
                        distances = f"Planet  $a = {a_in[frame]:.2f}$ au"
                        if companion:
                            distances += f"     ·     Brown dwarf  $a = {a_out[frame]:.2f}$ au"
                        distances_text.set_text(distances)
                        update_timeline(data["age"][row], code)
                        writer.grab_frame(facecolor=fig.get_facecolor())
                        if (frame + 1) % max(1, fps * 5) == 0 or frame + 1 == len(rows):
                            print(f"Rendered {frame + 1}/{len(rows)} frames", flush=True)
                if overwrite:
                    pending.replace(output)
                else:
                    os.link(pending, output)
            finally:
                fig.clear()
