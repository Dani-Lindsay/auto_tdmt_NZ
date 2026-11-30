"""Task 5 — outward figures (matplotlib/cartopy — one plotting stack,
matching the mttime waveform-fit figures):

make_share_figure: two same-region map panels — (a) stations + the full
deviatoric moment tensor beachball, (b) Okada-predicted vertical surface
displacement (cmcrameri 'vik') — with a NISAR pass table + provenance
footer.

plot_depth_sensitivity: seaborn-styled VR/%DC/Mw vs depth summary
(replaces mttime's depth.bbmw plot). The email carries three separate
figures: the untouched mttime waveform fits, the modelling maps, and the
depth-sensitivity summary.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import map_style
import okada_forward


def _local_km_to_geo(x_km, y_km, lon0: float, lat0: float):
    """Small-region approximation: local east/north km -> lon/lat."""
    lat = lat0 + np.asarray(y_km) / 110.57
    lon = lon0 + np.asarray(x_km) / (111.32 * np.cos(np.radians(lat0)))
    return lon, lat


def make_share_figure(
    solution: dict, forward: dict, passes: list[dict], out_path: Path
) -> Path:
    """Eight-panel figure: (a) station map with the deviatoric MT ball,
    (b-d) plane-1 E/N/U displacement, (e) solution-stability panel (DC
    ball + jackknife nodal-plane fan + uncertainty text), (f-h) plane-2
    E/N/U. Displacement AOI fits the modelled signal (minimum half-width
    12 km, maximum the modelled grid)."""
    import cartopy.crs as ccrs
    from obspy.imaging.beachball import beach

    ev = solution["event"]
    pref = solution["preferred"]
    lon0, lat0 = ev["longitude"], ev["latitude"]
    jk = solution.get("jackknife", {})
    roi = map_style.square_region(
        map_style.event_region(ev, solution["stations_used"], pad_deg=0.6))

    fig = plt.figure(figsize=(17.5, 11.2))
    row_y = {0: 0.565, 1: 0.11}
    panel_h = 0.365

    # ---- (a) station map: clean deviatoric mechanism ----------------------
    ax = map_style.geo_axes(fig, [0.02, row_y[0], 0.215, panel_h], roi)
    map_style.draw_context(ax, roi, ccrs, gnss=False)
    map_style.scale_bar(ax, roi, ccrs)
    import config as _config
    # dropped stations, marker-coded by cause, named so exclusions can be
    # audited from the figure alone
    grey = [d for d in solution["stations_dropped"] if "latitude" in d]

    # ONE shared reason vocabulary (invert.reason_class) — the same
    # mapping drives the station-performance ledger
    import invert as _invert

    def _cause(d):
        return {"nodata": "snr", "snr": "snr", "amp": "amp",
                "not_selected": "elim", "fit": "elim", "shift": "elim",
                "abort": "abort"}.get(
            _invert.reason_class(d.get("reason", "")), "snr")

    styles = {
        "snr": dict(marker="^", color="0.65", markeredgecolor="0.4",
                    markeredgewidth=0.3, markersize=6),
        "amp": dict(marker="x", color="0.35", markeredgewidth=1.2,
                    markersize=6),
        "elim": dict(marker="^", color="white", markeredgecolor="0.25",
                     markeredgewidth=0.8, markersize=6),
        "abort": dict(marker="x", color="0.6", markeredgewidth=1.0,
                      markersize=6),
    }
    for cause, st in styles.items():
        pts = [d for d in grey if _cause(d) == cause]
        if pts:
            ax.plot([d["longitude"] for d in pts],
                    [d["latitude"] for d in pts], linestyle="none",
                    transform=ccrs.PlateCarree(), zorder=5, **st)
    for d in grey:
        ax.annotate(
            d["station"].split(".")[1] if "." in d["station"]
            else d["station"],
            (d["longitude"], d["latitude"]), xytext=(3, -3),
            textcoords="offset points", fontsize=5.5, color="0.45",
            xycoords=ccrs.PlateCarree()._as_mpl_transform(ax))
    ax.text(0.985, 0.015,
            "dropped: grey=no usable signal  x=bad amplitude  open=did not earn a seat",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.2,
            color="0.35", zorder=20,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8,
                      pad=1.5))
    used = solution["stations_used"]
    dv = [(r["zcor_s"] / (r["distance_km"] / _config.GROUP_VELOCITY_KMS))
          * 100.0 if "zcor_s" in r else None for r in used]
    if any(v is not None for v in dv):
        vals = [v for v in dv if v is not None]
        dvmax = max(5.0, max(abs(v) for v in vals))
        sc = ax.scatter(
            [r["longitude"] for r in used], [r["latitude"] for r in used],
            c=[v if v is not None else 0.0 for v in dv],
            cmap=map_style.roma_fast_red(), vmin=-dvmax, vmax=dvmax,
            marker="^", s=90,
            edgecolors="black", linewidths=0.5,
            transform=ccrs.PlateCarree(), zorder=7,
        )
        caxa = fig.add_axes([0.045, 0.517, 0.15, 0.010])
        cba = fig.colorbar(sc, cax=caxa, orientation="horizontal")
        cba.set_label("dV% from time shift (red = model fast, blue = slow)",
                      fontsize=7)
        cba.ax.tick_params(labelsize=6)
    else:
        ax.plot([r["longitude"] for r in used], [r["latitude"] for r in used],
                "^", color="#E69F00", markeredgecolor="black",
                markeredgewidth=0.4, markersize=8,
                transform=ccrs.PlateCarree(), zorder=7)
    for r in used:
        ax.annotate(
            r["station"], (r["longitude"], r["latitude"]),
            xytext=(4, -4), textcoords="offset points", fontsize=6.5,
            xycoords=ccrs.PlateCarree()._as_mpl_transform(ax),
        )
    map_style.add_beachball(ax, lon0, lat0, pref["tensor_rtp_dyne_cm"])
    map_style.panel_label(
        ax, f"(a) {ev['public_id']}  Mw {pref['mw']:.1f}  "
            f"depth {pref['depth_km']:g} km")

    # ---- displacement AOI: fit the modelled signal ------------------------
    plane_colors = {"plane1": "#0072B2", "plane2": "#E69F00"}
    vmax = max(
        0.1,
        max(float(np.abs(forward[p][c]).max())
            for p in ("plane1", "plane2")
            for c in ("ue_m", "un_m", "uz_m")) * 100.0,
    )
    thr = 0.02 * vmax
    x_km = forward["plane1"]["x_km"]
    y_km = forward["plane1"]["y_km"]
    sig = np.zeros((len(y_km), len(x_km)), dtype=bool)
    for p in ("plane1", "plane2"):
        for c in ("ue_m", "un_m", "uz_m"):
            sig |= np.abs(forward[p][c]) * 100.0 >= thr
    if sig.any():
        iy, ix = np.where(sig)
        half = max(12.0, 1.15 * max(
            abs(x_km[ix.min()]), abs(x_km[ix.max()]),
            abs(y_km[iy.min()]), abs(y_km[iy.max()])))
    else:
        half = 12.0
    half = min(half, float(x_km.max()))
    slon, slat = _local_km_to_geo(
        np.array([-half, half]), np.array([-half, half]), lon0, lat0)
    model_region = [float(slon[0]), float(slon[1]),
                    float(slat[0]), float(slat[1])]

    # ---- (b-d) plane 1 and (f-h) plane 2 ----------------------------------
    letters = {("plane1", 0): "b", ("plane1", 1): "c", ("plane1", 2): "d",
               ("plane2", 0): "f", ("plane2", 1): "g", ("plane2", 2): "h"}
    pm = None
    for row, plane in enumerate(("plane1", "plane2")):
        fw = forward[plane]
        fault = fw["fault"]
        outline = okada_forward.fault_outline(fault)
        olon, olat = _local_km_to_geo(
            np.array(outline["outline_x_km"]),
            np.array(outline["outline_y_km"]), lon0, lat0)
        tlon, tlat = _local_km_to_geo(
            np.array(outline["top_x_km"]), np.array(outline["top_y_km"]),
            lon0, lat0)
        glon, glat = _local_km_to_geo(fw["x_km"], fw["y_km"], lon0, lat0)
        for i, (comp, u_m) in enumerate(
                (("east", fw["ue_m"]), ("north", fw["un_m"]),
                 ("up", fw["uz_m"]))):
            u_cm = u_m * 100.0
            u_plot = np.ma.masked_where(np.abs(u_cm) < 0.02 * vmax, u_cm)
            axi = map_style.geo_axes(
                fig, [0.275 + 0.23 * i, row_y[row], 0.21, panel_h],
                model_region, labels=(i == 0), coast="full",
            )
            n_gnss = map_style.draw_context(
                axi, model_region, ccrs, gnss_labels=(i == 0))
            if i == 0 and n_gnss == 0:
                axi.text(0.02, 0.03, "no operating GNSS marks in frame",
                         transform=axi.transAxes, fontsize=7.5,
                         color="#0173B2")
            map_style.scale_bar(axi, model_region, ccrs)
            pm = axi.pcolormesh(
                glon, glat, u_plot, cmap=map_style.vik(),
                vmin=-vmax, vmax=vmax, transform=ccrs.PlateCarree(),
                alpha=0.9, shading="auto", zorder=3,
            )
            # USGS finite-fault convention: plane outlined in black,
            # up-dip (shallowest) edge as a distinct red line
            axi.plot(olon, olat, "-", color="black",
                     linewidth=1.0, transform=ccrs.PlateCarree(), zorder=10)
            axi.plot(tlon, tlat, "-", color=plane_colors[plane],
                     linewidth=2.8, transform=ccrs.PlateCarree(), zorder=11)
            if i == 0:  # dip-direction arrow on the first panel of the row
                dlon, dlat = _local_km_to_geo(
                    np.array(outline["dip_arrow_x_km"]),
                    np.array(outline["dip_arrow_y_km"]), lon0, lat0)
                axi.annotate(
                    "", xy=(dlon[1], dlat[1]), xytext=(dlon[0], dlat[0]),
                    xycoords=ccrs.PlateCarree()._as_mpl_transform(axi),
                    textcoords=ccrs.PlateCarree()._as_mpl_transform(axi),
                    arrowprops=dict(arrowstyle="-|>", linewidth=1.4,
                                    color="black"), zorder=12)
                axi.annotate(
                    "dip", (dlon[1], dlat[1]), xytext=(3, 3),
                    textcoords="offset points", fontsize=7,
                    color="black",
                    xycoords=ccrs.PlateCarree()._as_mpl_transform(axi))
            axi.plot(lon0, lat0, "*", color="yellow",
                     markeredgecolor="black", markersize=9,
                     transform=ccrs.PlateCarree(), zorder=11)
            map_style.panel_label(
                axi, f"({letters[plane, i]}) plane {row + 1} {comp}  "
                     f"(peak {np.abs(u_cm).max():.2f} cm)")

    # ---- (e) solution stability: DC ball + jackknife fan + text -----------
    axe = fig.add_axes([0.02, row_y[1], 0.215, panel_h])
    axe.set_xlim(-1.35, 1.35)
    axe.set_ylim(-2.3, 1.35)
    axe.set_aspect("equal")
    axe.axis("off")
    axe.add_collection(beach(
        [pref["plane1"]["strike"], pref["plane1"]["dip"],
         pref["plane1"]["rake"]], xy=(0, 0.05), width=2.0, linewidth=0.8,
        facecolor="firebrick"))
    for sub in jk.get("subsets", []):
        for key in ("plane1", "plane2"):
            p = sub.get(key)
            if p:
                xa, ya = map_style.nodal_plane_arc(p["strike"], p["dip"])
                axe.plot(xa, ya + 0.05, "-", color="0.1", linewidth=1.0,
                         alpha=0.5, zorder=110)
    for key, colr in (("plane1", plane_colors["plane1"]),
                      ("plane2", plane_colors["plane2"])):
        xa, ya = map_style.nodal_plane_arc(
            pref[key]["strike"], pref[key]["dip"])
        axe.plot(xa, ya + 0.05, "-", color=colr, linewidth=2.2, zorder=120,
                 solid_capstyle="round")
    if jk.get("n_subsets"):
        text = (
            f"leave-one-out jackknife (n={jk['n_subsets']}):\n"
            f"Mw {pref['mw']:.2f} $\\pm$ {jk['mw_std']}   "
            f"DC {pref['pdc']:.0f} $\\pm$ {jk['dc_std']}%\n"
            f"mechanism rotation $\\leq$ "
            f"{jk['max_tensor_rotation_deg']:g}$^\\circ$\n"
            f"grey fan = subset nodal planes"
        )
    else:
        text = "jackknife skipped (fewer than 4 stations)"
    v8 = solution.get("depth_v8")
    if v8:
        lo, hi = v8["range"]["range_km"]
        text = (f"Mechanism {'stable' if v8['mechanism']['stable'] else 'UNSTABLE'} over depth, "
                f"depth {lo:g}-{hi:g} km ({v8['range']['class']})"
                + (f"\nTime shift flagged: {', '.join(v8['t0']['flags'])}" if v8["t0"]["flags"] else "")
                + "\n" + text)
        axe.set_ylim(-2.75, 1.35)
    axe.text(0, -1.45, text, ha="center", va="top", fontsize=8.5)
    axe.text(0.02, 0.985, "(e) solution stability",
             transform=axe.transAxes, va="top", ha="left", fontsize=9,
             bbox=dict(facecolor="white", edgecolor="0.4", linewidth=0.5,
                       boxstyle="square,pad=0.25"))

    cax = fig.add_axes([0.955, 0.30, 0.009, 0.45])
    cb = fig.colorbar(pm, cax=cax, orientation="vertical")
    cb.set_label("predicted displacement [cm]", fontsize=9)
    cb.ax.tick_params(labelsize=8)

    peak_cm = forward["peak_abs_m"] * 100.0
    detect = ("potentially InSAR detectable" if forward["detectable"]
              else "below InSAR detection")

    # ---- footer -----------------------------------------------------------
    prov = solution["provenance"]
    p1f = forward["plane1"]["fault"]
    p2f = forward["plane2"]["fault"]
    lines = [
        f"Okada forward models (black outline; COLOURED line = up-dip/shallowest edge, matching that plane's arc on the stability ball; arrow points down-dip): "
        f"plane 1 (blue, top row) {p1f['strike']:.0f}/{p1f['dip']:.0f}/"
        f"{p1f['rake']:.0f}, plane 2 (orange, bottom row) {p2f['strike']:.0f}/"
        f"{p2f['dip']:.0f}/{p2f['rake']:.0f}; "
        f"peak |u| {peak_cm:.2f} cm - {detect}"]
    if passes:
        lines.append("NISAR passes at epicentre (last | predicted next):  "
                     + "   ".join(
                         f"track {p['track']:03d}{p['direction']}: "
                         f"{p['last_utc']} | {p['next_utc']}"
                         for p in passes[:3]))
    else:
        lines.append("No NISAR coverage found at the epicentre yet.")
    band_hz = solution.get("filter_band_hz")
    band_txt = (f"{1/band_hz[1]:.0f}-{1/band_hz[0]:.0f} s"
                if band_hz else "n/a")
    lines.append(
        f"PRELIMINARY automated solution - model {prov['velocity_model']}, "
        f"filter {band_txt}, mttime {prov['mttime_version']}, "
        f"VR {pref['vr']:.0f}%, DC {pref['pdc']:.0f}% / "
        f"CLVD {pref['pclvd']:.0f}%"
    )
    for i, line in enumerate(lines):
        fig.text(0.02, 0.082 - 0.030 * i, line, fontsize=8.5,
                 family="monospace", va="top")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def make_overview_map(events_dir: Path, out_path: Path) -> Path:
    """The README map, in PyGMT: shaded relief (GMT earth_relief 01m,
    Wikipedia topographic colours), a neutral blue sea, the NZ Active
    Faults Database, and every solved event as a full deviatoric-MT
    beachball sized by Mw, for events from config.ARCHIVE_BEFORE
    (2026-07-01) on - the live catalogue, not the back-processed archive.
    Opacity follows the grade — A solid, B slightly
    faded, C faint, D almost transparent — and the grades are drawn D
    first and A last, so the well-constrained mechanisms sit on top.
    The recipe (relief + gradient shading + wiki-france.cpt) follows the
    author's NC_ALOS-2 intro map."""
    import json
    import math

    import numpy as np
    import pandas as pd
    import pygmt

    import config as _config

    rows, n_nosol = [], 0
    for p in _config.solution_paths(events_dir):
        if p.parent.parent.name == _config.ARCHIVE_DIR_NAME:
            continue              # the README map shows the live catalogue only:
                                  # events from ARCHIVE_BEFORE (2026-07-01) on
        try:
            sol = json.loads(p.read_text())
        except Exception:  # noqa: BLE001
            continue
        if not _config.is_solved(sol):
            n_nosol += 1          # no mechanism to plot
            continue
        ev, pref = sol["event"], sol["preferred"]
        rtp = pref.get("tensor_rtp_dyne_cm")
        if not rtp:
            continue
        m = max(abs(v) for v in rtp.values()) or 1.0
        exp = int(math.floor(math.log10(m)))
        s = 10.0 ** exp
        rows.append({
            "longitude": ev["longitude"] % 360.0, "latitude": ev["latitude"],
            "depth": pref["depth_km"],
            "mrr": rtp["MRR"] / s, "mtt": rtp["MTT"] / s, "mff": rtp["MPP"] / s,
            "mrt": rtp["MRT"] / s, "mrf": rtp["MRP"] / s, "mtf": rtp["MTP"] / s,
            "exponent": exp,
            "grade": sol["quality"].get("grade", "?"), "mw": pref["mw"],
            "date": ev["origin_time"][:10],
        })
    df = pd.DataFrame(rows, columns=["longitude", "latitude", "depth", "mrr", "mtt", "mff", "mrt", "mrf", "mtf", "exponent", "grade", "mw", "date"])
    mt_cols = ["longitude", "latitude", "depth", "mrr", "mtt", "mff",
               "mrt", "mrf", "mtf", "exponent"]

    region = [163.5, 183.0, -50.7, -33.3]
    # plain grey land and a neutral blue sea: no relief, so the beachballs
    # and faults stay readable as the archive grows
    fig = pygmt.Figure()
    pygmt.config(FONT="10p", FONT_TITLE="13p,Helvetica", MAP_FRAME_TYPE="plain",
                 FORMAT_GEO_MAP="dddF", MAP_GRID_PEN_PRIMARY="0.25p,gray55,.",
                 MAP_TITLE_OFFSET="0.15c")
    sea, land = "#dce9f5", "#e4e4e4"
    fig.basemap(region=region, projection="M15c",
                frame=["WSen+tAutomated regional moment tensors, New Zealand",
                       "xa5g5", "ya5g5"])
    fig.coast(land=land, water=sea, lakes=sea, shorelines="0.35p,gray25",
              resolution="h")

    # active faults as one multi-segment line (NaN breaks the segments)
    xs, ys = [], []
    for lons, lats in map_style.load_faults():
        xs += list(lons) + [np.nan]
        ys += list(lats) + [np.nan]
    if xs:
        fig.plot(x=np.array(xs), y=np.array(ys), pen="0.6p,#8B3A3A",
                 transparency=25)

    # beachballs, least constrained first so A ends up on top
    opacity = {"D": 88, "C": 65, "B": 25, "A": 0}
    counts = {}
    for grade in ("D", "C", "B", "A"):
        sub = df[df.grade == grade]
        counts[grade] = len(sub)
        if sub.empty:
            continue
        fig.meca(spec=sub[mt_cols], convention="mt", component="deviatoric",
                 scale="0.34c", compression_fill="black",
                 extension_fill="white", pen="0.25p,black",
                 transparency=opacity[grade])

    # legend: a second, Cartesian basemap laid over the empty sea in the
    # bottom-right corner, so everything in it is placed in plain x/y
    fig.shift_origin(xshift="9.45c", yshift="0.35c")
    fig.basemap(region=[0, 10, 0, 10], projection="X5.3c/4.9c",
                frame="+gwhite")
    fig.plot(x=[0, 10, 10, 0, 0], y=[0, 0, 10, 10, 0], pen="0.5p,gray40")
    ss = {"strike": 0, "dip": 90, "rake": 0}
    for i, mw in enumerate((4.0, 5.0, 6.0)):
        x = 2.0 + 3.0 * i
        fig.meca(spec={**ss, "magnitude": mw}, longitude=x, latitude=8.2,
                 depth=10, convention="aki", scale="0.34c",
                 compression_fill="black", pen="0.25p,black")
        fig.text(x=x, y=6.6, text=f"Mw {mw:.0f}", font="9p", justify="CM")
    for i, grade in enumerate(("A", "B", "C", "D")):
        x = 1.6 + 2.25 * i
        fig.meca(spec={**ss, "magnitude": 5.0}, longitude=x, latitude=4.6,
                 depth=10, convention="aki", scale="0.34c",
                 compression_fill="black", pen="0.25p,black",
                 transparency=opacity[grade])
        fig.text(x=x, y=3.2, text=grade, font="9p", justify="CM")
    fig.text(x=5.0, y=2.2, text="grade: opacity", font="8p,gray20",
             justify="CM")
    fig.plot(x=[0.8, 2.4], y=[0.9, 0.9], pen="1p,#8B3A3A")
    fig.text(x=2.8, y=0.9, text="active faults (NZAFD, GNS)", font="8p",
             justify="LM")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_path), dpi=150)
    return out_path

def plot_depth_sensitivity(solution: dict, out_path: Path) -> Path:
    """Depth-sensitivity summary in the user's classic 2x3 layout
    (replaces mttime's depth.bbmw plot): VR, %DC, Mw / strike, rake, dip of
    nodal plane 1 vs source depth, black dots, with vertical reference
    lines at the GeoNet depth, the max-VR depth, the max-DC depth and (when
    distinct) the preferred depth from the selection rule.
    """
    rows = sorted(solution["depth_search"], key=lambda r: r["depth_km"])
    depths = [r["depth_km"] for r in rows]
    series = [
        ("Variance Reduction", "VR (%)", [r["vr"] for r in rows]),
        ("Percent DC", "DC (%)", [r["pdc"] for r in rows]),
        ("Moment Magnitude", "Mw", [r["mw"] for r in rows]),
    ]
    ev = solution["event"]
    pref = solution["preferred"]
    vr_max_depth = max(rows, key=lambda r: r["vr"])["depth_km"]
    dc_max_depth = max(rows, key=lambda r: r["pdc"])["depth_km"]

    # seaborn colorblind palette
    c_geonet, c_vr, c_dc = "#0072B2", "#E69F00", "#CC79A7"
    ref_lines = [
        (ev["depth_km"], c_geonet,
         f"GeoNet depth {ev['depth_km']:g} km"),
        (vr_max_depth, c_vr, f"Max VR = {vr_max_depth:g} km"),
        (dc_max_depth, c_dc, f"Max DC = {dc_max_depth:g} km"),
    ]
    if pref["depth_km"] not in (vr_max_depth, dc_max_depth):
        ref_lines.append((pref["depth_km"], "black",
                          f"Preferred = {pref['depth_km']:g} km"))

    import config
    from obspy.imaging.beachball import beach

    stations = "_".join(r["station"] for r in solution["stations_used"])
    vr_max = max(r["vr"] for r in rows)
    in_window = [r for r in rows
                 if r["vr"] >= vr_max * (1 - config.P.invert.depthUncPct / 100.0)]
    dc_win_depth = max(in_window, key=lambda r: r["pdc"])["depth_km"]
    geonet_depth = min(depths, key=lambda d: abs(d - ev["depth_km"]))

    # strip: ~7 mechanisms pinned to the key depths (GeoNet, max VR,
    # windowed max DC, preferred) with neighbours of the preferred depth
    # filled in, to make the depth trade-off around the solution visual
    # always include the GLOBAL max-DC depth (the teal reference line must
    # have its ball in the strip), plus GeoNet, max VR and the preferred
    key_depths = {geonet_depth, vr_max_depth, dc_max_depth, dc_win_depth,
                  pref["depth_km"]}
    i_pref = depths.index(pref["depth_km"])
    step = 1
    limit = min(8, len(depths))
    while len(key_depths) < limit:
        for j in (i_pref - step, i_pref + step):
            if 0 <= j < len(depths) and len(key_depths) < limit:
                key_depths.add(depths[j])
        step += 1
    window = [r for r in rows if r["depth_km"] in key_depths]
    window.sort(key=lambda r: r["depth_km"])
    # rim colours match the reference lines; preferred wins a collision
    edge_for = {geonet_depth: c_geonet, vr_max_depth: c_vr,
                dc_max_depth: c_dc, dc_win_depth: c_dc,
                pref["depth_km"]: "black"}

    with plt.style.context("default"):
        fig, axes = plt.subplots(1, 3, figsize=(11, 6))
        for (title, ylabel, values), ax in zip(series, axes.ravel()):
            handles = [
                ax.axvline(d, color=c, lw=1.5, label=lab)
                for d, c, lab in ref_lines
            ]
            if solution.get("depth_v8"):
                lo, hi = solution["depth_v8"]["range"]["range_km"]
                span = ax.axvspan(lo, hi, color="0.85", zorder=0,
                                  label=f"Depth range {lo:g}-{hi:g} km (F test)")
                if title == series[0][0]:
                    handles_span = span
            ax.plot(depths, values, "o", color="black", ms=4)
            ax.set_title(title, fontsize=11)
            ax.set_ylabel(ylabel, fontsize=9)
            ax.tick_params(labelsize=8)
        for ax in axes:
            ax.set_xlabel("Depth (km)", fontsize=9)
        band_hz = solution.get("filter_band_hz")
        band_txt = (f",  Filter: {1/band_hz[1]:.0f}-{1/band_hz[0]:.0f} s"
                    if band_hz else "")
        v8 = solution.get("depth_v8")
        fig.suptitle(
            f"Depth Sensitivity - {ev['public_id']}  "
            f"{ev['origin_time'][:16]}{band_txt},  Stations: {stations}"
            + (f"\n{v8['statement']}" if v8 else ""),
            fontsize=11,
        )
        if v8:
            handles = handles + [handles_span]
        fig.legend(handles=handles, loc="lower center",
                   ncol=min(len(handles), 3), fontsize=9, frameon=True,
                   bbox_to_anchor=(0.5, 0.30))
        fig.tight_layout(rect=[0, 0.38, 1, 1])

        # mechanism strip: solutions across the selection window (VR within
        # tolerance of max), where VR is flat but the mechanism can swing
        axb = fig.add_axes([0.06, 0.02, 0.88, 0.26])
        axb.set_xlim(0, max(len(window), 1))
        axb.set_ylim(0, 1.5)
        axb.set_aspect("equal")
        axb.axis("off")
        axb.set_anchor("S")
        for i, r in enumerate(window):
            tensor = r.get("tensor_rtp_dyne_cm")
            if tensor:
                fm = [tensor["MRR"], tensor["MTT"], tensor["MPP"],
                      tensor["MRT"], tensor["MRP"], tensor["MTP"]]
            else:  # older archives: DC mechanism only
                p1 = r["plane1"]
                fm = [p1["strike"], p1["dip"], p1["rake"]]
            edge = edge_for.get(r["depth_km"], "0.4")
            is_pref = r["depth_km"] == pref["depth_km"]
            try:
                ball = beach(
                    fm, xy=(i + 0.5, 0.95), width=0.75,
                    linewidth=1.8 if is_pref else 1.2,
                    facecolor="firebrick", edgecolor=edge)
            except ValueError:
                # a degenerate tensor at one trial depth gives obspy an
                # empty polygon; skip that ball rather than lose the figure
                ball = None
            if ball is not None:
                if not is_pref:  # wash out everything but the selected
                    ball.set_alpha(0.45)
                axb.add_collection(ball)
            axb.text(i + 0.5, 0.38, f"{r['depth_km']:g} km", ha="center",
                     va="top", fontsize=8)
            axb.text(i + 0.5, 0.22, f"DC {r['pdc']:.0f}%", ha="center",
                     va="top", fontsize=8, color="0.35")
        axb.text(0.0, 1.45,
                 "deviatoric mechanism vs depth around the solution "
                 "(rims: blue=GeoNet, orange=max VR, teal=max DC, "
                 "black=preferred)",
                 fontsize=9, va="top")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_band_waveforms(band_dir: Path, solution: dict,
                        out_path: Path) -> Path:
    """One record section per filter band showing EVERY candidate station
    with data — used, eliminated-by-fit, and rejected (low signal / amplitude
    outlier) — so exclusions can be judged from the waveforms themselves.
    Traces are the processed displacement data (cm) actually offered to the
    inversion; rejected stations come from the rejected_*.dat files that
    waveforms.py now writes instead of discarding.
    """
    from obspy import read

    import config as _config

    mag = solution["event"].get("prelim_mag") or solution["event"].get("mw")
    tail = _config.window_tail_s(mag)
    used_ids = {f"{r['network']}.{r['station']}.{r['location']}"
                for r in solution["stations_used"]}
    window_ends = {f"{r['network']}.{r['station']}.{r['location']}":
                   r.get("window_end_s")
                   for r in solution["stations_used"]
                   if r.get("window_end_s") is not None}
    reasons = {d["station"]: d.get("reason", "")
               for d in solution.get("stations_dropped", [])}
    # every station's own evidence, so "rejected by a wrong core" is
    # visible from the figure alone
    info = {f"{r['network']}.{r['station']}.{r['location']}": r
            for r in (solution.get("stations_used", [])
                      + solution.get("stations_dropped", []))
            if "network" in r}

    def _annotate(sid, base):
        r = info.get(sid, {})
        bits = []
        if r.get("snr_med") is not None:
            s = r.get("snr") or {}
            bits.append(f"SNR {r['snr_med']:g}"
                        + (f" (Z{s['Z']:g} R{s['R']:g} T{s['T']:g})"
                           if s else ""))
        if r.get("station_vr") is not None:
            bits.append(f"own VR {r['station_vr']:g}")
        # the solved time shift: a large one means the fit came from
        # sliding the trace, not from the mechanism
        if r.get("zcor_s") is not None:
            bits.append(f"shift {r['zcor_s']:+g} s")
        if r.get("distance_km") is not None:
            bits.append(f"{r['distance_km']:.0f} km")
        head = " | ".join(bits)
        return f"{head}\n{base}" if head else base

    entries = []
    for zf in sorted(band_dir.glob("*.Z.dat")):
        rejected = zf.name.startswith("rejected_")
        sid = zf.name[len("rejected_"):-len(".Z.dat")] if rejected \
            else zf.name[:-len(".Z.dat")]
        comps = {}
        for comp in "ZRT":
            p = band_dir / f"{'rejected_' if rejected else ''}{sid}.{comp}.dat"
            if p.exists():
                comps[comp] = read(str(p), format="SAC")[0]
        assert "Z" in comps, f"{sid}: Z component missing"
        hdr = comps["Z"].stats.sac
        if sid in used_ids:
            status, color = "used", "black"
        elif rejected:
            status, color = reasons.get(sid, "rejected"), "0.62"
        else:
            status, color = reasons.get(sid, "did not earn a seat"), "#D55E00"
        entries.append(dict(sid=sid, comps=comps, dist=float(hdr.dist),
                            az=float(hdr.az), status=_annotate(sid, status),
                            color=color, used=sid in used_ids))
    assert entries, f"no .dat waveforms found in {band_dir}"
    entries.sort(key=lambda e: e["dist"])

    n = len(entries)
    fig, axes = plt.subplots(
        n, 3, figsize=(11, 0.95 * n + 1.2), sharex=True, squeeze=False)
    for i, e in enumerate(entries):
        norm = max(np.abs(tr.data).max() for tr in e["comps"].values())
        norm = norm if norm > 0 else 1.0
        for j, comp in enumerate("ZRT"):
            ax = axes[i, j]
            ax.set_yticks([])
            ax.set_ylim(-1.15, 1.15)
            for s in ("top", "right", "left"):
                ax.spines[s].set_visible(False)
            tr = e["comps"].get(comp)
            if tr is None:
                ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
                        ha="center", fontsize=6, color="0.5")
                continue
            t = float(tr.stats.sac.b) + tr.times()
            # grey out what lies beyond the inversion window: prefer the
            # signal-aware per-station end recorded in the solution,
            # fall back to the kinematic formula
            wend = window_ends.get(e["sid"])
            if wend is not None:
                tend = float(wend)
            else:
                from config import P as _P
                wlen = int(min(_config.INV_NPTS, max(
                    _P.station.windowMinS,
                    _config.TIME_BEFORE_S
                    + e["dist"] / _P.station.groupVelKms + tail)))
                tend = wlen - _config.TIME_BEFORE_S
            if tend < t[-1]:
                ax.axvspan(tend, t[-1], color="0.92", zorder=0)
            ax.plot(t, tr.data / norm, color=e["color"], linewidth=0.7)
            ax.text(0.995, 0.96, f"{np.abs(tr.data).max():.2e} cm",
                    transform=ax.transAxes, ha="right", va="top",
                    fontsize=5.5, color="0.45")
            if i == 0:
                ax.set_title(comp, fontsize=9)
        axes[i, 0].text(
            -0.02, 0.80, f"{e['sid'].split('.')[1]}  "
            f"{e['dist']:.0f} km  az {e['az']:.0f}°",
            transform=axes[i, 0].transAxes, ha="right", va="center",
            fontsize=7, fontweight="bold" if e["used"] else "normal",
            color="black" if e["used"] else "0.35")
        lines = [ln[:64] for ln in e["status"].splitlines()][:2]
        axes[i, 0].text(
            -0.02, 0.32, "\n".join(lines),
            transform=axes[i, 0].transAxes, ha="right", va="center",
            fontsize=5.5, linespacing=1.5,
            color="black" if e["used"] else e["color"])
    for j in range(3):
        axes[-1, j].set_xlabel("time from origin (s)", fontsize=7)
        axes[-1, j].tick_params(labelsize=6)

    band = solution.get("filter_band_hz")
    band_txt = (f"  band {1/band[1]:.0f}–{1/band[0]:.0f} s"
                if band else "")
    ev = solution["event"]
    fig.suptitle(
        f"{ev['public_id']} — all candidate stations{band_txt}   "
        "(black = used, orange = eliminated by fit, grey = rejected; "
        "traces normalised per station)", fontsize=9, y=0.995)
    fig.subplots_adjust(left=0.26, right=0.985, top=1 - 0.55 / (n + 1.2),
                        bottom=0.55 / (n + 1.2), hspace=0.35, wspace=0.08)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_station_ledger_map(solution: dict, out_path: Path) -> Path:
    """One-panel station ledger: every station the pipeline considered,
    what happened to it, and why. Used for events with no coherent
    solution (there is no mechanism to plot) and as a review aid.

    Used stations are coloured by their own VR; demoted-but-used stations
    carry a ring; rejects are marker-coded by cause (see
    invert.reason_class). Everything is named."""
    import cartopy.crs as ccrs

    import config as _config
    import invert as _invert

    ev = solution["event"]
    used = solution.get("stations_used", [])
    dropped = [d for d in solution.get("stations_dropped", [])
               if "latitude" in d]
    roi = map_style.square_region(
        map_style.event_region(ev, used or dropped, pad_deg=0.6))

    fig = plt.figure(figsize=(8.5, 9.0))
    ax = map_style.geo_axes(fig, [0.08, 0.10, 0.86, 0.80], roi)
    map_style.draw_context(ax, roi, ccrs, gnss=False)
    map_style.scale_bar(ax, roi, ccrs)

    styles = {
        "nodata": dict(marker="s", color="0.8", markeredgecolor="0.5",
                       label="no usable data"),
        "snr": dict(marker="v", color="0.7", markeredgecolor="0.45",
                    label="low SNR"),
        "amp": dict(marker="x", color="0.35", label="amplitude outlier"),
        "not_selected": dict(marker="^", color="white",
                             markeredgecolor="0.5",
                             label="not selected (sector round-robin)"),
        "fit": dict(marker="^", color="white", markeredgecolor="#D55E00",
                    label="poor fit (dropped by the loop)"),
        "shift": dict(marker="^", color="#D55E00", markeredgecolor="black",
                      label="time shift over the cap"),
        "abort": dict(marker="^", color="0.75", markeredgecolor="0.4",
                      label="pool (no coherent solution)"),
        "other": dict(marker="^", color="0.85", markeredgecolor="0.5",
                      label="other"),
    }
    seen = set()
    for d in dropped:
        cls = _invert.reason_class(d.get("reason", ""))
        st = dict(styles.get(cls, styles["other"]))
        lab = st.pop("label")
        ax.plot(d["longitude"], d["latitude"], linestyle="none",
                markersize=7, markeredgewidth=1.0,
                label=None if lab in seen else lab,
                transform=ccrs.PlateCarree(), zorder=5, **st)
        seen.add(lab)
        ax.annotate(d["station"].split(".")[1] if "." in d["station"]
                    else d["station"],
                    (d["longitude"], d["latitude"]), xytext=(4, -4),
                    textcoords="offset points", fontsize=6, color="0.45",
                    xycoords=ccrs.PlateCarree()._as_mpl_transform(ax))
    if used:
        vals = [r.get("station_vr", 0.0) for r in used]
        sc = ax.scatter([r["longitude"] for r in used],
                        [r["latitude"] for r in used], c=vals,
                        cmap="viridis", vmin=0, vmax=100, marker="^", s=110,
                        edgecolors="black", linewidths=0.6,
                        transform=ccrs.PlateCarree(), zorder=8,
                        label="used")
        for r in used:
            ax.annotate(r["station"], (r["longitude"], r["latitude"]),
                        xytext=(5, 5), textcoords="offset points",
                        fontsize=7, fontweight="bold",
                        xycoords=ccrs.PlateCarree()._as_mpl_transform(ax))
        cax = fig.add_axes([0.30, 0.055, 0.40, 0.012])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_label("own station VR (%)", fontsize=8)
        cb.ax.tick_params(labelsize=7)
    ax.plot(ev["longitude"], ev["latitude"], "*", color="#D55E00",
            markeredgecolor="black", markersize=17,
            transform=ccrs.PlateCarree(), zorder=10)
    ax.legend(loc="lower left", fontsize=7, framealpha=0.9)

    if _config.is_solved(solution):
        p = solution["preferred"]
        head = (f"{ev['public_id']}  Mw {p['mw']:.2f}  "
                f"depth {p['depth_km']:g} km  VR {p['vr']:.0f}%  "
                f"grade {solution['quality']['grade']}")
    else:
        ab = solution["abort"]
        head = (f"{ev['public_id']}  M{ev['prelim_mag']:.1f}  "
                f"NO COHERENT SOLUTION\n{ab['stage']}: {ab['reason']}")
    ax.set_title(f"{head}\nstation ledger: "
                 f"{len(used)} used, {len(dropped)} not used", fontsize=10)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path
