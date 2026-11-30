"""Shared matplotlib/cartopy map styling for all outward-facing figures.

House rules: cartopy geographic axes with OCEAN, LAND, COASTLINE features
and labelled gridlines; cmcrameri 'vik' for diverging fields; fonts sized
for an A4 page or a slide. The per-event figures stay in matplotlib so they
match the mttime waveform figures; the one exception is the README
overview map (figure.make_overview_map), drawn with PyGMT for its shaded
relief and beachball transparency.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "figure.dpi": 150,
})


def event_region(event: dict, stations: list[dict], pad_deg: float = 0.4) -> list:
    """[lon0, lon1, lat0, lat1] covering epicentre + stations, padded, with
    a minimum 1.5 deg span so sparse geometries stay plottable."""
    # 0-360 so an event east of the antimeridian (East Cape, -179.8) and
    # its stations at +178 span 2 degrees, not 358
    lons = [r["longitude"] % 360.0 for r in stations] + [event["longitude"] % 360.0]
    lats = [r["latitude"] for r in stations] + [event["latitude"]]
    lon0, lon1 = min(lons) - pad_deg, max(lons) + pad_deg
    lat0, lat1 = min(lats) - pad_deg, max(lats) + pad_deg
    if lon1 - lon0 < 1.5:
        mid = 0.5 * (lon0 + lon1)
        lon0, lon1 = mid - 0.75, mid + 0.75
    if lat1 - lat0 < 1.5:
        mid = 0.5 * (lat0 + lat1)
        lat0, lat1 = mid - 0.75, mid + 0.75
    return [lon0, lon1, lat0, lat1]


def square_region(region: list) -> list:
    """Expand the shorter side so the region draws square in Mercator
    (width ~ dlon, height ~ dlat/cos(mid_lat)) — used so panels with
    different content still render at identical drawn size."""
    lon0, lon1, lat0, lat1 = region
    mid = 0.5 * (lat0 + lat1)
    w = lon1 - lon0
    h = (lat1 - lat0) / np.cos(np.radians(mid))
    if w > h:
        extra = (w - h) * np.cos(np.radians(mid)) / 2.0
        lat0, lat1 = lat0 - extra, lat1 + extra
    else:
        extra = (h - w) / 2.0
        lon0, lon1 = lon0 - extra, lon1 + extra
    return [lon0, lon1, lat0, lat1]


def _gshhg_full(ax, region) -> None:
    """Land, lakes and shorelines from the full-resolution GSHHG database
    (Wessel & Smith 1996) that ships with GMT in the pixi env
    (gshhg-gmt/binned_GSHHS_f.nc), cut to ``region`` with PyGMT. Natural
    Earth 1:10M has km-scale vertices that read as jagged straight segments
    in a zoomed (tens of km) panel; GSHHG full resolution is ~100 m."""
    import os
    import tempfile

    import cartopy.crs as ccrs
    import pygmt
    from matplotlib.colors import ListedColormap
    from pygmt.clib import Session

    w, e, s, n = region
    pad = 0.05 * max(e - w, n - s)
    w, e, s, n = w - pad, e + pad, s - pad, n + pad
    # GMT needs the region to be a whole number of grid steps: snap outward
    inc = float(f"{(e - w) / 800.0:.1g}")
    w, s = np.floor(w / inc) * inc, np.floor(s / inc) * inc
    e, n = np.ceil(e / inc) * inc, np.ceil(n / inc) * inc
    w, e, s, n = (round(float(v), 10) for v in (w, e, s, n))
    pc = ccrs.PlateCarree()

    # land fill: GMT land mask (ocean 0, land 1, lake 0, island-in-lake 1, pond 0)
    mask = pygmt.grdlandmask(region=[w, e, s, n], spacing=inc,
                             resolution="f", mask_values=[0, 1, 0, 1, 0])
    ax.pcolormesh(mask.lon.values, mask.lat.values, mask.values,
                  cmap=ListedColormap(["#ffffff", "0.85"]), vmin=0, vmax=1,
                  shading="nearest", transform=pc, zorder=0, rasterized=True)

    # shorelines: level 1 = coast, 2-4 = lake / island-in-lake / pond shores
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "shore.txt")
        with Session() as lib:
            lib.call_module("coast", f"-R{w}/{e}/{s}/{n} -Df -W -M ->{out}")
        segs, level, pts = [], 1, []
        with open(out) as fh:
            for line in fh:
                if line.startswith(">"):
                    if pts:
                        segs.append((level, np.array(pts)))
                    pts = []
                    level = int(line.rsplit("Level", 1)[1]) if "Level" in line else 1
                elif line.strip():
                    pts.append([float(v) for v in line.split()[:2]])
        if pts:
            segs.append((level, np.array(pts)))
    for level, xy in segs:
        if level == 1:
            ax.plot(xy[:, 0], xy[:, 1], color="0.15", linewidth=0.6,
                    transform=pc, zorder=2)
        else:
            ax.plot(xy[:, 0], xy[:, 1], color="0.25", linewidth=0.3,
                    transform=pc, zorder=1)


def geo_axes(fig, rect, region, labels=True, grid=True, label_size=9,
             coast="naturalearth"):
    """Cartopy Mercator axes at an explicit figure rect [x, y, w, h]
    (manual placement: cartopy's fixed aspect fights layout engines).
    coast="naturalearth" draws Natural Earth 1:10M (fine for regional
    maps); coast="full" draws full-resolution GSHHG for zoomed panels."""
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    assert coast in ("naturalearth", "full"), f"unknown coast option {coast!r}"
    proj = ccrs.Mercator(central_longitude=0.5 * (region[0] + region[1]))
    ax = fig.add_axes(rect, projection=proj)
    ax.set_extent(region, crs=ccrs.PlateCarree())
    if coast == "full":
        ax.set_facecolor("#ffffff")
        _gshhg_full(ax, region)
    else:
        ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#ffffff",
                       zorder=0)
        ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor="0.85",
                       zorder=0)
        ax.add_feature(cfeature.LAKES.with_scale("10m"), facecolor="#ffffff",
                       edgecolor="0.25", linewidth=0.3, zorder=1)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=0.6,
                       edgecolor="0.15", zorder=2)
    gl = ax.gridlines(draw_labels=labels, linewidth=0.3 if grid else 0.0,
                      color="0.7", alpha=0.6 if grid else 0.0,
                      linestyle="--")
    if labels:
        gl.top_labels = False
        gl.right_labels = False
        gl.xlabel_style = {"size": label_size}
        gl.ylabel_style = {"size": label_size}
    return ax


def vik():
    """cmcrameri vik: scientifically-derived, colourblind-safe diverging."""
    from cmcrameri import cm

    return cm.vik


def roma_fast_red():
    """cmcrameri roma, reversed so red = model fast (positive dV%) and
    blue = model slow; a second diverging palette so the time-shift panel
    is never confused with the vik displacement panel."""
    from cmcrameri import cm

    return cm.roma_r


def add_jackknife_planes(ax, lon, lat, subsets, width_frac: float = 0.16,
                         color: str = "0.15", alpha: float = 0.30) -> None:
    """Thin nodal-plane arcs from jackknife subset solutions drawn over the
    map beachball — the fan width shows the stability of the mechanism."""
    import cartopy.crs as ccrs

    x0, y0 = ax.projection.transform_point(lon, lat, ccrs.PlateCarree())
    xe0, xe1, _, _ = ax.get_extent(crs=ax.projection)
    radius = 0.5 * width_frac * (xe1 - xe0)
    for sub in subsets:
        for key in ("plane1", "plane2"):
            p = sub.get(key)
            if not p:
                continue
            xa, ya = nodal_plane_arc(p["strike"], p["dip"])
            ax.plot(x0 + xa * radius, y0 + ya * radius, "-", color=color,
                    linewidth=0.7, alpha=alpha, zorder=11)


def panel_label(ax, text: str) -> None:
    """Label inside the panel's top-left corner — cartopy's aspect handling
    makes outside titles unreliable with manual axes placement."""
    ax.text(0.02, 0.985, text, transform=ax.transAxes, va="top", ha="left",
            fontsize=9, zorder=20,
            bbox=dict(facecolor="white", edgecolor="0.4", linewidth=0.5,
                      boxstyle="square,pad=0.25"))


def add_beachball(ax, lon, lat, tensor_rtp: dict, width_frac: float = 0.16,
                  facecolor: str = "firebrick") -> None:
    """Full deviatoric moment tensor beachball (obspy/mopad rendering — the
    same as the mttime waveform figures) at a map position. Uses the actual
    tensor elements so any CLVD is represented, not just the closest DC.
    Position/width are computed in the axes' projected coordinates."""
    import cartopy.crs as ccrs
    from obspy.imaging.beachball import beach

    x, y = ax.projection.transform_point(lon, lat, ccrs.PlateCarree())
    x0, x1, _, _ = ax.get_extent(crs=ax.projection)
    mt = [tensor_rtp["MRR"], tensor_rtp["MTT"], tensor_rtp["MPP"],
          tensor_rtp["MRT"], tensor_rtp["MRP"], tensor_rtp["MTP"]]
    ball = beach(mt, xy=(x, y), width=width_frac * (x1 - x0), linewidth=0.6,
                 facecolor=facecolor, zorder=10)
    ax.add_collection(ball)


# ---------------------------------------------------------------------------
# Bundled context datasets (see data/README.md for provenance)
# ---------------------------------------------------------------------------
_FAULTS_CACHE = None


def load_faults():
    """NZ Active Faults (NZAFD 250K, GNS) as a list of (lons, lats) arrays."""
    global _FAULTS_CACHE
    if _FAULTS_CACHE is None:
        import json
        from pathlib import Path

        path = Path(__file__).parent / "data" / "nz_active_faults.geojson"
        segments = []
        for feat in json.loads(path.read_text())["features"]:
            geom = feat["geometry"]
            lines = (geom["coordinates"] if geom["type"] == "MultiLineString"
                     else [geom["coordinates"]])
            for line in lines:
                arr = np.asarray(line, dtype=float)
                segments.append((arr[:, 0], arr[:, 1]))
        _FAULTS_CACHE = segments
    return _FAULTS_CACHE


def load_gnss_marks():
    """Operating GeoNet GNSS marks (delta snapshot) as a DataFrame."""
    import pandas as pd
    from pathlib import Path

    df = pd.read_csv(Path(__file__).parent / "data" / "gnss_marks.csv")
    return df[df["End Date"].str.startswith("9999")]


def scale_bar(ax, region, ccrs):
    """Simple km scale bar, bottom-left."""
    lon0, lon1, lat0, lat1 = region
    mid_lat = 0.5 * (lat0 + lat1)
    span_km = (lon1 - lon0) * 111.32 * np.cos(np.radians(mid_lat))
    km = min([1, 2, 5, 10, 20, 50, 100, 200],
             key=lambda k: abs(k - 0.25 * span_km))
    dlon = km / (111.32 * np.cos(np.radians(mid_lat)))
    x0 = lon0 + 0.05 * (lon1 - lon0)
    y = lat0 + 0.06 * (lat1 - lat0)
    ax.plot([x0, x0 + dlon], [y, y], "-", color="black", linewidth=3,
            transform=ccrs.PlateCarree(), zorder=15,
            solid_capstyle="butt")
    ax.text(x0 + 0.5 * dlon, y + 0.015 * (lat1 - lat0), f"{km} km",
            ha="center", va="bottom", fontsize=8,
            transform=ccrs.PlateCarree(), zorder=15)


def draw_context(ax, region, ccrs, gnss=True, gnss_labels=False):
    """Active faults (+ optionally operating GNSS marks) in the region."""
    lon0, lon1, lat0, lat1 = region
    for lons, lats in load_faults():
        if (lons.max() < lon0 or lons.min() > lon1
                or lats.max() < lat0 or lats.min() > lat1):
            continue
        ax.plot(lons, lats, "-", color="#8B3A3A", linewidth=0.6, alpha=0.8,
                transform=ccrs.PlateCarree(), zorder=4)
    if not gnss:
        return 0
    marks = load_gnss_marks()
    inside = marks[
        (marks.Longitude >= lon0) & (marks.Longitude <= lon1)
        & (marks.Latitude >= lat0) & (marks.Latitude <= lat1)
    ]
    ax.plot(inside.Longitude, inside.Latitude, "s", color="#0173B2",
            markeredgecolor="black", markeredgewidth=0.3, markersize=5,
            transform=ccrs.PlateCarree(), zorder=6)
    if gnss_labels:
        for _, m in inside.iterrows():
            ax.annotate(m.Mark, (m.Longitude, m.Latitude), xytext=(3, 3),
                        textcoords="offset points", fontsize=6,
                        color="#0173B2")
    return len(inside)


def nodal_plane_arc(strike: float, dip: float, n: int = 315):
    """Trace of one nodal plane on a unit beachball, using the SAME
    projection as obspy's beach()/plot_dc (Andy Michael's bb.m adaptation:
    r = (90-dip)/sqrt(sin^2 phi + cos^2 phi (90-dip)^2/90^2), azimuth from
    north clockwise) so overlays coincide exactly with the drawn ball."""
    d = min(dip, 89.9999)
    phi = np.linspace(0.0, np.pi, n)
    l = np.sqrt(
        (90.0 - d) ** 2
        / (np.sin(phi) ** 2
           + np.cos(phi) ** 2 * (90.0 - d) ** 2 / 8100.0))
    r = l / 90.0
    az = phi + np.radians(strike)
    return r * np.sin(az), r * np.cos(az)


def inset_dc_ball(fig, rect, plane1: dict, plane2: dict,
                  highlight_color: str = "#0072B2"):
    """Small DC beachball inset with the modelled plane (plane1) traced in
    a highlight colour over the standard nodal lines."""
    from obspy.imaging.beachball import beach

    ax = fig.add_axes(rect)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.45, 1.25)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_collection(beach(
        [plane1["strike"], plane1["dip"], plane1["rake"]], xy=(0, 0),
        width=2.0, linewidth=0.8, facecolor="firebrick"))
    x, y = nodal_plane_arc(plane1["strike"], plane1["dip"])
    ax.plot(x, y, "-", color=highlight_color, linewidth=2.2, zorder=120,
            solid_capstyle="round")
    ax.text(0, -1.38, "modelled plane", ha="center", va="center", fontsize=7,
            color=highlight_color)
    return ax
