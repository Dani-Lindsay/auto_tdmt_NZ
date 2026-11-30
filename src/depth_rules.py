"""Selection v8 depth rules (depth/shift review, D. Lindsay 2026-11-30).

Pure functions on a depth profile, so every rule is testable without data.
Tested on the 20 largest events since 2026-07-01 (real data, v7 station sets;
~/work/proj_tdmt_NZ/depth_shift_review_2026-11-30/top20/):

* f_tolerance: the VR drop that is not significant, from a 95% F test on the
  misfit E = 100 - VR with one datum per trace (nu = 3 N - 5 for N stations,
  5 deviatoric parameters). Samples within a trace are strongly correlated
  after the 10-50 s filter, so counting samples would make every depth range
  look sharp.
* pick_depth: maximum VR, with an isolated-spike guard (one depth more than
  depthSpikeVR above BOTH neighbours is judged against the 3-point running
  median; edges padded by reflection).
* depth_range / depth_class: depths whose misfit is within the F tolerance of
  the minimum; width <= 10 km resolved, <= 25 km moderate, else unresolved.
* mechanism_stability: largest minimum rotation angle (Townend) of any depth
  in the range from the preferred mechanism; stable if <= mechStableDeg. Depth
  resolution and mechanism stability are separate questions: a shallow event
  can have a sharp depth and a mechanism that swings, and an offshore event a
  flat depth curve with a steady mechanism.
* t0_flags: the cycle-skip guard on VR(T0) at one depth. The shift used is the
  maximum-VR T0; the guard only FLAGS: 'unbounded' (a search-limit T0 is
  within tolerance: VR still rising at the edge), 'ambiguous' (a second VR
  peak at least one shortest period away is within tolerance: a possible
  cycle skip), 'beyond_cap' (|T0| above the v7 cap).
"""
from __future__ import annotations

import numpy as np
from scipy.signal import find_peaks
from scipy.stats import f as fdist

from config import P


def f_tolerance(vr_max: float, n_traces: int) -> float:
    """VR points below vr_max that are not significantly worse (95% F test,
    one datum per trace, 5 parameters)."""
    nu = n_traces - 5
    assert nu >= 1, f"{n_traces} traces cannot constrain 5 parameters"
    return float((100.0 - vr_max) * fdist.ppf(0.95, 1, nu) / nu)


def pick_depth(profile: list[dict]) -> dict:
    """Maximum-VR depth with the isolated-spike guard.
    profile: rows with depth_km, vr (sorted by depth)."""
    rows = sorted(profile, key=lambda r: r["depth_km"])
    vr = np.array([r["vr"] for r in rows], dtype=float)
    n = len(vr)
    ib = int(np.argmax(vr))
    nb = [vr[j] for j in (ib - 1, ib + 1) if 0 <= j < n]
    jump = float(vr[ib] - max(nb)) if nb else 0.0
    spike = jump > P.invert.depthSpikeVR
    if spike and n >= 3:
        pad = np.concatenate([[vr[1]], vr, [vr[-2]]])
        med = np.array([np.median(pad[i:i + 3]) for i in range(n)])
        ip = int(np.argmax(med))
    else:
        ip = ib
    z = rows[ip]["depth_km"]
    if spike:
        rule = (f"maximum VR after an isolated-spike check: the raw maximum at "
                f"{rows[ib]['depth_km']:g} km stood {jump:.1f} VR above both neighbours, "
                f"so the maximum of the 3-point running median was used")
    else:
        rule = "maximum VR"
    return {"depth_km": z, "rule": rule, "raw_max_depth_km": rows[ib]["depth_km"],
            "spike": bool(spike), "spike_jump_vr": round(jump, 1),
            "at_grid_edge": ip in (0, n - 1)}


def depth_range(profile: list[dict], n_traces: int) -> dict:
    rows = sorted(profile, key=lambda r: r["depth_km"])
    vr = np.array([r["vr"] for r in rows], dtype=float)
    tol = f_tolerance(float(vr.max()), n_traces)
    ok = vr >= vr.max() - tol
    z = np.array([r["depth_km"] for r in rows])
    lo, hi = float(z[ok].min()), float(z[ok].max())
    width = hi - lo
    res_km, mod_km = P.invert.depthClassKm
    cls = "resolved" if width <= res_km else "moderate" if width <= mod_km else "unresolved"
    return {"range_km": [lo, hi], "width_km": round(width, 1), "class": cls,
            "vr_tolerance": round(tol, 1), "n_traces": int(n_traces),
            "depths_in_range_km": [float(x) for x in z[ok]]}


def mechanism_stability(profile: list[dict], depth_km: float, in_range_km: list[float]) -> dict:
    """profile rows need plane1 {strike, dip, rake}, mw, pdc."""
    from invert import min_rotation_angle_deg
    by_z = {r["depth_km"]: r for r in profile}
    ref = by_z[depth_km]["plane1"]
    ref = (ref["strike"], ref["dip"], ref["rake"])
    rots, mws, dcs = [], [], []
    for z in in_range_km:
        p = by_z[z]["plane1"]
        rots.append(min_rotation_angle_deg(ref, (p["strike"], p["dip"], p["rake"])))
        mws.append(by_z[z]["mw"]); dcs.append(by_z[z]["pdc"])
    rmax = float(max(rots))
    return {"max_rotation_deg": round(rmax, 1), "median_rotation_deg": round(float(np.median(rots)), 1),
            "stable": rmax <= P.invert.mechStableDeg, "threshold_deg": P.invert.mechStableDeg,
            "mw_range": [round(min(mws), 2), round(max(mws), 2)],
            "dc_range": [round(min(dcs)), round(max(dcs))]}


def t0_flags(T0s, vrs, n_traces: int, shortest_period_s: float) -> dict:
    """Cycle-skip guard on VR(T0) at one depth (T0 in s, NaN = infeasible).
    Returns the max-VR T0 and its flags."""
    T0s = np.asarray(T0s, dtype=float); vrs = np.asarray(vrs, dtype=float)
    ok = np.isfinite(vrs)
    T, V = T0s[ok], vrs[ok]
    tol = f_tolerance(float(V.max()), n_traces)
    within = V >= V.max() - tol
    # VR(T0) is flat over ~2r because each station's residual absorbs T0:
    # among T0s tied at the maximum (within 0.1 VR, same fit) report the
    # one nearest zero. (Not the nearest within tolerance: that slides down
    # the flank and loses fit, 2026p896580 77 -> 58 VR.)
    tied = np.flatnonzero(V >= V.max() - 0.1)
    jb = int(tied[np.argmin(np.abs(T[tied]))])
    flags = []
    if within[0] or within[-1]:
        flags.append("unbounded")
    pk, _ = find_peaks(V, prominence=3.0)          # interior peaks; 3 VR > search noise
    pk = [p for p in pk if within[p]]
    if any(abs(T[p] - T[jb]) >= shortest_period_s for p in pk):
        flags.append("ambiguous")
    if abs(T[jb]) > P.invert.sweepShiftMaxS:
        flags.append("beyond_cap")
    return {"T0_s": float(T[jb]), "flags": flags, "vr_tolerance": round(tol, 1),
            "within_tolerance_T0_s": [float(T[within].min()), float(T[within].max())]}


FLAG_TEXT = {
    "unbounded": "time shift unconstrained (VR still rising at the search limit)",
    "ambiguous": "time shift ambiguous (a second fit one period away; possible cycle skip)",
    "beyond_cap": "large time shift",
}


def statement(info: dict) -> str:
    """One line for the email and figures, e.g.
    'Mechanism stable, depth 6-9 km (resolved)'."""
    m, r = info["mechanism"], info["range"]
    lo, hi = r["range_km"]
    s = (f"Mechanism {'stable' if m['stable'] else 'unstable'}, depth "
         f"{lo:g}-{hi:g} km ({r['class']})")
    if not m["stable"]:
        s += f"; mechanism rotates up to {m['max_rotation_deg']:.0f} deg over that range"
    fl = info.get("t0", {}).get("flags", [])
    if fl:
        T0 = info["t0"]["T0_s"]
        s += "; " + "; ".join(FLAG_TEXT[f] + (f" ({T0:+g} s)" if f == "beyond_cap" else "") for f in fl)
    return s
