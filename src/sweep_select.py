"""3b. Station selection v7: exhaustive station sets + time-shift sweep + DC-on-plateau depth.

What the 2026-11-17 Arthur's Pass review (2026p866048) taught, now automated:

1. Every station SET is tried, not a drop loop. At each trial depth every
   subset of the pool (>= sweepMinStations, every member own VR >= stationVRFloor,
   >= sweepMinSectors azimuth sectors) is solved exactly from per-station
   normal-equation blocks (subsets.py, the v6 study kernel), so no drop
   order can decide the answer (Fukuyama et al. 1998).
2. Every station's time shift is SWEPT on a grid (-sweepShiftMaxS..+sweepShiftMaxS s)
   and refined by coordinate descent for the best sets. mttime's free
   cross-correlation picks the largest |correlation| peak; a station near a
   nodal plane then looks like bad data (own VR < 0) when a +2..+4 s
   velocity-model delay would fit it at own VR 80-95.
3. The set is chosen at the best-fitting depth: within sweepVRTolerance VR
   points of the maximum, most sectors first, then most stations, then VR
   (dropping stations always raises VR; Triantafyllis et al. 2016).
4. The chosen set with its shifts is inverted at EVERY depth (the smooth
   VR-depth curve the reviewer asked for), and the preferred depth is the
   maximum %DC among depths within depthVRTolerance VR points of the VR
   maximum (depthRule maxdc; the reviewer's EPS207 practice) - VR alone is
   flat over 10+ km for shallow events while %DC peaks sharply.
5. The leave-one-out jackknife keeps the shifts (invert.jackknife(shifts=)).

Selection v8 (depth/shift review, D. Lindsay 2026-11-30; depthShiftRule
common): steps 1-3 are unchanged, so the station set is v7's. Step 4 then
re-fits the set's time shifts at EVERY depth as one event-wide shift T0
(-sweepT0MaxS..+sweepT0MaxS) plus a per-station residual
|r| <= sweepResidualMaxS (_common_scan), and the depth rules of
depth_rules.py apply (maximum VR with the isolated-spike guard, F-test depth
range and class, mechanism stability over the range, cycle-skip flags on
VR(T0)). v7 froze the choice depth's shifts at every depth, and the 8 s cap
clipped the T0 of offshore events (2026p896580 needs about -15 s). The final
mttime run is then one run per depth with that depth's shifts.

Cost: pool <= 16 stations -> <= 65k sets x 24 depths vectorised, then
sweepTopSets refinements per depth: ~1-3 min per band on a laptop.
"""
from __future__ import annotations

import itertools
import os
from pathlib import Path

import numpy as np

import config
import depth_rules
import subsets
from config import P
from geonet import Event
from invert import NoCoherentSolution, run_inversion, station_id, station_reads, write_mtinv


def _common() -> bool:
    assert P.invert.depthShiftRule in ("common", "frozen"), P.invert.depthShiftRule
    return P.invert.depthShiftRule == "common"


def _shift_grid() -> list[int]:
    """Shifts (samples) for which blocks are built: the v7 grid, widened to
    T0 +- r under depthShiftRule common."""
    s = config.MAX_SHIFT_S if _common() else P.invert.sweepShiftMaxS
    s = int(round(s / config.DT))
    return list(range(-s, s + 1))


def _v7_index_range(shifts: list[int]) -> tuple[int, int]:
    """Index range of the v7 shift grid (-sweepShiftMaxS..+) inside ``shifts``:
    the station-set choice (stages A and B) always uses the v7 grid."""
    s = int(round(P.invert.sweepShiftMaxS / config.DT))
    return shifts.index(-s), shifts.index(s)


def _tensor(inv, a, depth: float):
    from mttime.core.tensor import Tensor
    t = Tensor(inv._a2m(a) * 1e20, depth=depth, inversion_type=inv.config.inversion_type,
               components=inv.config.components, station_table=inv.config.station_table.iloc[:1],
               station_VR=np.array([0.0]), total_VR=0.0)
    t.decompose()
    fps = np.asarray(t.fps, dtype=float)
    return float(t.pdc), float(t.mw), fps


class _Blocks:
    """Per-station blocks for every forced shift at one depth: arrays (S, n, ...)."""

    def __init__(self, inv, depth: float, shifts: list[int]):
        n = inv.config.nsta
        S = len(shifts)
        self.depth, self.shifts = depth, shifts
        self.A = np.zeros((S, n, 5, 5)); self.b = np.zeros((S, n, 5)); self.c = np.zeros((S, n))
        self.U = np.zeros_like(self.A); self.u = np.zeros_like(self.b); self.e = np.zeros_like(self.c)
        inv._load_green(depth)
        inv._correlate()                                          # mttime's own shifts, the seed
        self.auto = (inv.config.station_table.ts.values - config.TIME_BEFORE_S).astype(int)
        for si, s in enumerate(shifts):
            inv.config.station_table["ts"] = config.TIME_BEFORE_S + s
            inv._data_to_d(); inv._weights()
            B = subsets.blocks_from_state(inv, depth)
            self.A[si], self.b[si], self.c[si] = B.A, B.b, B.c
            self.U[si], self.u[si], self.e[si] = B.U, B.u, B.e

    def solve(self, sta_idx, shift_idx: np.ndarray):
        """shift_idx (m, k) -> VR (m,), own VR (m, k), a (m, 5)."""
        m, k = shift_idx.shape
        As = np.zeros((m, 5, 5)); bs = np.zeros((m, 5)); cs = np.zeros(m)
        for j, st in enumerate(sta_idx):
            As += self.A[shift_idx[:, j], st]; bs += self.b[shift_idx[:, j], st]; cs += self.c[shift_idx[:, j], st]
        try:
            a = np.linalg.solve(As, bs[..., None])[..., 0]
        except np.linalg.LinAlgError:
            return np.full(m, -np.inf), np.full((m, k), -np.inf), np.zeros((m, 5))
        vr = (1 - (cs - 2 * np.einsum("mj,mj->m", a, bs) + np.einsum("mj,mjk,mk->m", a, As, a)) / cs) * 100
        own = np.zeros((m, k))
        for j, st in enumerate(sta_idx):
            Uj = self.U[shift_idx[:, j], st]; uj = self.u[shift_idx[:, j], st]; ej = self.e[shift_idx[:, j], st]
            own[:, j] = (1 - (ej - 2 * np.einsum("mj,mj->m", a, uj) + np.einsum("mj,mjk,mk->m", a, Uj, a)) / ej) * 100
        return vr, own, a

    def at_auto(self) -> subsets.Blocks:
        """A plain Blocks object with every station at its mttime shift (stage A),
        clipped to the v7 grid."""
        n = len(self.auto)
        s7 = int(round(P.invert.sweepShiftMaxS / config.DT))
        si = np.array([self.shifts.index(int(np.clip(s, -s7, s7))) for s in self.auto])
        ar = np.arange(n)
        return subsets.Blocks(self.depth, [str(i) for i in ar], self.A[si, ar], self.b[si, ar], self.c[si, ar],
                              self.U[si, ar], self.u[si, ar], self.e[si, ar], si)


def _refine(blk: _Blocks, sta_idx: list[int], sh: list[int], floor: float, passes: int = 4):
    """Coordinate descent on each station's shift index over the v7 grid;
    objective VR, every own VR >= floor."""
    sh = list(sh)
    i0, i1 = _v7_index_range(blk.shifts)
    allowed = list(range(i0, i1 + 1))
    for _ in range(passes):
        changed = False
        for j in range(len(sta_idx)):
            grid = np.array([[*sh[:j], g, *sh[j + 1:]] for g in allowed])
            vr, own, _ = blk.solve(sta_idx, grid)
            vr = np.where(own.min(axis=1) >= floor, vr, -np.inf)
            jb = int(np.argmax(vr))
            g = allowed[jb]
            if np.isfinite(vr[jb]) and g != sh[j]:
                sh[j] = g; changed = True
        if not changed:
            break
    vr, own, a = blk.solve(sta_idx, np.array([sh]))
    return sh, float(vr[0]), own[0], a[0]


def _common_scan(blk: _Blocks, sta_idx: list[int], T0s: list[int], R: int):
    """VR(T0) at one depth for an event-wide shift T0 (samples): for each T0 the
    best per-station residuals |r| <= R by coordinate descent on VR, continued
    from the neighbouring T0 in both directions (plain descent from r = 0 sticks
    up to 54 VR low on the flanks; the continued descent matches the exhaustive
    search to within 0.94 VR at the best T0 on all 595 event-depths of the
    top-20 test, top20/descent_check.py). Returns (vr (nT,), shift indices)."""
    off = blk.shifts[0]
    k = len(sta_idx)
    vr = np.full(len(T0s), -np.inf)
    best: list[list[int] | None] = [None] * len(T0s)

    def descend(T0, seed):
        lo, hi = T0 - R - off, T0 + R - off
        assert lo >= 0 and hi < len(blk.shifts), "T0 +- r outside the block grid"
        allowed = list(range(lo, hi + 1))
        sh = [int(np.clip(x, lo, hi)) for x in seed]
        for _ in range(10):
            changed = False
            for j in range(k):
                grid = np.array([[*sh[:j], g, *sh[j + 1:]] for g in allowed])
                v, _, _ = blk.solve(sta_idx, grid)
                g = allowed[int(np.argmax(v))]
                if g != sh[j]:
                    sh[j] = g; changed = True
            if not changed:
                break
        return float(blk.solve(sta_idx, np.array([sh]))[0][0]), sh

    for order in (range(len(T0s)), range(len(T0s) - 1, -1, -1)):
        prev = None
        for j in order:
            seeds = [[T0s[j] - off] * k]
            if prev is not None:
                seeds.append(prev)
            if best[j] is not None:
                seeds.append(best[j])
            for sd in seeds:
                v, sh = descend(T0s[j], sd)
                if v > vr[j]:
                    vr[j], best[j] = v, sh
            prev = best[j]
    return vr, best


def pick_depth(profile: list[dict], rule: str | None = None) -> tuple[float, str]:
    """depthRule maxdc: the highest %DC among depths within depthVRTolerance VR
    points of the VR maximum (plateau); maxvr: mttime's argmax VR;
    maxvr_guarded: depth_rules.pick_depth (maximum VR, isolated-spike guard)."""
    rule = rule or P.invert.depthRule
    best_vr = max(r["vr"] for r in profile)
    if rule == "maxvr_guarded":
        pk = depth_rules.pick_depth(profile)
        return pk["depth_km"], pk["rule"]
    if rule == "maxvr":
        z = max(profile, key=lambda r: r["vr"])["depth_km"]
        return z, "maximum VR"
    plateau = [r for r in profile if r["vr"] >= best_vr - P.invert.depthVRTolerance]
    z = max(plateau, key=lambda r: (r["pdc"], r["vr"]))["depth_km"]
    return z, (f"maximum %DC among depths within {P.invert.depthVRTolerance:g} VR points of the "
               f"VR maximum ({best_vr:.1f})")


def select(event: Event, pool: list[dict], depths: list[float], band_dir: Path, green_dir: Path):
    """Returns (inversion, used, rejected, info). Raises NoCoherentSolution."""
    from mttime import Configure, Inversion

    rows = [dict(r) for r in pool]
    n = len(rows)
    floor = P.invert.stationVRFloor
    min_n = max(P.invert.minStations, P.invert.sweepMinStations)
    if n < min_n:
        raise NoCoherentSolution("sweep", f"only {n} usable stations (minimum {min_n})", [])
    shifts = _shift_grid()
    sec = np.array([r["sector"] for r in rows])
    onehot = np.eye(P.station.sectors, dtype=int)[sec]

    cwd = os.getcwd(); os.chdir(band_dir)
    try:
        cfg = Configure(path_to_file=str(write_mtinv(event, rows, depths, band_dir, green_dir, correlate=True)))
        inv = Inversion(config=cfg)
        inv._load_data()
        inv.config.station_table.insert(loc=6 + inv.config.ncomp, column="weights", value=None)

        masks = np.array(list(itertools.product([False, True], repeat=n)), dtype=bool)
        masks = masks[masks.sum(1) >= min_n]
        nsec = (masks.astype(int) @ onehot > 0).sum(1)
        min_sec = P.invert.sweepMinSectors
        if (nsec >= min_sec).sum() == 0:                 # one-sided (offshore) pool
            min_sec = max(2, int(nsec.max()))
            print(f"sweep: pool spans {nsec.max()} sectors, minimum sectors relaxed to {min_sec}")

        # ---- stage A: every set at every depth with mttime's shifts -------------
        blocks: dict[float, _Blocks] = {}
        stage_a: dict[float, list[tuple[float, np.ndarray]]] = {}
        best_a = -np.inf
        for depth in depths:
            blk = _Blocks(inv, depth, shifts)
            blocks[depth] = blk
            B = blk.at_auto()
            vr = np.empty(len(masks)); minown = np.empty(len(masks))
            for i0 in range(0, len(masks), 200_000):
                Mc = masks[i0:i0 + 200_000]
                _, v, o = subsets.solve_many(B, Mc)
                vr[i0:i0 + len(Mc)] = v
                minown[i0:i0 + len(Mc)] = np.nanmin(np.where(Mc, o, np.inf), axis=1)
            ok = (minown >= floor) & (nsec >= min_sec) & np.isfinite(vr)
            top = np.flatnonzero(ok)[np.argsort(-vr[ok])[:P.invert.sweepTopSets]]
            stage_a[depth] = [(float(vr[j]), masks[j]) for j in top]
            if len(top):
                best_a = max(best_a, float(vr[top[0]]))
            print(f"  sweep z {depth:5.1f}: {int(ok.sum())} sets pass, best VR "
                  f"{vr[top[0]] if len(top) else float('nan'):5.1f}")
        if not np.isfinite(best_a):
            raise NoCoherentSolution("sweep", f"no station set passes own VR >= {floor:g} with "
                                     f">= {min_sec} sectors at any depth", [])

        # ---- stage B: refine shifts of the top sets near the best depths -------
        cands = []
        for depth in depths:
            if not stage_a[depth] or stage_a[depth][0][0] < best_a - 10.0:
                continue
            blk = blocks[depth]
            for vr0, mask in stage_a[depth]:
                idx = [int(i) for i in np.flatnonzero(mask)]
                s7 = int(round(P.invert.sweepShiftMaxS / config.DT))      # v7 grid
                sh0 = [shifts.index(int(np.clip(blk.auto[i], -s7, s7))) for i in idx]
                sh, vr, own, a = _refine(blk, idx, sh0, floor)
                cands.append(dict(depth=depth, idx=idx, sh=sh, vr=vr, nsec=int((onehot[idx].sum(0) > 0).sum()),
                                  n=len(idx), own=own))
        vr_max = max(c["vr"] for c in cands)
        near = [c for c in cands if c["vr"] >= vr_max - P.invert.sweepVRTolerance]
        near.sort(key=lambda c: (c["nsec"], c["n"], c["vr"]), reverse=True)

        # ---- the chosen set over EVERY depth (fixed shifts) + depth rule ------
        chosen = None
        for c in near[:5]:
            profile = []
            for depth in depths:
                blk = blocks[depth]
                vr, own, a = blk.solve(c["idx"], np.array([c["sh"]]))
                pdc, mw, fps = _tensor(inv, a[0], depth)
                profile.append(dict(depth_km=depth, vr=float(vr[0]), pdc=pdc, mw=mw))
            # v8 (common): the SET is chosen exactly as v7 did, on the frozen-
            # shift curve with the v7 depth rule; depths are re-picked below
            z, rule = pick_depth(profile, "maxdc" if _common() else None)
            dc_at_z = next(r["pdc"] for r in profile if r["depth_km"] == z)
            if chosen is None:
                chosen = (c, profile, z, rule)
            if dc_at_z >= P.invert.dcMinPublish:
                chosen = (c, profile, z, rule)
                break
        c, profile, z_pref, rule = chosen
        used = [rows[i] for i in c["idx"]]
        shift_s = {station_id(rows[i]): shifts[g] * config.DT for i, g in zip(c["idx"], c["sh"])}
        print(f"sweep: chosen {len(used)} stations / {c['nsec']} sectors at {c['depth']:g} km "
              f"(VR {c['vr']:.1f} of max {vr_max:.1f}); v7 depth {z_pref:g} km by {rule}")
        print("  shifts: " + " ".join(f"{k.split('.')[1]}{v:+.0f}" for k, v in shift_s.items()))

        v8 = None
        sh_by_depth = {d: list(c["sh"]) for d in depths}
        if _common():
            v8, sh_by_depth, profile = _depth_v8(inv, blocks, depths, c["idx"], rows, shifts)
            z_pref, rule = v8["pick"]["depth_km"], v8["pick"]["rule"]
            shift_s = {station_id(rows[i]): shifts[g] * config.DT
                       for i, g in zip(c["idx"], sh_by_depth[z_pref])}
            print(f"sweep v8: depth {z_pref:g} km by {rule}; {v8['statement']}")
            print("  shifts at that depth: " + " ".join(f"{k.split('.')[1]}{v:+.0f}" for k, v in shift_s.items()))

        # ---- the real mttime run of the chosen set, every depth ---------------
        if v8 is None:                                       # v7: shifts fixed over depth
            inv_final = run_inversion(write_mtinv(event, used, depths, band_dir, green_dir,
                                                  correlate=False, shifts=shift_s))
        else:                                                # v8: each depth its own shifts
            tensors = []
            for depth in depths:
                sd = {station_id(rows[i]): shifts[g] * config.DT
                      for i, g in zip(c["idx"], sh_by_depth[depth])}
                inv_d = run_inversion(write_mtinv(event, used, [depth], band_dir, green_dir,
                                                  correlate=False, shifts=sd))
                mt = inv_d.moment_tensors[0]
                want = next(r["vr"] for r in profile if r["depth_km"] == depth)
                if abs(float(mt.total_VR) - want) > 0.5:
                    raise RuntimeError(f"mttime VR {mt.total_VR:.2f} at {depth:g} km does not reproduce "
                                       f"the block solve {want:.2f}")
                tensors.append(mt)
            inv_final = inv_d
            inv_final.moment_tensors = tensors
            write_mtinv(event, used, [z_pref], band_dir, green_dir, correlate=False, shifts=shift_s)
        zs = [float(m.depth) for m in inv_final.moment_tensors]
        inv_final.preferred_tensor_id = zs.index(z_pref)
    finally:
        os.chdir(cwd)

    pref = inv_final.moment_tensors[inv_final.preferred_tensor_id]
    reads = station_reads(pref, used)
    for r in used:
        own, shift = reads[station_id(r)]
        r["station_vr"], r["zcor_s"] = round(own, 1), round(shift, 1)
    chosen_ids = {station_id(r) for r in used}
    # own VR of each unused station under the chosen solution at the preferred depth
    blk = blocks[z_pref]
    sh_pref = sh_by_depth[z_pref]
    i0, i1 = _v7_index_range(shifts)
    if v8 is not None:                       # the T0 +- r window at that depth
        T0i = int(round(v8["t0"]["T0_s"] / config.DT)) - shifts[0]
        R = int(round(P.invert.sweepResidualMaxS / config.DT))
        i0, i1 = T0i - R, T0i + R
    rejected = []
    for i, r in enumerate(rows):
        if station_id(r) in chosen_ids:
            continue
        best_own = -np.inf
        for g in range(i0, i1 + 1):
            grid = np.array([[*sh_pref, g]])
            _, own, _ = blk.solve(c["idx"] + [i], grid)
            best_own = max(best_own, float(own[0, -1]))
        rejected.append({**r, "station": station_id(r),
                         "reason": f"sweep: not in the best set (own VR {best_own:.0f} at best shift, "
                                   f"{z_pref:g} km)"})
    info = {
        "method": "sweep v7: every station set x shift grid; set chosen within "
                  f"{P.invert.sweepVRTolerance:g} VR of the maximum by sectors > stations > VR; "
                  "depth = " + rule,
        "chosen_at_depth_km": c["depth"], "set_vr_at_choice": round(c["vr"], 1),
        "vr_max_any_set": round(vr_max, 1), "n_candidate_sets": len(cands),
        "shifts_s": shift_s, "preferred_depth_km": z_pref, "depth_rule": rule,
        "profile": [{k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()} for r in profile],
    }
    if v8 is not None:
        info["method"] = ("sweep v8: station set chosen as v7; shifts re-fitted at every depth as T0 "
                          f"(+-{P.invert.sweepT0MaxS:g} s) + per-station r (+-{P.invert.sweepResidualMaxS:g} s); "
                          "depth = " + rule)
        info["shifts_by_depth_s"] = {f"{d:g}": {station_id(rows[i]): shifts[g] * config.DT
                                                for i, g in zip(c["idx"], sh_by_depth[d])} for d in depths}
        info["depth_v8"] = v8
    return inv_final, used, rejected, info


def _depth_v8(inv, blocks, depths, idx, rows, shifts):
    """Selection v8 for the chosen set: per-depth T0 + r shifts, then the
    depth_rules (pick, range, class, mechanism stability, T0 flags)."""
    R = int(round(P.invert.sweepResidualMaxS / config.DT))
    tmax = int(round(P.invert.sweepT0MaxS / config.DT))
    T0s = list(range(-tmax, tmax + 1))
    n_tr = len(P.invert.components) * len(idx)
    fmax = {r["filter_hz"][1] for r in rows}
    assert len(fmax) == 1, f"pool rows disagree on the filter band: {fmax}"
    tmin_s = 1.0 / fmax.pop()
    profile, sh_by_depth = [], {}
    for depth in depths:
        blk = blocks[depth]
        vr_t0, sh_t0 = _common_scan(blk, idx, T0s, R)
        fl = depth_rules.t0_flags(np.array(T0s) * config.DT, np.where(np.isfinite(vr_t0), vr_t0, np.nan),
                                  n_tr, tmin_s)
        j = T0s.index(int(round(fl["T0_s"] / config.DT)))
        sh = sh_t0[j]
        vr, own, a = blk.solve(idx, np.array([sh]))
        pdc, mw, fps = _tensor(inv, a[0], depth)
        sh_by_depth[depth] = [int(g) for g in sh]
        profile.append(dict(depth_km=depth, vr=float(vr[0]), pdc=pdc, mw=mw,
                            plane1=dict(zip(("strike", "dip", "rake"), [float(x) for x in fps[0]])),
                            T0_s=fl["T0_s"], t0_flags=fl["flags"], min_own_vr=float(own[0].min()),
                            vr_T0=[None if not np.isfinite(x) else round(float(x), 1) for x in vr_t0]))
        print(f"  v8 z {depth:5.1f}: VR {vr[0]:5.1f} DC {pdc:3.0f} T0 {fl['T0_s']:+4.0f} s "
              f"{','.join(fl['flags'])}")
    pick = depth_rules.pick_depth(profile)
    rng = depth_rules.depth_range(profile, n_tr)
    mech = depth_rules.mechanism_stability(profile, pick["depth_km"], rng["depths_in_range_km"])
    zp = pick["depth_km"]
    prow = next(r for r in profile if r["depth_km"] == zp)
    t0 = {"T0_s": prow["T0_s"], "flags": prow["t0_flags"], "T0_grid_s": [t * config.DT for t in T0s],
          "vr_T0": prow["vr_T0"], "shortest_period_s": tmin_s}
    out = {"pick": pick, "range": rng, "mechanism": mech, "t0": t0,
           "T0_by_depth_s": {f"{r['depth_km']:g}": r["T0_s"] for r in profile}}
    out["statement"] = depth_rules.statement(out)
    prof = [{k: v for k, v in r.items() if k != "vr_T0"} for r in profile]
    return out, sh_by_depth, prof
