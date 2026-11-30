"""Selection v8 depth rules (depth_rules.py): spike guard, F-test range and
class, mechanism stability, cycle-skip flags, the statement line."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import depth_rules  # noqa: E402
from config import P  # noqa: E402


def _prof(vrs, z=None, planes=None):
    z = z or [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]
    planes = planes or [(30.0, 60.0, 90.0)] * len(z)
    return [dict(depth_km=d, vr=v, pdc=80.0, mw=4.5,
                 plane1=dict(strike=p[0], dip=p[1], rake=p[2])) for d, v, p in zip(z, vrs, planes)]


def test_f_tolerance_one_datum_per_trace():
    # 4 stations x 3 components = 12 traces, nu = 7, F95(1,7) = 5.59
    assert depth_rules.f_tolerance(77.0, 12) == pytest.approx(23 * 5.5914 / 7, rel=1e-3)
    # more traces -> tighter
    assert depth_rules.f_tolerance(77.0, 48) < depth_rules.f_tolerance(77.0, 12)
    with pytest.raises(AssertionError):
        depth_rules.f_tolerance(80.0, 5)


def test_pick_depth_is_max_vr_without_a_spike():
    pk = depth_rules.pick_depth(_prof([60, 62, 64, 66, 65, 63, 60]))
    assert pk["depth_km"] == 4.0 and not pk["spike"] and pk["rule"] == "maximum VR"


def test_isolated_spike_is_smoothed_away():
    # one depth at 70, neighbours smooth around 60 (D. Lindsay's example)
    pk = depth_rules.pick_depth(_prof([58, 59, 70, 60, 61, 62, 61]))
    assert pk["spike"] and pk["raw_max_depth_km"] == 3.0
    assert pk["depth_km"] != 3.0


def test_edge_spike_cannot_survive_the_median():
    pk = depth_rules.pick_depth(_prof([75, 60, 61, 62, 61, 60, 59]))
    assert pk["spike"] and pk["depth_km"] != 1.0


def test_depth_range_and_class(monkeypatch):
    monkeypatch.setattr(P.invert, "depthClassKm", [10.0, 25.0])
    # many traces (16 stations = 48): tolerance small -> narrow range
    r = depth_rules.depth_range(_prof([60, 70, 85, 90, 86, 70, 50]), 48)
    assert r["range_km"] == [4.0, 4.0] or r["range_km"][1] - r["range_km"][0] <= 2
    assert r["class"] == "resolved"
    # flat curve, few traces -> everything inside, but only 7 km wide here
    z = [1.0, 5.0, 10.0, 20.0, 30.0, 40.0, 58.0]
    r = depth_rules.depth_range(_prof([40, 42, 44, 45, 44, 43, 42], z), 12)
    assert r["range_km"] == [1.0, 58.0] and r["class"] == "unresolved"


def test_mechanism_stability_separates_from_depth():
    planes = [(30.0, 60.0, 90.0)] * 6 + [(120.0, 80.0, 0.0)]
    prof = _prof([60, 62, 64, 66, 65, 63, 60], planes=planes)
    m = depth_rules.mechanism_stability(prof, 4.0, [3.0, 4.0, 5.0])
    assert m["stable"] and m["max_rotation_deg"] < 1
    m = depth_rules.mechanism_stability(prof, 4.0, [3.0, 4.0, 5.0, 6.0, 8.0])
    assert not m["stable"] and m["max_rotation_deg"] > P.invert.mechStableDeg


def test_t0_flags_clean_peak_unbounded_and_cycle_skip():
    T0 = np.arange(-20, 21)
    # 2026p660160-like: one peak at 0..+6, the next lobe one period away is far lower
    v = np.where(np.abs(T0 - 3) <= 3, 89.0, 30.0); v[(T0 >= -9) & (T0 <= -6)] = 34.5
    f = depth_rules.t0_flags(T0, v, 18, 10.0)
    assert f["flags"] == [] and abs(f["T0_s"]) <= 6
    # 2026p875121-like: VR still rising at +20
    v = np.clip(T0 * 2.5 + 10, 0, None).astype(float)
    f = depth_rules.t0_flags(T0, v, 12, 10.0)
    assert "unbounded" in f["flags"] and "beyond_cap" in f["flags"]
    # two equal lobes one period (10 s) apart -> ambiguous
    v = 30 + 50 * np.exp(-((T0 - 2) / 2.0) ** 2) + 48 * np.exp(-((T0 + 10) / 2.0) ** 2)
    f = depth_rules.t0_flags(T0, v, 18, 10.0)
    assert "ambiguous" in f["flags"] and f["T0_s"] == 2.0


def test_statement_reads_for_people():
    info = {"range": {"range_km": [6.0, 9.0], "class": "resolved"},
            "mechanism": {"stable": True, "max_rotation_deg": 5.0},
            "t0": {"T0_s": 0.0, "flags": []}}
    assert depth_rules.statement(info) == "Mechanism stable, depth 6-9 km (resolved)"
    info["mechanism"] = {"stable": False, "max_rotation_deg": 64.0}
    info["t0"] = {"T0_s": 13.0, "flags": ["unbounded", "beyond_cap"]}
    s = depth_rules.statement(info)
    assert s.startswith("Mechanism unstable, depth 6-9 km") and "64 deg" in s and "+13 s" in s
