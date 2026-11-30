"""Task 5 — publishing: email the solution (figures attached) to the
distribution list. The SMTP library; publish_event.py is the CLI.

SMTP credentials come from the environment (GitHub Actions secrets in CI):
    SMTP_HOST, SMTP_PORT (587), SMTP_USER, SMTP_PASS, MAIL_FROM, MAIL_TO
MAIL_TO is ideally ONE address — a Google Group / list address — so no
subscriber addresses live in this public repo.

Bluesky/LinkedIn can be added later behind the same publish() interface.
"""

from __future__ import annotations

import os
import smtplib
from email.message import EmailMessage
from pathlib import Path

import config


def draft_text(solution: dict, forward: dict, passes: list[dict]) -> tuple[str, str]:
    """(subject, body) for one solution."""
    ev = solution["event"]
    pref = solution["preferred"]
    p1, p2 = pref["plane1"], pref["plane2"]

    subject = (
        f"[auto-MT NZ] Mw {pref['mw']:.1f} {ev['locality']} "
        f"({ev['public_id']}), depth {pref['depth_km']:g} km"
    )

    lines = [
        f"Automated regional moment tensor solution — PRELIMINARY",
        "",
        f"Event: {ev['public_id']}  {ev['origin_time']}",
        "Triggered from the GeoNet rapid earthquake solution; origin time, "
        "location, preliminary magnitude and initial depth are GeoNet's "
        "(geonet.org.nz).",
        f"Location: {ev['locality']} ({ev['latitude']:.3f}, {ev['longitude']:.3f})",
        f"GeoNet preliminary magnitude: M {ev['prelim_mag']:.1f}",
        "",
        f"Mw: {pref['mw']:.2f}",
        f"Centroid depth: {pref['depth_km']:g} km (GeoNet initial: {ev['depth_km']:g} km)",
        *([f"Depth constraint: {solution['depth_v8']['statement']}",
           "  (depth range = depths fitting as well as the best within a 95% F test, "
           "one datum per trace; mechanism stable = every depth in that range within "
           f"{solution['depth_v8']['mechanism']['threshold_deg']:g} deg of this mechanism)"]
          if solution.get("depth_v8") else []),
        f"Variance reduction: {pref['vr']:.0f}%  |  DC {pref['pdc']:.0f}% / CLVD {pref['pclvd']:.0f}%",
        f"Filter band: {1/solution['filter_band_hz'][1]:.0f}-"
        f"{1/solution['filter_band_hz'][0]:.0f} s  |  "
        f"Velocity model: {solution['provenance']['velocity_model']}",
        f"Nodal plane 1 (strike/dip/rake): {p1['strike']:.0f}/{p1['dip']:.0f}/{p1['rake']:.0f}",
        f"Nodal plane 2 (strike/dip/rake): {p2['strike']:.0f}/{p2['dip']:.0f}/{p2['rake']:.0f}",
        f"Stations used: {solution['quality']['n_stations_used']}  |  "
        f"Azimuthal gap: {solution['quality']['azimuthal_gap_deg']:.0f} deg  |  "
        f"Quality grade: {solution['quality'].get('grade', '?')}",
        "",
        (lambda jk: (
            f"Stability (leave-one-out jackknife, n={jk['n_subsets']}): "
            f"Mw +/-{jk['mw_std']}  |  DC {pref['pdc']:.0f} "
            f"+/-{jk['dc_std']}%  |  mechanism rotation <= "
            f"{jk['max_tensor_rotation_deg']} deg"
        ) if jk.get("n_subsets") else
            "Stability: jackknife skipped (fewer than 4 stations)"
        )(solution.get("jackknife", {})),
        "",
        "LIMITATIONS: deviatoric-only inversion (no isotropic component) - "
        "these mechanisms must not be interpreted in volcanic or geothermal "
        "settings, where real isotropic components are forced into DC/CLVD. "
        "Large misfit (low VR or grade C-D) indicates the automated result "
        "is unreliable and additional processing is required.",
        "",
    ]
    if forward["detectable"]:
        lines.append(
            f"Predicted peak surface displacement (Okada, both nodal planes): "
            f"{forward['peak_abs_m'] * 100:.1f} cm — potentially detectable "
            f"with InSAR."
        )
    else:
        lines.append(
            f"Predicted peak surface displacement {forward['peak_abs_m'] * 100:.2f} cm "
            f"— no detectable surface deformation expected."
        )
    alt = solution.get("forward_model_max_vr")
    if alt:
        lines.append(
            f"Depth trade-off: the preferred depth is "
            f"{solution['depth_pick_flags'].get('preferred_rule', 'the maximum %DC on the VR plateau')}; "
            f"at the maximum-VR depth ({alt['depth_km']:g} km, VR {alt['vr']:.0f}%, DC {alt['pdc']:.0f}%, "
            f"Mw {alt['mw']:.2f}) the predicted peak displacement is {alt['peak_abs_cm']:.2f} cm "
            f"(figure *_stations_displacement_field_maxVR.jpg)."
        )
    if passes:
        lines.append("")
        lines.append("NISAR passes over the epicentre (last = latest granule in NASA CMR):")
        for p in passes:
            missing = p.get("expected_not_in_cmr") or []
            lines.append(
                f"  track {p['track']:03d} {p['direction']}: last {p['last_utc']}, next ~{p['next_utc']}"
                + (f"; expected but not in CMR: {', '.join(missing)}" if missing else "")
            )
    else:
        lines.append("")
        lines.append("No NISAR coverage found at the epicentre yet.")

    prov = solution["provenance"]
    lines += [
        "",
        "--",
        f"Automated solution (mttime {prov['mttime_version']}, "
        f"model {prov['velocity_model']}, GF {prov['gf_version']}). "
        f"Not reviewed by a human.",
        "",
        "This workflow was compiled with Claude (Anthropic) assistance.",
        "Credits: inversion by mttime, A. Chiang, LLNL "
        "(github.com/LLNL/mttime); Green's functions by Computer Programs "
        "in Seismology, R. B. Herrmann "
        "(rbherrmann.github.io/ComputerProgramsSeismology); waveform "
        "processing with ObsPy (obspy.org); waveforms and metadata from "
        "GeoNet / Earth Sciences New Zealand (geonet.org.nz, CC BY 3.0 NZ); "
        "velocity models from Ristau (2008), SRL 79(3); deformation "
        "modelling after Okada (1992) via okada4py, R. Jolivet "
        "(github.com/jolivetr/okada4py); fault dimensions from Wells & "
        "Coppersmith (1994); active faults from the NZ Active Faults "
        "Database, GNS Science (data.gns.cri.nz/af); GNSS marks from "
        "GeoNet delta (github.com/GeoNet/delta); NISAR timing from NASA "
        "CMR (cmr.earthdata.nasa.gov); colour maps by F. Crameri "
        "(fabiocrameri.ch/colourmaps).",
        "",
        "Solutions archive: github.com/Dani-Lindsay/auto_tdmt_NZ",
    ]
    return subject, "\n".join(lines)


def send_email(subject: str, body: str, attachments: list[Path]) -> None:
    host = os.environ.get("SMTP_HOST")
    assert host, "SMTP_HOST not set — cannot send email"
    port = int(os.environ.get("SMTP_PORT", "587"))
    user = os.environ["SMTP_USER"]
    password = os.environ["SMTP_PASS"]
    mail_from = os.environ.get("MAIL_FROM", user)
    mail_to = os.environ["MAIL_TO"]

    msg = EmailMessage()
    msg["Subject"] = subject
    msg["From"] = mail_from
    msg["To"] = mail_to
    msg.set_content(body)
    for path in attachments:
        assert path.exists(), f"attachment missing: {path}"
        msg.add_attachment(
            path.read_bytes(), maintype="image", subtype="jpeg",
            filename=path.name,
        )

    with smtplib.SMTP(host, port, timeout=60) as s:
        s.starttls()
        s.login(user, password)
        s.send_message(msg)
    print(f"emailed '{subject}' to {mail_to} "
          f"({len(attachments)} attachments)")
