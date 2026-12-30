#!/usr/bin/env python3
"""Executable Heavy-CLI skill for pure-CPU MD trajectory persistence & offline Mol* 5.13.0 viewer."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

_PARENTS = Path(__file__).resolve().parents
for _cand in (
    (_PARENTS[4] / "src") if len(_PARENTS) > 4 else None,
    _PARENTS[6] if (len(_PARENTS) > 6 and _PARENTS[4].name == "assets" and _PARENTS[5].name == "peppilot") else None,
):
    if _cand is not None and (_cand / "peppilot").is_dir() and str(_cand) not in sys.path:
        sys.path.insert(0, str(_cand))
        break


def _run_persistence(p: dict[str, Any]) -> dict[str, Any]:
    from peppilot.engines.md_trajectory_viewer import analyze_trajectory_persistence

    return analyze_trajectory_persistence(
        p["topology_pdb"], p.get("trajectory_dcd"), peptide_chains=p["peptide_chains"],
        receptor_chains=p.get("receptor_chains"), stride=p.get("stride", 1),
        max_frames=p.get("max_frames", 0), times_ns=p.get("times_ns"),
        temperatures_k=p.get("temperatures_k"),
        potential_energies_kj_mol=p.get("potential_energies_kj_mol"),
        contact_cutoff_angstrom=p.get("contact_cutoff_angstrom", 4.5),
        clash_cutoff_angstrom=p.get("clash_cutoff_angstrom", 2.0),
    )


def _run_viewer(p: dict[str, Any]) -> dict[str, Any]:
    from peppilot.engines.md_trajectory_viewer import export_molstar_html

    return export_molstar_html(
        p.get("topology_pdb") or p["structure_pdb"], trajectory_dcd=p.get("trajectory_dcd"),
        output_html=p.get("output_html"), stage=p.get("stage", "auto"),
        strip_water=p.get("strip_water"), strip_ions=p.get("strip_ions"),
        max_frames=p.get("viewer_max_frames", p.get("max_frames", 250)),
        max_bytes=p.get("max_bytes", 8_000_000), title=p.get("title"),
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="PepPilot MD Trajectory Persistence & Mol* 5.13.0 Viewer Skill")
    ap.add_argument("--describe", action="store_true", help="Print JSON capability descriptor and exit")
    ap.add_argument("--input", default=None, help="Path to JSON input payload (defaults to stdin)")
    args = ap.parse_args()
    if args.describe:
        print(json.dumps({
            "skill": "md-trajectory-persistence-viewer", "version": "1.0.0", "backend": "local_cpu",
            "actions": ["persistence", "molstar_html", "analyze_and_view"],
            "inputs": [
                "action", "topology_pdb", "trajectory_dcd", "peptide_chains", "receptor_chains",
                "stride", "max_frames", "max_bytes", "times_ns", "temperatures_k",
                "potential_energies_kj_mol", "output_html", "stage", "strip_water", "strip_ions", "title",
            ],
        }, ensure_ascii=False))
        return

    payload = json.loads(Path(args.input).read_text(encoding="utf-8") if args.input else (sys.stdin.read() or "{}"))
    action = str(payload.get("action", "analyze_and_view")).strip().lower()
    if action == "persistence":
        out = _run_persistence(payload)
    elif action == "molstar_html":
        out = _run_viewer(payload)
    elif action == "analyze_and_view":
        out = {"ok": True, "action": "analyze_and_view", "persistence": _run_persistence(payload), "viewer": _run_viewer(payload)}
    else:
        raise ValueError(f"unsupported_action: {action!r}")
    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
