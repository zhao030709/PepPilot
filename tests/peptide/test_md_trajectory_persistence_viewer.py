"""Tests for pure-CPU MD trajectory persistence kernel, Mol* 5.13.0 viewer & Tier-1 skill."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pytest

from peppilot.engines.md_trajectory_viewer import (
    DATA_PRIVACY_WARNING,
    MOLSTAR_CDN_CSS_URL,
    MOLSTAR_CDN_JS_URL,
    MOLSTAR_CSS_SRI,
    MOLSTAR_JS_SRI,
    MOLSTAR_VERSION,
    analyze_trajectory_persistence,
    build_filtered_pdb,
    compute_md_persistence_metrics,
    export_molstar_html,
    filter_solute_atoms,
    kabsch_align_and_rmsd,
    parse_multimodel_pdb,
    parse_pdb_atoms,
    read_dcd_frames,
    write_minimal_dcd,
)
from peppilot.jobs.contracts import artifact_reference
from peppilot.validators.suite import md_stability_validator

REPO_ROOT = Path(__file__).resolve().parents[2]


def _pdb_line(
    rec: str, serial: int, atom: str, resname: str, chain: str, resseq: int | str,
    x: float, y: float, z: float, elem: str = "", icode: str = " ",
) -> str:
    res_col = f"{resname:<4}" if len(resname) == 4 else f"{resname:>3} "
    rseq_col = f"{resseq:4d}" if isinstance(resseq, int) else f"{resseq:>4}"
    name_col = f"{atom:<4}" if len(atom) == 4 else f" {atom:<3}"
    return f"{rec:<6}{serial:5d} {name_col} {res_col}{chain:1}{rseq_col}{icode:1}   {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2}"


def _sample_complex_pdb() -> str:
    return "\n".join([
        _pdb_line("ATOM  ", 1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _pdb_line("ATOM  ", 2, "CA", "ALA", "A", 1, 1.46, 0.0, 0.0, "C"),
        _pdb_line("ATOM  ", 3, "C", "ALA", "A", 1, 2.01, 1.42, 0.0, "C"),
        _pdb_line("ATOM  ", 4, "O", "ALA", "A", 1, 1.25, 2.39, 0.0, "O"),
        _pdb_line("ATOM  ", 5, "CB", "ALA", "A", 1, 1.95, -0.75, 1.24, "C"),
        _pdb_line("ATOM  ", 6, "N", "VAL", "A", 2, 3.33, 1.52, 0.0, "N"),
        _pdb_line("ATOM  ", 7, "CA", "VAL", "A", 2, 4.00, 2.81, 0.0, "C"),
        _pdb_line("ATOM  ", 8, "C", "VAL", "A", 2, 5.50, 2.65, 0.1, "C"),
        _pdb_line("ATOM  ", 9, "O", "VAL", "A", 2, 6.10, 1.60, 0.3, "O"),
        _pdb_line("ATOM  ", 10, "N", "GLY", "P", 1, 1.50, 0.40, 3.10, "N"),
        _pdb_line("ATOM  ", 11, "CA", "GLY", "P", 1, 2.60, 1.20, 3.30, "C"),
        _pdb_line("ATOM  ", 12, "C", "GLY", "P", 1, 3.85, 0.90, 3.20, "C"),
        _pdb_line("ATOM  ", 13, "O", "GLY", "P", 1, 4.30, 2.00, 3.15, "O"),
        _pdb_line("HETATM", 14, "O", "HOH", "W", 1, 12.0, 12.0, 12.0, "O"),
        _pdb_line("HETATM", 15, "NA", "NA", "I", 1, 15.0, 15.0, 15.0, "NA"),
        "CONECT   10   11\nEND",
    ]) + "\n"


def _minimal_env() -> dict[str, str]:
    env = {"PYTHONPATH": str(REPO_ROOT / "src")}
    for key in ("SYSTEMROOT", "WINDIR", "PATH", "PATHEXT", "TEMP", "TMP"):
        if key in os.environ:
            env[key] = os.environ[key]
    return env


def test_kabsch_reflection_safety_and_receptor_aligned_ligand_rmsd() -> None:
    ref = np.array([[0.0, 0.0, 0.0], [1.5, 0.2, 0.0], [0.3, 1.8, 0.4], [0.4, 0.2, 2.1]])
    th = math.radians(57.0)
    rot_z = np.array([[math.cos(th), -math.sin(th), 0.0], [math.sin(th), math.cos(th), 0.0], [0.0, 0.0, 1.0]])
    shift = np.array([4.2, -3.1, 7.5])
    mob = ref @ rot_z.T + shift
    assert kabsch_align_and_rmsd(mob, ref) < 1e-12

    reflected = ref.copy()
    reflected[:, 2] *= -1.0
    assert kabsch_align_and_rmsd(reflected, ref) > 0.5  # det(R)=+1 prevents reflection collapse

    lig_ref = np.array([[1.0, 1.0, 3.0], [2.0, 1.2, 3.1]])
    lig_shifted = (lig_ref + np.array([0.0, 0.0, 2.5])) @ rot_z.T + shift
    assert math.isclose(kabsch_align_and_rmsd(mob, ref, eval_mobile=lig_shifted, eval_reference=lig_ref), 2.5, abs_tol=1e-10)
    with pytest.raises(ValueError, match="eval_mobile and eval_reference"):
        kabsch_align_and_rmsd(mob, ref, eval_mobile=lig_ref)


def test_p1_no_synthetic_observables_and_md_stability_validator_gating(tmp_path: Path) -> None:
    pdb = _sample_complex_pdb()
    atoms = parse_pdb_atoms(pdb)
    base = np.array([(a["x"], a["y"], a["z"]) for a in atoms], dtype=np.float64)
    n_frames = 5
    bound_1 = [base.copy() for _ in range(n_frames)]
    bound_2 = [base.copy() for _ in range(n_frames)]
    for t in range(1, n_frames):
        bound_1[t][9:13, 0] += 0.04 * t
        bound_2[t][9:13, 1] += 0.05 * t

    # 1. Omitting measured observables MUST NOT fabricate 1 ns / 300 K / 0.0 kJ/mol.
    unm1 = compute_md_persistence_metrics(pdb, bound_1, peptide_chains=["P"])
    unm2 = compute_md_persistence_metrics(pdb, bound_2, peptide_chains=["P"])
    assert unm1["scope"] == "md_pose_and_contact_persistence_only_not_experimental_affinity"
    assert unm1["validator_eligible"] is False
    assert unm1["validator_ineligibility_reason"] == "missing_measured_thermodynamic_or_timing_observables"
    assert unm1["missing_measured_observables"] == ["times_ns", "temperatures_k", "potential_energies_kj_mol"]
    assert "segments" not in unm1 and "frames" not in unm1 and len(unm1["pose_frames"]) == n_frames
    assert all(not ({"time_ns", "temperature_k", "potential_energy_kj_mol"} & pf.keys()) for pf in unm1["pose_frames"])

    ident = {"suite": "p1-gating"}
    (tmp_path / "unm1.json").write_text(json.dumps(unm1), encoding="utf-8")
    (tmp_path / "unm2.json").write_text(json.dumps(unm2), encoding="utf-8")
    unm_refs = [artifact_reference(tmp_path, n, job_id="j1", identity=ident) for n in ("unm1.json", "unm2.json")]
    v_unm = md_stability_validator({
        "min_passing_replicas": 2,
        "candidates": {"unmeasured": {"replica_summaries": ["unm1.json", "unm2.json"]}},
    })(tmp_path, unm_refs, ident)
    assert v_unm["passed_candidates"] == [] and len(v_unm["failed_candidates"]) == 1

    # 2. Partial measured observables remain ineligible while still validating provided series.
    partial = compute_md_persistence_metrics(pdb, bound_1, peptide_chains=["P"], times_ns=[0.0, 0.5, 1.0, 1.5, 2.0])
    assert partial["validator_eligible"] is False and "segments" not in partial
    assert partial["missing_measured_observables"] == ["temperatures_k", "potential_energies_kj_mol"]
    with pytest.raises(ValueError, match="times_ns_length_mismatch"):
        compute_md_persistence_metrics(pdb, bound_1, peptide_chains=["P"], times_ns=[0.0, 1.0])

    # 3. Supplying all 3 measured series unlocks segments -> PASSES bound, FAILS dissociating.
    times = [0.0, 0.5, 1.0, 1.5, 2.0]
    m1 = compute_md_persistence_metrics(
        pdb, bound_1, peptide_chains=["P"], times_ns=times,
        temperatures_k=[300.0, 300.2, 299.8, 300.1, 300.0],
        potential_energies_kj_mol=[-5000.0, -5010.0, -4995.0, -5005.0, -5002.0],
    )
    m2 = compute_md_persistence_metrics(
        pdb, bound_2, peptide_chains=["P"], times_ns=times,
        temperatures_k=[299.9, 300.3, 300.1, 299.7, 300.2],
        potential_energies_kj_mol=[-5012.0, -5008.0, -5015.0, -5004.0, -5009.0],
    )
    assert m1["validator_eligible"] is True and m1["validator_ineligibility_reason"] is None
    assert len(m1["segments"]) == n_frames and m1["late_native_contact_persistence"] == pytest.approx(1.0)

    dissoc_1, dissoc_2 = [base.copy() for _ in range(n_frames)], [base.copy() for _ in range(n_frames)]
    for t in range(1, n_frames):
        dissoc_1[t][9:13, 2] += 3.5 * t
        dissoc_2[t][9:13, 2] += 3.8 * t
    d1 = compute_md_persistence_metrics(pdb, dissoc_1, peptide_chains=["P"], times_ns=times, temperatures_k=[300.0] * n_frames, potential_energies_kj_mol=[-4900.0] * n_frames)
    d2 = compute_md_persistence_metrics(pdb, dissoc_2, peptide_chains=["P"], times_ns=times, temperatures_k=[300.2] * n_frames, potential_energies_kj_mol=[-4910.0] * n_frames)
    assert d1["late_ligand_pose_rmsd_angstrom"] > 8.0 and d1["late_native_contact_persistence"] < 0.5

    for fn, obj in (("b1.json", m1), ("b2.json", m2), ("d1.json", d1), ("d2.json", d2)):
        (tmp_path / fn).write_text(json.dumps(obj), encoding="utf-8")
    refs = [artifact_reference(tmp_path, fn, job_id="j2", identity=ident) for fn in ("b1.json", "b2.json", "d1.json", "d2.json")]
    verdict = md_stability_validator({
        "min_passing_replicas": 2, "min_duration_ns": 1.5,
        "candidates": {"bound": {"replica_summaries": ["b1.json", "b2.json"]}, "dissociating": {"replica_summaries": ["d1.json", "d2.json"]}},
    })(tmp_path, refs, ident)
    assert verdict["passed_candidates"] == ["bound"]
    assert [f["candidate_id"] for f in verdict["failed_candidates"]] == ["dissociating"]

    # 4. Ragged trajectory rejected; NumPy 1D series accepted; severe clash detected.
    np_res = compute_md_persistence_metrics(
        pdb, bound_1, peptide_chains=["P"],
        times_ns=np.linspace(0.0, 2.0, n_frames),
        temperatures_k=np.array([300.0, 300.1, 299.9, 300.2, 300.0], dtype=np.float32),
        potential_energies_kj_mol=[np.int64(-5000 - i) for i in range(n_frames)],
    )
    assert np_res["validator_eligible"] is True and len(np_res["segments"]) == n_frames
    with pytest.raises(ValueError, match="must be 1D"):
        compute_md_persistence_metrics(pdb, bound_1, peptide_chains=["P"], times_ns=np.zeros((n_frames, 1)))
    with pytest.raises(ValueError, match="must be finite"):
        compute_md_persistence_metrics(pdb, bound_1, peptide_chains=["P"], times_ns=np.array([True] * n_frames))
    with pytest.raises(ValueError, match="invalid_trajectory_shape:"):
        compute_md_persistence_metrics(pdb, [base, base[:3]], peptide_chains=["P"])
    clash = base.copy()
    clash[9] = clash[0] + np.array([0.5, 0.0, 0.0])
    clash_res = compute_md_persistence_metrics(pdb, [base, clash], peptide_chains=["P"])
    assert clash_res["clash_frame_fraction"] == pytest.approx(0.5) and clash_res["min_interchain_dist_overall_angstrom"] < 1.0


def test_pdb_parser_hardened_edge_cases_and_icode_contacts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pdb_text = "\n".join([
        _pdb_line("ATOM  ", 30001, "O", "HOH", "W", "A000", 1.0, 2.0, 3.0, "O"),
        _pdb_line("ATOM  ", 30002, "OH2", "TIP3", "W", "A001", 4.0, 2.0, 3.0, "O"),
        _pdb_line("HETATM", 3, "HG", "DCY", "P", 1, 0.0, 0.0, 0.0, ""),
        _pdb_line("HETATM", 4, "HO", "DSE", "P", 2, 1.0, 0.0, 0.0, ""),
        _pdb_line("HETATM", 5, "HG", "HG", "M", 1, 8.0, 0.0, 0.0, ""),
        _pdb_line("HETATM", 6, "C1", "CL", "L", 1, 5.0, 0.0, 0.0, "C"),
        _pdb_line("HETATM", 7, "O1", "CL", "L", 1, 6.4, 0.0, 0.0, "O"),
        _pdb_line("HETATM", 8, "CL", "CL", "I", 2, 9.0, 0.0, 0.0, "CL"),
        "CONECT    6    7\nEND",
    ]) + "\n"
    atoms = parse_pdb_atoms(pdb_text)
    assert atoms[0]["resseq"] == 10_000 and atoms[0]["is_water"] is True
    assert atoms[1]["resseq"] == 10_001 and atoms[1]["resname"] == "TIP3" and atoms[1]["is_water"] is True
    assert atoms[2]["is_hydrogen"] is True and atoms[2]["element"] == "H"
    assert atoms[3]["is_hydrogen"] is True and atoms[3]["element"] == "H"
    assert atoms[4]["is_hydrogen"] is False and atoms[4]["element"] == "HG"
    assert atoms[5]["is_ion"] is False and atoms[6]["is_ion"] is False and atoms[7]["is_ion"] is True

    parsed = parse_multimodel_pdb(pdb_text)
    kept = filter_solute_atoms(parsed["atoms"], strip_water=True, strip_ions=True)
    assert kept == [2, 3, 5, 6] and "CONECT    3    4\n" in build_filtered_pdb(parsed, kept)

    header_pdb = tmp_path / "HEADER_1.pdb"
    header_pdb.write_text(_pdb_line("ATOM  ", 1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N") + "\nEND\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    assert len(parse_pdb_atoms("HEADER_1.pdb")) == 1 and parse_multimodel_pdb("HEADER_1.pdb")["n_atoms"] == 1

    icode_pdb = "\n".join([
        _pdb_line("ATOM  ", 1, "N", "ALA", "A", 100, 0.0, 0.0, 0.0, "N", "A"),
        _pdb_line("ATOM  ", 2, "CA", "ALA", "A", 100, 1.5, 0.0, 0.0, "C", "A"),
        _pdb_line("ATOM  ", 3, "C", "ALA", "A", 100, 2.5, 1.0, 0.0, "C", "B"),
        _pdb_line("ATOM  ", 4, "O", "ALA", "A", 100, 2.5, 2.2, 0.0, "O", "B"),
        _pdb_line("ATOM  ", 5, "N", "GLY", "P", 1, 1.0, 0.5, 3.0, "N"),
        _pdb_line("ATOM  ", 6, "CA", "GLY", "P", 1, 2.0, 0.8, 3.0, "C"),
        "END",
    ]) + "\n"
    ic_base = np.array([(a["x"], a["y"], a["z"]) for a in parse_pdb_atoms(icode_pdb)], dtype=np.float64)
    ic_res = compute_md_persistence_metrics(icode_pdb, [ic_base, ic_base], peptide_chains=["P"])
    assert ic_res["native_contact_residue_count"] == 2
    assert {(r["resseq"], r["icode"]) for r in ic_res["native_contact_residues"]} == {(100, "A"), (100, "B")}

    # Truncated ATOM line raises pdb_invalid_coordinates; END & second MODEL (no ENDMDL) stop model 1
    with pytest.raises(ValueError, match="pdb_invalid_coordinates"):
        parse_pdb_atoms("ATOM      1  N   ALA A   1       0.000   0.000\nEND\n")
    a1 = _pdb_line("ATOM  ", 1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N")
    a2 = _pdb_line("ATOM  ", 2, "CA", "ALA", "A", 1, 1.5, 0.0, 0.0, "C")
    assert len(parse_pdb_atoms(f"{a1}\nEND\n{a2}\n")) == 1
    assert len(parse_pdb_atoms(f"MODEL        1\n{a1}\nMODEL        2\n{a2}\nEND\n")) == 1


@pytest.mark.parametrize("endian", ["<", ">"])
def test_dcd_roundtrip_and_analyze_trajectory_persistence(tmp_path: Path, endian: str) -> None:
    pdb_path = tmp_path / "complex.pdb"
    pdb_path.write_text(_sample_complex_pdb(), encoding="utf-8")
    atoms = parse_pdb_atoms(pdb_path)
    frames = [[(a["x"] + 0.05 * f, a["y"], a["z"]) for a in atoms] for f in range(6)]
    uc = (50.0, 52.0, 54.0, 90.0, 90.0, 90.0)
    dcd_path = write_minimal_dcd(tmp_path / f"traj_{'le' if endian == '<' else 'be'}.dcd", frames, unit_cell=uc, endian=endian)

    read_all = read_dcd_frames(dcd_path, expected_n_atoms=len(atoms))
    assert read_all["endian"] == endian and read_all["n_frames"] == 6 and read_all["has_unit_cell"] is True
    assert read_all["unit_cells"][0] == pytest.approx(uc, abs=1e-4)
    assert read_all["frames"][3][0] == pytest.approx(frames[3][0], abs=1e-4)
    assert read_dcd_frames(dcd_path, expected_n_atoms=len(atoms), stride=2, max_frames=2)["frame_indices"] == [0, 2]

    analyzed = analyze_trajectory_persistence(
        pdb_path, dcd_path, peptide_chains=["P"], stride=2,
        times_ns=[0.0, 1.0, 2.0], temperatures_k=[300.0, 300.1, 299.9],
        potential_energies_kj_mol=[-4000.0, -4005.0, -4002.0],
    )
    assert analyzed["trajectory_source"] == "dcd" and analyzed["frame_indices"] == [0, 2, 4]
    assert analyzed["validator_eligible"] is True and len(analyzed["segments"]) == 3
    with pytest.raises(ValueError, match="dcd_atom_count_mismatch"):
        read_dcd_frames(dcd_path, expected_n_atoms=len(atoms) + 1)

    mm_pdb = tmp_path / "ensemble.pdb"
    body = "\n".join(line for line in _sample_complex_pdb().splitlines() if line != "END")
    mm_pdb.write_text(f"MODEL        1\n{body}\nENDMDL\nMODEL        2\n{body}\nENDMDL\nEND\n", encoding="utf-8")
    mm_res = analyze_trajectory_persistence(mm_pdb, peptide_chains=["P"])
    assert mm_res["trajectory_source"] == "multimodel_pdb" and mm_res["frame_count"] == 2 and mm_res["validator_eligible"] is False


def test_molstar_html_export_modes_budget_xss_and_sri(tmp_path: Path) -> None:
    pdb_path = tmp_path / "complex.pdb"
    pdb_path.write_text(_sample_complex_pdb(), encoding="utf-8")
    atoms = parse_pdb_atoms(pdb_path)
    dcd_path = write_minimal_dcd(tmp_path / "prod.dcd", [[(a["x"] + 0.02 * f, a["y"], a["z"]) for a in atoms] for f in range(40)])

    single = export_molstar_html(pdb_path)
    assert single["stage"] == "prep" and single["displayed_atoms"] == len(atoms)
    assert single["molstar_version"] == MOLSTAR_VERSION and single["data_privacy_warning"] == DATA_PRIVACY_WARNING
    assert all(tok in single["html"] for tok in (MOLSTAR_CDN_JS_URL, MOLSTAR_JS_SRI, MOLSTAR_CDN_CSS_URL, MOLSTAR_CSS_SRI))

    out_html = tmp_path / "viewer.html"
    prod = export_molstar_html(pdb_path, trajectory_dcd=dcd_path, output_html=out_html)
    assert prod["stage"] == "prod" and prod["displayed_atoms"] == len(atoms) - 2 and prod["displayed_frames"] == 40
    raw = out_html.read_bytes()
    assert "html" not in prod and hashlib.sha256(raw).hexdigest() == prod["html_sha256"] and len(raw) == prod["html_bytes"]

    one_f = export_molstar_html(pdb_path, trajectory_dcd=dcd_path, max_frames=1)
    tight = one_f["html_bytes"] + 16 * prod["displayed_atoms"] * 4
    strided = export_molstar_html(pdb_path, trajectory_dcd=dcd_path, max_bytes=tight)
    assert strided["html_bytes"] <= tight and strided["stride"] > 1 and strided["displayed_frames"] < 40
    with pytest.raises(ValueError, match="molstar_byte_budget_exceeded"):
        export_molstar_html(pdb_path, trajectory_dcd=dcd_path, max_bytes=1024)
    with pytest.raises(ValueError, match="output_overwrites_input"):
        export_molstar_html(pdb_path, output_html=pdb_path)

    evil_pdb = "REMARK </script><img src=x onerror=alert(1)>\n" + _sample_complex_pdb()
    body = "\n".join(line for line in evil_pdb.splitlines() if line != "END")
    xss = export_molstar_html(f"MODEL        1\n{body}\nENDMDL\nMODEL        2\n{body}\nENDMDL\nEND\n", title="</title><script>alert(1)</script>")
    assert xss["displayed_frames"] == 2 and "&lt;/title&gt;&lt;script&gt;alert(1)&lt;/script&gt;" in xss["html"]
    blk = re.search(r'<script type="text/plain" id="peppilot-pdb">(.*?)</script>', xss["html"], re.S)
    assert blk is not None and "</script>" not in blk.group(1) and "\\u003c/script>" in blk.group(1)


def test_tier1_skill_cli_and_mirror_parity(tmp_path: Path) -> None:
    src_dir = REPO_ROOT / "skills" / "native" / "md-trajectory-persistence-viewer"
    pkg_dir = REPO_ROOT / "src" / "peppilot" / "assets" / "skills" / "native" / "md-trajectory-persistence-viewer"
    for rel in ("SKILL.md", "scripts/run.py"):
        assert (src_dir / rel).is_file() and (src_dir / rel).read_bytes() == (pkg_dir / rel).read_bytes()

    script, env = src_dir / "scripts" / "run.py", _minimal_env()
    assert subprocess.run([sys.executable, str(script), "--help"], capture_output=True, text=True, env=env, timeout=20).returncode == 0

    blocked_desc = f"""
import importlib.abc, runpy, sys
class _B(importlib.abc.MetaPathFinder):
    def find_spec(self, n, p, t=None):
        if n.split(".", 1)[0] in {{"rdkit", "numpy", "openmm", "mdtraj", "MDAnalysis"}}: raise ModuleNotFoundError(n)
sys.meta_path.insert(0, _B()); sys.argv = [{str(script)!r}, "--describe"]
runpy.run_path({str(script)!r}, run_name="__main__")
"""
    d_proc = subprocess.run([sys.executable, "-c", blocked_desc], capture_output=True, text=True, env=env, timeout=20)
    assert d_proc.returncode == 0, d_proc.stderr
    meta = json.loads(d_proc.stdout)
    assert meta["skill"] == "md-trajectory-persistence-viewer" and set(meta["actions"]) == {"persistence", "molstar_html", "analyze_and_view"}

    pdb_path = tmp_path / "cpx.pdb"
    pdb_path.write_text(_sample_complex_pdb(), encoding="utf-8")
    atoms = parse_pdb_atoms(pdb_path)
    dcd_path = write_minimal_dcd(tmp_path / "cpx.dcd", [[(a["x"] + 0.03 * f, a["y"], a["z"]) for a in atoms] for f in range(3)])
    out_html = tmp_path / "skill_viewer.html"
    payload = {
        "action": "analyze_and_view", "topology_pdb": str(pdb_path), "trajectory_dcd": str(dcd_path),
        "peptide_chains": ["P"], "times_ns": [0.0, 1.0, 2.0], "temperatures_k": [300.0, 300.1, 299.9],
        "potential_energies_kj_mol": [-4200.0, -4205.0, -4201.0], "output_html": str(out_html),
    }
    proc = subprocess.run([sys.executable, str(script)], input=json.dumps(payload), capture_output=True, text=True, env=env, timeout=30)
    assert proc.returncode == 0, proc.stderr
    out = json.loads(proc.stdout)
    assert out["ok"] is True and out["persistence"]["validator_eligible"] is True and len(out["persistence"]["segments"]) == 3
    assert out["viewer"]["ok"] is True and out_html.is_file()

    # Packaged assets mirror MUST run without PYTHONPATH set (wheel/assets bootstrap check)
    no_pypath_env = {k: v for k, v in env.items() if k != "PYTHONPATH"}
    pkg_script = pkg_dir / "scripts" / "run.py"
    pkg_proc = subprocess.run(
        [sys.executable, str(pkg_script)],
        input=json.dumps({"action": "persistence", "topology_pdb": str(pdb_path), "trajectory_dcd": str(dcd_path), "peptide_chains": ["P"]}),
        capture_output=True, text=True, env=no_pypath_env, timeout=30,
    )
    assert pkg_proc.returncode == 0, pkg_proc.stderr
    pkg_out = json.loads(pkg_proc.stdout)
    assert pkg_out["ok"] is True and pkg_out["validator_eligible"] is False and "segments" not in pkg_out


def test_zero_optional_deps_isolation() -> None:
    script = """
import importlib.abc, sys, tempfile
from pathlib import Path
class _B(importlib.abc.MetaPathFinder):
    def find_spec(self, n, p, t=None):
        if n.split(".", 1)[0] in {"rdkit", "openmm", "openff", "pymbar", "mdtraj", "MDAnalysis"}: raise ModuleNotFoundError(n)
sys.meta_path.insert(0, _B())
from peppilot.engines import md_trajectory_viewer as mtv
pdb = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\\n"
    "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C\\n"
    "ATOM      3  C   ALA A   1       2.500   1.200   0.000  1.00  0.00           C\\n"
    "ATOM      4  O   ALA A   1       2.500   2.400   0.000  1.00  0.00           O\\n"
    "ATOM      5  N   GLY P   1       1.000   0.500   3.200  1.00  0.00           N\\n"
    "HETATM    6  O   HOH W   1       9.000   9.000   9.000  1.00  0.00           O\\nEND\\n"
)
atoms = mtv.parse_pdb_atoms(pdb)
assert len(atoms) == 6
with tempfile.TemporaryDirectory() as td:
    dcd = mtv.write_minimal_dcd(Path(td) / "t.dcd", [[(a["x"], a["y"], a["z"]) for a in atoms]])
    assert mtv.read_dcd_frames(dcd, expected_n_atoms=6)["n_frames"] == 1
    assert mtv.export_molstar_html(pdb, trajectory_dcd=dcd)["displayed_atoms"] == 5
assert "numpy" not in sys.modules
print("ZERO_OPTIONAL_DEPS_OK")
"""
    proc = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=_minimal_env(), timeout=30)
    assert proc.returncode == 0, f"stdout={proc.stdout}\nstderr={proc.stderr}"
    assert "ZERO_OPTIONAL_DEPS_OK" in proc.stdout
