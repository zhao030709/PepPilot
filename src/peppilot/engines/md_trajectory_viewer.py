"""Adapted from matsunagalab/mdclaw (MIT License, Copyright (c) 2026 Yasuhiro Matsunaga, Matsunaga Lab, Saitama University; Mol* Viewer MIT License).

Pure-CPU MD trajectory binding-pose & native-contact persistence kernel and
self-contained offline Mol* 5.13.0 HTML viewer exporter for PepPilot.
"""
from __future__ import annotations

import base64
from collections.abc import Iterable, Sequence
import hashlib
import html
import json
import math
import numbers
import os
from pathlib import Path
import struct
import tempfile
from typing import Any

__all__ = [
    "DATA_PRIVACY_WARNING", "MOLSTAR_CDN_CSS_URL", "MOLSTAR_CDN_JS_URL",
    "MOLSTAR_CSS_SHA256", "MOLSTAR_CSS_SRI", "MOLSTAR_JS_SHA256",
    "MOLSTAR_JS_SRI", "MOLSTAR_VERSION", "MONOATOMIC_ION_RESNAMES",
    "VALID_STAGES", "WATER_RESNAMES", "analyze_trajectory_persistence",
    "build_filtered_pdb", "compute_md_persistence_metrics", "export_molstar_html",
    "filter_solute_atoms", "kabsch_align_and_rmsd", "parse_multimodel_pdb",
    "parse_pdb_atoms", "read_dcd_frames", "write_minimal_dcd",
]

MOLSTAR_VERSION: str = "5.13.0"
MOLSTAR_CDN_JS_URL: str = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer/molstar.js"
MOLSTAR_CDN_CSS_URL: str = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer/molstar.css"
# Verified against npm molstar@5.13.0 provenance (mdclaw vendor/provenance.json).
MOLSTAR_JS_SHA256: str = "13b85d8dd4e1f2722c1ce7045361ae5a4a1f5a4b6fedb967d021b2b72831a8b1"
MOLSTAR_CSS_SHA256: str = "22fbf73b75c11ef57687d08437c95dbfe8430ea895264f6da2b9b01e28bacc49"
MOLSTAR_JS_SRI: str = "sha384-AYj8yOj0eWt7L72Y+hfKBCur/Js/y66s/lrQ5FYTJBQfeAIox7gZE8MV+KS8/Koc"
MOLSTAR_CSS_SRI: str = "sha384-D+V6b5rE0GHUfqRo0agsDJDSHDL0nCHDP4pdeWPVF/BoNpV+CGVWfNxyxyd/lDxN"
DATA_PRIVACY_WARNING: str = (
    "Embedded display coordinates are stored inside the HTML file; "
    "keep local if coordinates are proprietary."
)
VALID_STAGES: frozenset[str] = frozenset({"auto", "prep", "solv", "min", "eq", "prod"})
WATER_RESNAMES: frozenset[str] = frozenset({
    "DOD", "H2O", "HOH", "OH2", "OPC", "OPC3", "SOL", "SPC", "SPCE",
    "TIP", "TIP3", "TIP3P", "TIP4", "TIP4P", "TIP5", "TIP5P", "TP3", "TP4", "TP5", "WAT",
})
MONOATOMIC_ION_RESNAMES: frozenset[str] = frozenset({
    "LI", "NA", "NA+", "SOD", "K", "K+", "POT", "RB", "CS", "MG", "MG2", "CA", "CA2",
    "SR", "BA", "ZN", "ZN2", "CU", "CU1", "CU2", "FE", "FE2", "FE3", "MN", "CO", "NI",
    "CD", "HG", "AG", "AU", "F", "F-", "CL", "CL-", "CLA", "BR", "BR-", "I", "I-", "IOD",
})
_PROTEIN_RESNAMES: frozenset[str] = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
    "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "PYL", "MSE", "HID",
    "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN", "NLE", "ORN",
    "DAB", "DAP", "AIB", "SAR", "ACE", "NME", "NH2", "NHE", "DAL", "DAR", "DAN", "DAS",
    "DCY", "DGN", "DGL", "DHI", "DIL", "DLE", "DLY", "DME", "DPH", "DPR", "DSE", "DTH",
    "DTR", "DTY", "DVA",
})
_NUCLEIC_RESNAMES: frozenset[str] = frozenset({
    "A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DI", "ADE", "CYT", "GUA", "URA", "THY",
})
_LIPID_RESNAMES: frozenset[str] = frozenset({
    "POPC", "POPE", "POPG", "POPS", "PIP2", "PIP3", "DOPC", "DOPE", "DOPS", "DPPC", "DLPC",
    "DMPC", "CHOL", "POP", "DOP", "DPP", "DLP", "DMP", "CHO", "CHL1", "PA", "PC", "PE",
    "PG", "PS", "CDL", "CL",
})
_BACKBONE_ATOM_NAMES: frozenset[str] = frozenset({"N", "CA", "C", "O"})
_NON_HYDROGEN_H_METALS: frozenset[str] = frozenset({"HG", "HF", "HO", "HS"})
_METAL_OR_ION_RESNAMES: frozenset[str] = _NON_HYDROGEN_H_METALS | MONOATOMIC_ION_RESNAMES
_TWO_LETTER_HETATM_METALS: frozenset[str] = frozenset({
    "NA", "CL", "MG", "CA", "ZN", "MN", "FE", "CU", "LI", "CS", "RB", "BR", "HG", "HF", "HO", "HS",
})
_PDB_RECORD_PREFIXES: tuple[str, ...] = (
    "ATOM  ", "HETATM", "MODEL ", "HEADER", "TITLE ", "COMPND", "REMARK",
    "CRYST1", "SSBOND", "HELIX ", "SHEET ", "CONECT", "TER", "END",
)
_HYBRID36_UPPER_OFFSET: int = 10_000
_HYBRID36_LOWER_OFFSET: int = 10_000 + 26 * (36**3)


def _is_strict_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _validate_finite_float(value: Any, name: str, *, allow_zero: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number, got {value!r}")
    numeric = float(value)
    if not math.isfinite(numeric) or (numeric < 0.0 if allow_zero else numeric <= 0.0):
        raise ValueError(f"{name} must be finite and {'>= 0' if allow_zero else '> 0'}, got {value!r}")
    return numeric


def _atomic_write_bytes(path: Path, data: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_path, path)
    except Exception:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise
    return path


def _load_pdb_text(pdb_text_or_path: str | Path) -> tuple[str, str, Path | None]:
    """Return ``(pdb_text, source_name, resolved_path_or_None)`` checking ``is_file()`` first."""
    if isinstance(pdb_text_or_path, Path):
        resolved = pdb_text_or_path.expanduser().resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"PDB file not found: {resolved}")
        return resolved.read_text(encoding="utf-8", errors="replace"), resolved.name, resolved
    if not isinstance(pdb_text_or_path, str):
        raise ValueError(f"invalid_pdb_input: expected str or Path, got {type(pdb_text_or_path).__name__}")
    if "\n" in pdb_text_or_path or "\r" in pdb_text_or_path:
        return pdb_text_or_path, "structure.pdb", None
    if not pdb_text_or_path.strip():
        return "", "structure.pdb", None
    if len(pdb_text_or_path) <= 4096:
        candidate = Path(pdb_text_or_path).expanduser()
        try:
            is_file = candidate.is_file()
        except OSError:
            is_file = False
        if is_file:
            resolved = candidate.resolve()
            return resolved.read_text(encoding="utf-8", errors="replace"), resolved.name, resolved
    if pdb_text_or_path.lstrip().startswith(_PDB_RECORD_PREFIXES):
        return pdb_text_or_path, "structure.pdb", None
    raise FileNotFoundError(f"PDB file not found: {Path(pdb_text_or_path).expanduser()}")


def _decode_pdb_resseq(resseq_raw: str) -> int:
    text = resseq_raw.strip()
    if not text:
        raise ValueError("empty_pdb_resseq")
    try:
        return int(text)
    except ValueError:
        pass
    if len(text) == 4:
        first, rest = text[0], text[1:]
        if "A" <= first <= "Z" and all(("0" <= c <= "9") or ("A" <= c <= "Z") for c in rest):
            return _HYBRID36_UPPER_OFFSET + (ord(first) - ord("A")) * (36**3) + int(rest, 36)
        if "a" <= first <= "z" and all(("0" <= c <= "9") or ("a" <= c <= "z") for c in rest):
            return _HYBRID36_LOWER_OFFSET + (ord(first) - ord("a")) * (36**3) + int(rest, 36)
    raise ValueError(f"invalid_pdb_resseq: {resseq_raw!r}")


# ---------------------------------------------------------------------------
# 1. Pure-Python PDB Parser, Solute Filter & Filtered PDB Writer
# ---------------------------------------------------------------------------
def _parse_cryst1_line(line: str) -> tuple[float, float, float, float, float, float] | None:
    if len(line) < 54:
        return None
    try:
        vals = (
            float(line[6:15]), float(line[15:24]), float(line[24:33]),
            float(line[33:40]), float(line[40:47]), float(line[47:54]),
        )
    except ValueError:
        return None
    a, b, c, alpha, beta, gamma = vals
    if not all(math.isfinite(v) for v in vals) or a <= 0.0 or b <= 0.0 or c <= 0.0:
        return None
    return vals if (0.0 < alpha < 180.0 and 0.0 < beta < 180.0 and 0.0 < gamma < 180.0) else None


def _parse_pdb_coords(line: str, line_no: int) -> tuple[float, float, float]:
    if len(line) < 54:
        raise ValueError(f"pdb_invalid_coordinates: line {line_no} is too short ({len(line)} chars)")
    try:
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
    except ValueError as exc:
        raise ValueError(f"pdb_invalid_coordinates: unparseable coordinates at line {line_no}") from exc
    if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
        raise ValueError(f"pdb_invalid_coordinates: non-finite coordinates at line {line_no}")
    return (x, y, z)


def _classify_element_and_hydrogen(
    record: str, atom_name: str, resname_upper: str, elem_raw: str
) -> tuple[str, bool]:
    elem_alpha = "".join(ch for ch in elem_raw if ch.isalpha()).upper()
    if elem_alpha:
        return elem_alpha, elem_alpha == "H"
    atom_upper = atom_name.upper()
    atom_alpha = "".join(ch for ch in atom_upper.lstrip("0123456789") if ch.isalpha())
    if (
        record == "HETATM"
        and resname_upper in _METAL_OR_ION_RESNAMES
        and (atom_upper in _NON_HYDROGEN_H_METALS or resname_upper in _NON_HYDROGEN_H_METALS)
    ):
        return (atom_upper if atom_upper in _NON_HYDROGEN_H_METALS else resname_upper), False
    if (
        record == "HETATM"
        and len(atom_alpha) >= 2
        and atom_alpha[:2] in _TWO_LETTER_HETATM_METALS
        and (resname_upper in MONOATOMIC_ION_RESNAMES or resname_upper == atom_alpha[:2])
    ):
        return atom_alpha[:2], False
    elem = atom_alpha[:1] if atom_alpha else ""
    return elem, elem == "H"


def _build_atom_record(
    line: str, atom_index: int, coords: tuple[float, float, float], *, strict_resseq: bool
) -> dict[str, Any]:
    record, serial_str = line[0:6].strip(), line[6:11].strip()
    atom_name, resname = line[12:16].strip(), line[17:21].strip()
    resname_upper, chain, resseq_raw = resname.upper(), line[21:22].strip(), line[22:26].strip()
    resseq_val: int | str
    try:
        resseq_val = _decode_pdb_resseq(resseq_raw)
    except ValueError as exc:
        if strict_resseq:
            raise ValueError(f"malformed_pdb_atom_record: invalid resseq in {line!r}") from exc
        resseq_val = resseq_raw
    elem, is_h = _classify_element_and_hydrogen(
        record, atom_name, resname_upper, line[76:78].strip() if len(line) >= 77 else ""
    )
    return {
        "index": atom_index, "record": record, "serial_str": serial_str,
        "serial": int(serial_str) if serial_str.isdigit() else atom_index + 1,
        "atom_name": atom_name, "name": atom_name, "altloc": line[16:17].strip(),
        "resname": resname, "chain": chain, "chain_id": chain, "resseq": resseq_val,
        "icode": line[26:27].strip(), "x": coords[0], "y": coords[1], "z": coords[2],
        "element": elem, "is_hydrogen": is_h, "is_water": resname_upper in WATER_RESNAMES,
        "is_ion": False, "line": line,
    }


def _residue_group_key(atom: dict[str, Any], index: int) -> tuple[Any, ...]:
    resseq = atom.get("resseq")
    if resseq is not None and resseq != "":
        chain = atom["chain"] if "chain" in atom else atom.get("chain_id", "")
        return (str(chain), resseq, str(atom.get("icode", "")), str(atom.get("resname", "")).strip().upper())
    return ("_singleton", index)


def _is_monoatomic_ion_group(group: Sequence[dict[str, Any]]) -> bool:
    resname = str(group[0].get("resname", "")).strip().upper()
    if resname in WATER_RESNAMES or resname not in MONOATOMIC_ION_RESNAMES:
        return False
    if len(group) == 1:
        return True
    return all(
        str(a.get("atom_name", a.get("name", ""))).strip().upper() in MONOATOMIC_ION_RESNAMES
        or str(a.get("element", "")).strip().upper() in MONOATOMIC_ION_RESNAMES
        for a in group
    )


def _annotate_ion_flags(atoms: list[dict[str, Any]]) -> None:
    groups: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for idx, atom in enumerate(atoms):
        groups.setdefault(_residue_group_key(atom, idx), []).append(atom)
    for group in groups.values():
        flag = _is_monoatomic_ion_group(group)
        for atom in group:
            atom["is_ion"] = flag


def parse_pdb_atoms(pdb_text_or_path: str | Path) -> list[dict[str, Any]]:
    """Parse model-1 ``ATOM``/``HETATM`` records with 4-char resnames and hybrid-36 resseq."""
    pdb_text, _, _ = _load_pdb_text(pdb_text_or_path)
    atoms: list[dict[str, Any]] = []
    model_count = 0
    for line_no, raw_line in enumerate(pdb_text.splitlines(), start=1):
        line = raw_line.rstrip("\r\n")
        if line.startswith("MODEL") and (len(line) == 5 or line[5] == " "):
            model_count += 1
            if model_count > 1 or atoms:
                break
            continue
        if line.startswith("ENDMDL") or (line.startswith("END") and (len(line) == 3 or line[3] == " ")):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms.append(_build_atom_record(line, len(atoms), _parse_pdb_coords(line, line_no), strict_resseq=True))
    _annotate_ion_flags(atoms)
    return atoms


def _parse_pdb_text(pdb_text: str, source_name: str, *, strict_resseq: bool = False) -> dict[str, Any]:
    model1_atoms: list[dict[str, Any]] = []
    model1_lines: list[str] = []
    conect_records: list[str] = []
    seen_conect: set[str] = set()
    cryst1_line: str | None = None
    unit_cell: tuple[float, float, float, float, float, float] | None = None
    frames: list[list[tuple[float, float, float]]] = []
    current_frame: list[tuple[float, float, float]] = []
    saw_model, in_model, model_num = False, False, 0

    for line_no, raw_line in enumerate(pdb_text.splitlines(), start=1):
        line = raw_line.rstrip("\r\n")
        if not line:
            continue
        if line.startswith("MODEL") and (len(line) == 5 or line[5] == " "):
            if in_model:
                if not current_frame:
                    raise ValueError(f"pdb_model_atom_count_mismatch: model {model_num} contains 0 atoms")
                frames.append(current_frame)
                current_frame = []
            saw_model, in_model, model_num = True, True, model_num + 1
            continue
        if line.startswith("ENDMDL"):
            if in_model or current_frame:
                if not current_frame:
                    raise ValueError(f"pdb_model_atom_count_mismatch: model {max(model_num, 1)} contains 0 atoms")
                frames.append(current_frame)
                current_frame, in_model = [], False
            continue
        if line.startswith("CRYST1"):
            if cryst1_line is None:
                cryst1_line, unit_cell = line, _parse_cryst1_line(line)
            continue
        if line.startswith("CONECT"):
            if (not saw_model or model_num <= 1 or not in_model) and line not in seen_conect:
                seen_conect.add(line)
                conect_records.append(line)
            continue
        if line.startswith(("ATOM  ", "HETATM")):
            coords = _parse_pdb_coords(line, line_no)
            if (not saw_model) or (model_num == 1 and in_model):
                model1_atoms.append(_build_atom_record(line, len(model1_atoms), coords, strict_resseq=strict_resseq))
                model1_lines.append(line)
            current_frame.append(coords)
            continue
        if line.startswith("TER"):
            if (not saw_model) or (model_num == 1 and in_model):
                model1_lines.append(line)
            continue
        if line.startswith("END") and (len(line) == 3 or line[3] == " "):
            if current_frame:
                frames.append(current_frame)
                current_frame, in_model = [], False
            break
        if ((not saw_model) or model_num <= 1) and not line.startswith("MASTER"):
            model1_lines.append(line)

    if current_frame:
        frames.append(current_frame)
    if not model1_atoms or not frames:
        raise ValueError("pdb_no_atoms: PDB contains no ATOM/HETATM records")
    expected = len(model1_atoms)
    for idx, frame in enumerate(frames, start=1):
        if len(frame) != expected:
            raise ValueError(f"pdb_model_atom_count_mismatch: model {idx} has {len(frame)} != {expected}")
    _annotate_ion_flags(model1_atoms)
    return {
        "n_atoms": expected, "n_models": len(frames), "atoms": model1_atoms, "frames": frames,
        "conect_records": conect_records, "model1_lines": model1_lines,
        "cryst1": cryst1_line, "unit_cell": unit_cell, "source_name": source_name,
    }


def parse_multimodel_pdb(pdb_text_or_path: str | Path) -> dict[str, Any]:
    """Parse a single-model or multi-model (``MODEL``/``ENDMDL``) PDB in pure Python."""
    pdb_text, source_name, _ = _load_pdb_text(pdb_text_or_path)
    return _parse_pdb_text(pdb_text, source_name)


def filter_solute_atoms(
    pdb_atoms: Sequence[dict[str, Any]], *, strip_water: bool = True, strip_ions: bool = True
) -> list[int]:
    """Return 0-based kept atom indices after optional water/monoatomic-ion stripping."""
    if not isinstance(strip_water, bool) or not isinstance(strip_ions, bool):
        raise ValueError("invalid_strip_flags: strip_water and strip_ions must be bool")
    if not pdb_atoms:
        raise ValueError("no_displayable_atoms: input atom list is empty")
    groups: dict[tuple[Any, ...], list[tuple[int, dict[str, Any]]]] = {}
    for idx, atom in enumerate(pdb_atoms):
        groups.setdefault(_residue_group_key(atom, idx), []).append((idx, atom))
    drop: set[int] = set()
    for entries in groups.values():
        grp = [a for _, a in entries]
        is_w = str(grp[0].get("resname", "")).strip().upper() in WATER_RESNAMES
        if (strip_water and is_w) or (strip_ions and not is_w and _is_monoatomic_ion_group(grp)):
            drop.update(idx for idx, _ in entries)
    kept = [idx for idx in range(len(pdb_atoms)) if idx not in drop]
    if not kept:
        raise ValueError("no_displayable_atoms: stripping water/ions removed all atoms")
    return kept


def _format_pdb_serial(serial: int) -> str:
    if serial <= 99_999:
        return f"{serial:5d}"
    digits, offset = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ", serial - 100_000
    if offset < 26 * (36**4):
        val, chars = offset + 10 * (36**4), []
        for _ in range(5):
            val, rem = divmod(val, 36)
            chars.append(digits[rem])
        return "".join(reversed(chars))
    return f"{serial % 100_000:5d}"


def _format_pdb_coord(value: float) -> str:
    for fmt in ("8.3f", "8.2f", "8.1f"):
        if len(text := format(value, fmt)) <= 8:
            return text
    return f"{value:8.0f}"[:8]


def _parse_conect_serials(line: str) -> list[str]:
    body = line[6:]
    tokens = [body[i : i + 5].strip() for i in range(0, len(body), 5) if body[i : i + 5].strip()]
    return tokens or body.split()


def build_filtered_pdb(
    parsed_pdb: dict[str, Any],
    kept_indices: Sequence[int],
    *,
    frame_coords: Sequence[tuple[float, float, float]] | None = None,
    unit_cell: tuple[float, float, float, float, float, float] | None = None,
) -> str:
    """Rewrite a filtered single-model PDB with sequential serials and remapped CONECT."""
    kept_list = list(kept_indices)
    if not kept_list:
        raise ValueError("no_displayable_atoms: kept_indices cannot be empty")
    if frame_coords is not None and len(frame_coords) != len(kept_list):
        raise ValueError(f"pdb_coord_count_mismatch: {len(frame_coords)} != {len(kept_list)}")

    atoms: list[dict[str, Any]] = parsed_pdb["atoms"]
    kept_pos: dict[int, int] = {}
    serial_map: dict[str, int] = {}
    for pos, old_idx in enumerate(kept_list):
        if old_idx < 0 or old_idx >= len(atoms):
            raise ValueError(f"invalid_atom_index: {old_idx} out of range [0, {len(atoms)})")
        kept_pos[old_idx] = pos
        if s_str := atoms[old_idx]["serial_str"]:
            serial_map.setdefault(s_str, pos + 1)

    out: list[str] = []
    if unit_cell is not None:
        a, b, c, alpha, beta, gamma = unit_cell
        out.append(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{alpha:7.2f}{beta:7.2f}{gamma:7.2f} P 1           1\n")
    elif parsed_pdb.get("cryst1"):
        out.append(str(parsed_pdb["cryst1"]).rstrip("\r\n") + "\n")

    cursor, last_kept = 0, None
    for line in parsed_pdb["model1_lines"]:
        if line.startswith(("ATOM  ", "HETATM")):
            if (pos := kept_pos.get(cursor)) is not None:
                x, y, z = frame_coords[pos] if frame_coords is not None else (atoms[cursor]["x"], atoms[cursor]["y"], atoms[cursor]["z"])
                rewritten = f"{line[:6]}{_format_pdb_serial(pos + 1)}{line[11:30]}{_format_pdb_coord(x)}{_format_pdb_coord(y)}{_format_pdb_coord(z)}{line[54:]}\n"
                out.append(rewritten)
                last_kept = rewritten
            cursor += 1
        elif line.startswith("TER"):
            if last_kept is not None:
                out.append(f"TER              {last_kept[17:27]}\n")
                last_kept = None
        else:
            out.append(line + "\n")

    for conect_line in parsed_pdb.get("conect_records", ()):
        tokens = _parse_conect_serials(conect_line)
        if len(tokens) < 2 or (new_src := serial_map.get(tokens[0])) is None:
            continue
        mapped = [d for tok in tokens[1:] if (d := serial_map.get(tok)) is not None and d != new_src]
        src_col = _format_pdb_serial(new_src)
        for i in range(0, len(mapped), 4):
            out.append("CONECT" + src_col + "".join(_format_pdb_serial(d) for d in mapped[i : i + 4]) + "\n")
    out.append("END\n")
    return "".join(out)


# ---------------------------------------------------------------------------
# 2. Pure-Python LE/BE CHARMM/OpenMM Binary DCD Reader & Writer
# ---------------------------------------------------------------------------
def _read_exact(handle: Any, n_bytes: int, context: str) -> bytes:
    data = handle.read(n_bytes)
    if len(data) != n_bytes:
        raise ValueError(f"dcd_truncated: EOF in {context} (expected {n_bytes}, got {len(data)})")
    return data


def _read_fortran_record(handle: Any, endian: str, context: str) -> bytes:
    (rec_len,) = struct.unpack(f"{endian}I", _read_exact(handle, 4, f"{context} lead"))
    payload = _read_exact(handle, rec_len, f"{context} payload")
    (trail_len,) = struct.unpack(f"{endian}I", _read_exact(handle, 4, f"{context} trail"))
    if trail_len != rec_len:
        raise ValueError(f"dcd_corrupt_record: delimiter mismatch in {context} ({rec_len} != {trail_len})")
    return payload


def _decode_dcd_unit_cell(raw: tuple[float, float, float, float, float, float]) -> tuple[float, float, float, float, float, float] | None:
    if not all(math.isfinite(v) for v in raw):
        raise ValueError("dcd_invalid_unit_cell: non-finite values")
    if all(v == 0.0 for v in raw):
        return None
    u0, u1, u2, u3, u4, u5 = raw
    a, b, c = float(u0), float(u2), float(u5)
    if all(-1.0 <= v <= 1.0 for v in (u1, u3, u4)):
        alpha, beta, gamma = (math.degrees(math.acos(max(-1.0, min(1.0, v)))) for v in (u4, u3, u1))
    else:
        alpha, beta, gamma = float(u4), float(u3), float(u1)
    if a <= 0.0 or b <= 0.0 or c <= 0.0 or not (0.0 < alpha < 180.0 and 0.0 < beta < 180.0 and 0.0 < gamma < 180.0):
        raise ValueError(f"dcd_invalid_unit_cell: non-physical ({a}, {b}, {c}, {alpha}, {beta}, {gamma})")
    return (a, b, c, alpha, beta, gamma)


def _inspect_dcd_header(dcd_path: str | Path, *, expected_n_atoms: int | None = None) -> dict[str, Any]:
    path = Path(dcd_path).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"DCD file not found: {path}")
    file_size = path.stat().st_size
    if file_size < 92:
        raise ValueError(f"invalid_dcd_header: file too small ({file_size} bytes)")
    with path.open("rb") as handle:
        lead = _read_exact(handle, 4, "DCD header lead")
        le_len, be_len = struct.unpack("<I", lead)[0], struct.unpack(">I", lead)[0]
        if le_len == 84:
            endian = "<"
        elif be_len == 84:
            endian = ">"
        else:
            raise ValueError(f"invalid_dcd_header: first record must be 84 (LE={le_len}, BE={be_len})")
        payload = _read_exact(handle, 84, "DCD header payload")
        if struct.unpack(f"{endian}I", _read_exact(handle, 4, "DCD header trail"))[0] != 84:
            raise ValueError("invalid_dcd_header: mismatched trail length")
        if payload[:4] != b"CORD":
            raise ValueError(f"invalid_dcd_magic: expected b'CORD', got {payload[:4]!r}")
        ints = struct.unpack(f"{endian}20i", payload[4:84])
        n_hdr, n_fixed, has_uc, has_4d = ints[0], ints[8], bool(ints[10]), bool(ints[11])
        if n_hdr < 0 or n_fixed != 0 or has_4d:
            raise ValueError(f"invalid_dcd_header: unsupported header flags (n={n_hdr}, fixed={n_fixed}, 4d={has_4d})")
        title_raw = _read_fortran_record(handle, endian, "DCD title")
        if len(title_raw) < 4 or (n_titles := struct.unpack(f"{endian}i", title_raw[:4])[0]) < 0:
            raise ValueError("invalid_dcd_title: malformed title block")
        titles = [
            t for i in range(n_titles)
            if (chunk := title_raw[4 + i * 80 : 4 + (i + 1) * 80])
            and (t := chunk.split(b"\x00", 1)[0].decode("ascii", errors="replace").strip())
        ]
        nat_raw = _read_fortran_record(handle, endian, "DCD natoms")
        if len(nat_raw) != 4 or (n_atoms := struct.unpack(f"{endian}i", nat_raw)[0]) <= 0:
            raise ValueError("invalid_dcd_natoms: invalid atom count record")
        if expected_n_atoms is not None and n_atoms != expected_n_atoms:
            raise ValueError(f"dcd_atom_count_mismatch: DCD has {n_atoms}, expected {expected_n_atoms}")
        data_offset = handle.tell()

    frame_bytes = (56 if has_uc else 0) + 3 * (8 + 4 * n_atoms)
    disk_frames = (file_size - data_offset) // frame_bytes
    if n_hdr > 0 and disk_frames < n_hdr:
        raise ValueError(f"dcd_truncated: header declares {n_hdr} frames, disk holds {disk_frames}")
    total_frames = n_hdr if n_hdr > 0 else disk_frames
    if total_frames < 1:
        raise ValueError("dcd_empty: DCD contains no readable frames")
    return {
        "path": path, "endian": endian, "n_atoms": n_atoms, "n_frames_header": n_hdr,
        "total_frames": total_frames, "has_unit_cell": has_uc, "titles": titles,
        "data_offset": data_offset, "frame_disk_bytes": frame_bytes,
    }


def _stream_dcd_planar_frames(
    header: dict[str, Any], *, stride: int = 1, max_frames: int = 0, kept_indices: Sequence[int] | None = None
) -> tuple[list[int], list[tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...]]], list[tuple[float, float, float, float, float, float] | None]]:
    if not _is_strict_int(stride) or stride < 1:
        raise ValueError(f"invalid_stride: expected int >= 1 (got {stride!r})")
    if not _is_strict_int(max_frames) or max_frames < 0:
        raise ValueError(f"invalid_max_frames: expected int >= 0 (got {max_frames!r})")
    endian, n_atoms, has_uc = header["endian"], header["n_atoms"], header["has_unit_cell"]
    expected_bytes, coord_fmt, uc_fmt = 4 * n_atoms, f"{endian}{n_atoms}f", f"{endian}6d"
    retained = list(range(0, header["total_frames"], stride))
    if max_frames > 0:
        retained = retained[:max_frames]
    keep_list = list(kept_indices) if kept_indices is not None else None
    if keep_list is not None and len(keep_list) == n_atoms and keep_list == list(range(n_atoms)):
        keep_list = None

    planar, unit_cells = [], []
    with header["path"].open("rb") as handle:
        for f_idx in retained:
            target = header["data_offset"] + f_idx * header["frame_disk_bytes"]
            if handle.tell() != target:
                handle.seek(target)
            uc_val = None
            if has_uc:
                uc_raw = _read_fortran_record(handle, endian, f"frame {f_idx} unit cell")
                if len(uc_raw) != 48:
                    raise ValueError(f"dcd_corrupt_record: frame {f_idx} unit cell length {len(uc_raw)} != 48")
                uc_val = _decode_dcd_unit_cell(struct.unpack(uc_fmt, uc_raw))
            axes = []
            for axis in ("X", "Y", "Z"):
                raw = _read_fortran_record(handle, endian, f"frame {f_idx} {axis}")
                if len(raw) != expected_bytes:
                    raise ValueError(f"dcd_corrupt_record: frame {f_idx} {axis} length {len(raw)} != {expected_bytes}")
                vals = struct.unpack(coord_fmt, raw)
                if keep_list is not None:
                    vals = tuple(vals[i] for i in keep_list)
                if not all(math.isfinite(v) for v in vals):
                    raise ValueError(f"dcd_nonfinite_coordinates: frame {f_idx} {axis} contains NaN/Inf")
                axes.append(vals)
            planar.append((axes[0], axes[1], axes[2]))
            unit_cells.append(uc_val)
    return retained, planar, unit_cells


def read_dcd_frames(
    dcd_path: str | Path, *, expected_n_atoms: int | None = None, stride: int = 1, max_frames: int = 0
) -> dict[str, Any]:
    """Stream frames from a LE/BE CHARMM/OpenMM ``.dcd`` trajectory in pure Python."""
    if expected_n_atoms is not None and (not _is_strict_int(expected_n_atoms) or expected_n_atoms < 1):
        raise ValueError(f"invalid_expected_n_atoms: expected positive int (got {expected_n_atoms!r})")
    header = _inspect_dcd_header(dcd_path, expected_n_atoms=expected_n_atoms)
    retained, planar, unit_cells = _stream_dcd_planar_frames(header, stride=stride, max_frames=max_frames)
    frames = [list(zip(xs, ys, zs, strict=True)) for xs, ys, zs in planar]
    return {
        "n_atoms": header["n_atoms"], "n_frames_header": header["n_frames_header"],
        "total_frames": header["total_frames"], "n_frames": len(frames), "stride": stride,
        "endian": header["endian"], "has_unit_cell": header["has_unit_cell"],
        "titles": header["titles"], "frame_indices": retained, "frames": frames, "unit_cells": unit_cells,
    }


def write_minimal_dcd(
    path: str | Path,
    frames_angstrom: Sequence[Sequence[tuple[float, float, float]]],
    *,
    unit_cell: tuple[float, float, float, float, float, float] | None = None,
    endian: str = "<",
) -> Path:
    """Atomically write a CHARMM/OpenMM-compatible binary DCD trajectory in pure Python."""
    if endian not in {"<", ">"}:
        raise ValueError(f"invalid_endian: expected '<' or '>', got {endian!r}")
    if not frames_angstrom or len(frames_angstrom[0]) < 1:
        raise ValueError("dcd_no_frames: frames_angstrom must have >= 1 frame and >= 1 atom")
    n_frames, n_atoms = len(frames_angstrom), len(frames_angstrom[0])
    uc_bytes, has_uc = b"", 0
    if unit_cell is not None:
        if len(unit_cell) != 6:
            raise ValueError("invalid_unit_cell: expected 6-tuple (a, b, c, alpha, beta, gamma)")
        a, b, c, alpha, beta, gamma = (float(v) for v in unit_cell)
        if not all(math.isfinite(v) for v in (a, b, c, alpha, beta, gamma)) or a <= 0 or b <= 0 or c <= 0 or not (0 < alpha < 180 and 0 < beta < 180 and 0 < gamma < 180):
            raise ValueError("invalid_unit_cell: lengths must be > 0 and angles in (0, 180)")
        has_uc, uc_bytes = 1, struct.pack(f"{endian}I6dI", 48, a, gamma, b, beta, alpha, c, 48)

    hdr = struct.pack(f"{endian}4s9if10i", b"CORD", n_frames, 1, 1, n_frames, 0, 0, 0, 0, 0, 0.002, has_uc, 0, 0, 0, 0, 0, 0, 0, 0, 24)
    title = struct.pack(f"{endian}i", 1) + b"REMARKS Created by PepPilot pure-Python DCD writer".ljust(80, b" ")
    chunks = [
        struct.pack(f"{endian}I", 84) + hdr + struct.pack(f"{endian}I", 84),
        struct.pack(f"{endian}I", len(title)) + title + struct.pack(f"{endian}I", len(title)),
        struct.pack(f"{endian}IiI", 4, n_atoms, 4),
    ]
    rec_len, axis_struct = 4 * n_atoms, struct.Struct(f"{endian}I{n_atoms}fI")
    for f_idx, frame in enumerate(frames_angstrom):
        if len(frame) != n_atoms:
            raise ValueError(f"dcd_frame_atom_count_mismatch: frame {f_idx} has {len(frame)} != {n_atoms}")
        xs, ys, zs = [], [], []
        for a_idx, coord in enumerate(frame):
            if len(coord) != 3:
                raise ValueError(f"dcd_invalid_coordinates: frame {f_idx} atom {a_idx}")
            x, y, z = float(coord[0]), float(coord[1]), float(coord[2])
            if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                raise ValueError(f"dcd_nonfinite_coordinates: frame {f_idx} atom {a_idx}")
            xs.append(x)
            ys.append(y)
            zs.append(z)
        if uc_bytes:
            chunks.append(uc_bytes)
        chunks.extend((axis_struct.pack(rec_len, *xs, rec_len), axis_struct.pack(rec_len, *ys, rec_len), axis_struct.pack(rec_len, *zs, rec_len)))
    return _atomic_write_bytes(Path(path).expanduser(), b"".join(chunks))


# ---------------------------------------------------------------------------
# 3. Reflection-Safe Kabsch SVD & MD Binding-Pose Persistence Kernel
# ---------------------------------------------------------------------------
def kabsch_align_and_rmsd(
    mobile_coords: Any, reference_coords: Any, *, eval_mobile: Any = None, eval_reference: Any = None
) -> float:
    """Compute exact Kabsch SVD-aligned RMSD in Angstroms with ``det(R) = +1``."""
    import numpy as np

    mobile = np.asarray(mobile_coords, dtype=np.float64)
    reference = np.asarray(reference_coords, dtype=np.float64)
    if mobile.ndim != 2 or mobile.shape[1] != 3 or mobile.shape[0] == 0:
        raise ValueError(f"invalid_mobile_coords_shape: expected (N, 3) with N >= 1, got {mobile.shape}")
    if reference.shape != mobile.shape:
        raise ValueError(f"coordinate_shape_mismatch: mobile {mobile.shape} != reference {reference.shape}")
    if not (np.all(np.isfinite(mobile)) and np.all(np.isfinite(reference))):
        raise ValueError("non_finite_coordinates: mobile and reference must be finite")
    if (eval_mobile is None) != (eval_reference is None):
        raise ValueError("eval_mobile and eval_reference must both be provided or both be None")

    eval_mob_arr = eval_ref_arr = None
    if eval_mobile is not None:
        eval_mob_arr = np.asarray(eval_mobile, dtype=np.float64)
        eval_ref_arr = np.asarray(eval_reference, dtype=np.float64)
        if eval_mob_arr.ndim != 2 or eval_mob_arr.shape[1] != 3 or eval_mob_arr.shape[0] == 0 or eval_ref_arr.shape != eval_mob_arr.shape:
            raise ValueError(f"eval_coordinate_shape_mismatch: {eval_mob_arr.shape} vs {eval_ref_arr.shape}")
        if not (np.all(np.isfinite(eval_mob_arr)) and np.all(np.isfinite(eval_ref_arr))):
            raise ValueError("non_finite_eval_coordinates: eval coordinates must be finite")

    mob_c, ref_c = mobile.mean(axis=0), reference.mean(axis=0)
    mob_0, ref_0 = mobile - mob_c, reference - ref_c
    left, _, right_t = np.linalg.svd(mob_0.T @ ref_0)
    rot = left @ right_t
    if np.linalg.det(rot) < 0.0:
        left[:, -1] *= -1.0
        rot = left @ right_t
    delta = (mob_0 @ rot + ref_c) - reference if eval_mob_arr is None else ((eval_mob_arr - mob_c) @ rot + ref_c) - eval_ref_arr
    return float(np.sqrt(np.mean(np.sum(delta * delta, axis=1))))


def _validate_optional_series(values: Any, *, expected_len: int, name: str) -> list[float] | None:
    if values is None:
        return None
    if isinstance(values, (str, bytes)):
        raise ValueError(f"{name} must be a 1D sequence of finite numbers")
    ndim = getattr(values, "ndim", None)
    if ndim is not None:
        if ndim != 1:
            raise ValueError(f"{name} must be 1D, got ndim={ndim}")
        items: Sequence[Any] = values.tolist() if hasattr(values, "tolist") else list(values)
    elif isinstance(values, Sequence):
        items = values
    else:
        raise ValueError(f"{name} must be a 1D sequence of finite numbers")
    if len(items) != expected_len:
        raise ValueError(f"{name}_length_mismatch: expected {expected_len}, got {len(items)}")
    out: list[float] = []
    for idx, raw in enumerate(items):
        if isinstance(raw, bool) or not isinstance(raw, numbers.Real) or not math.isfinite(float(raw)):
            raise ValueError(f"{name}[{idx}] must be finite, got {raw!r}")
        out.append(float(raw))
    return out


def _compute_md_persistence_from_atoms(
    atoms: Sequence[dict[str, Any]],
    trajectory_frames_angstrom: Sequence[Sequence[tuple[float, float, float]]],
    *,
    peptide_chains: Iterable[str],
    receptor_chains: Iterable[str] | None = None,
    times_ns: Sequence[float] | None = None,
    temperatures_k: Sequence[float] | None = None,
    potential_energies_kj_mol: Sequence[float] | None = None,
    contact_cutoff_angstrom: float = 4.5,
    clash_cutoff_angstrom: float = 2.0,
) -> dict[str, Any]:
    import numpy as np

    contact_cutoff = _validate_finite_float(contact_cutoff_angstrom, "contact_cutoff_angstrom")
    clash_cutoff = _validate_finite_float(clash_cutoff_angstrom, "clash_cutoff_angstrom")
    if not atoms:
        raise ValueError("empty_topology_pdb: topology_pdb contains no ATOM/HETATM records")
    try:
        frames = np.asarray(trajectory_frames_angstrom, dtype=np.float64)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"invalid_trajectory_shape: expected uniform (n_frames, n_atoms, 3) array: {exc}") from exc
    if frames.ndim != 3 or frames.shape[0] == 0 or frames.shape[2] != 3:
        raise ValueError(f"invalid_trajectory_shape: expected (n_frames, n_atoms, 3), got {frames.shape}")
    n_frames, n_atoms, _ = frames.shape
    if n_atoms != len(atoms):
        raise ValueError(f"trajectory_atom_count_mismatch: trajectory {n_atoms} != topology {len(atoms)}")
    if not np.all(np.isfinite(frames)):
        raise ValueError("non_finite_trajectory_coordinates: trajectory contains NaN or Inf")

    pep_chains = {peptide_chains.strip()} if isinstance(peptide_chains, str) else {str(c).strip() for c in peptide_chains}
    pep_chains.discard("")
    if not pep_chains:
        raise ValueError("peptide_chains_required: peptide_chains must specify at least one chain ID")
    rec_chains = (
        ({receptor_chains.strip()} if isinstance(receptor_chains, str) else {str(c).strip() for c in receptor_chains})
        if receptor_chains is not None
        else None
    )
    if rec_chains is not None and (overlap := sorted(rec_chains & pep_chains)):
        raise ValueError(f"chain_overlap: receptor_chains and peptide_chains overlap on {overlap}")

    solute = [a for a in atoms if not a["is_water"] and not a["is_ion"]]
    pep_heavy = [a for a in solute if a["chain"] in pep_chains and not a["is_hydrogen"]]
    rec_atoms = [a for a in solute if (a["chain"] in rec_chains if rec_chains is not None else a["chain"] not in pep_chains)]
    rec_bb = [a for a in rec_atoms if not a["is_hydrogen"] and a["atom_name"] in _BACKBONE_ATOM_NAMES]
    rec_heavy = [a for a in rec_atoms if not a["is_hydrogen"]]
    if len(rec_bb) < 3:
        raise ValueError(f"insufficient_receptor_backbone_atoms: need >= 3, found {len(rec_bb)}")
    if not pep_heavy or not rec_heavy:
        raise ValueError("empty_chain_selection: receptor and peptide heavy atoms must both be non-empty")

    # Never fabricate missing timing/thermodynamic observables.
    r_times = _validate_optional_series(times_ns, expected_len=n_frames, name="times_ns")
    r_temps = _validate_optional_series(temperatures_k, expected_len=n_frames, name="temperatures_k")
    r_energies = _validate_optional_series(potential_energies_kj_mol, expected_len=n_frames, name="potential_energies_kj_mol")
    missing = [k for k, v in (("times_ns", r_times), ("temperatures_k", r_temps), ("potential_energies_kj_mol", r_energies)) if v is None]
    has_measured = not missing

    rec_bb_idx = np.asarray([a["index"] for a in rec_bb], dtype=np.int64)
    rec_heavy_idx = np.asarray([a["index"] for a in rec_heavy], dtype=np.int64)
    pep_heavy_idx = np.asarray([a["index"] for a in pep_heavy], dtype=np.int64)
    rec_heavy_reskeys = [(a["chain"], int(a["resseq"]), a["icode"], a["resname"]) for a in rec_heavy]

    ref_rec_bb, ref_pep_heavy, cutoff_sq = frames[0, rec_bb_idx], frames[0, pep_heavy_idx], contact_cutoff**2
    diff0 = frames[0, rec_heavy_idx][:, None, :] - ref_pep_heavy[None, :, :]
    native_res = {rec_heavy_reskeys[i] for i in np.flatnonzero(np.any(np.sum(diff0 * diff0, axis=2) <= cutoff_sq, axis=1))}

    pose_frames, rec_rmsds, lig_rmsds, recalls, min_dists, clash_frames = [], [], [], [], [], 0
    for f_idx in range(n_frames):
        mob_bb, mob_rec, mob_pep = frames[f_idx, rec_bb_idx], frames[f_idx, rec_heavy_idx], frames[f_idx, pep_heavy_idx]
        rec_rmsd = kabsch_align_and_rmsd(mob_bb, ref_rec_bb)
        lig_rmsd = kabsch_align_and_rmsd(mob_bb, ref_rec_bb, eval_mobile=mob_pep, eval_reference=ref_pep_heavy)
        diff_t = mob_rec[:, None, :] - mob_pep[None, :, :]
        dist_sq = np.sum(diff_t * diff_t, axis=2)
        min_d = float(np.sqrt(np.min(dist_sq)))
        contacts = int(np.count_nonzero(dist_sq <= cutoff_sq))
        clash = bool(min_d < clash_cutoff)
        clash_frames += int(clash)
        frame_res = {rec_heavy_reskeys[i] for i in np.flatnonzero(np.any(dist_sq <= cutoff_sq, axis=1))}
        recall = len(frame_res & native_res) / len(native_res) if native_res else 0.0
        rec_rmsds.append(rec_rmsd)
        lig_rmsds.append(lig_rmsd)
        recalls.append(recall)
        min_dists.append(min_d)
        pose_frames.append({
            "frame_index": f_idx, "receptor_rmsd_angstrom": rec_rmsd, "ligand_pose_rmsd_angstrom": lig_rmsd,
            "native_contact_recall": recall, "heavy_atom_contacts": contacts,
            "min_interchain_dist_angstrom": min_d, "has_severe_clash": clash,
        })

    half = n_frames // 2
    result: dict[str, Any] = {
        "ok": True,
        "scope": "md_pose_and_contact_persistence_only_not_experimental_affinity",
        "validator_eligible": has_measured,
        "validator_ineligibility_reason": None if has_measured else "missing_measured_thermodynamic_or_timing_observables",
        "missing_measured_observables": missing,
        "frame_count": n_frames, "atom_count": len(atoms),
        "receptor_backbone_atom_count": len(rec_bb), "receptor_heavy_atom_count": len(rec_heavy),
        "peptide_heavy_atom_count": len(pep_heavy), "native_contact_residue_count": len(native_res),
        "native_contact_residues": [
            {"chain": c, "resseq": rs, "icode": ic, "resname": rn} for c, rs, ic, rn in sorted(native_res)
        ],
        "contact_cutoff_angstrom": contact_cutoff, "clash_cutoff_angstrom": clash_cutoff,
        "mean_native_contact_persistence": float(np.mean(recalls)),
        "late_native_contact_persistence": float(np.mean(recalls[half:])),
        "mean_receptor_rmsd_angstrom": float(np.mean(rec_rmsds)),
        "late_ligand_pose_rmsd_angstrom": float(np.mean(lig_rmsds[half:])),
        "min_interchain_dist_overall_angstrom": float(np.min(min_dists)),
        "clash_frame_fraction": float(clash_frames / n_frames),
        "pose_frames": pose_frames,
    }
    if has_measured:
        assert r_times is not None and r_temps is not None and r_energies is not None
        result["segments"] = [
            {
                "time_ns": r_times[i], "temperature_k": r_temps[i],
                "potential_energy_kj_mol": r_energies[i], "receptor_rmsd_angstrom": rec_rmsds[i],
                "ligand_pose_rmsd_angstrom": lig_rmsds[i], "native_contact_persistence": recalls[i],
            }
            for i in range(n_frames)
        ]
    return result


def compute_md_persistence_metrics(
    topology_pdb: str | Path,
    trajectory_frames_angstrom: Sequence[Sequence[tuple[float, float, float]]],
    *,
    peptide_chains: Iterable[str],
    receptor_chains: Iterable[str] | None = None,
    times_ns: Sequence[float] | None = None,
    temperatures_k: Sequence[float] | None = None,
    potential_energies_kj_mol: Sequence[float] | None = None,
    contact_cutoff_angstrom: float = 4.5,
    clash_cutoff_angstrom: float = 2.0,
) -> dict[str, Any]:
    """Compute CPU-only receptor-aligned peptide pose & native-contact persistence."""
    return _compute_md_persistence_from_atoms(
        parse_pdb_atoms(topology_pdb), trajectory_frames_angstrom,
        peptide_chains=peptide_chains, receptor_chains=receptor_chains,
        times_ns=times_ns, temperatures_k=temperatures_k, potential_energies_kj_mol=potential_energies_kj_mol,
        contact_cutoff_angstrom=contact_cutoff_angstrom, clash_cutoff_angstrom=clash_cutoff_angstrom,
    )


def analyze_trajectory_persistence(
    topology_pdb: str | Path,
    trajectory_dcd: str | Path | None = None,
    *,
    peptide_chains: Iterable[str],
    receptor_chains: Iterable[str] | None = None,
    stride: int = 1,
    max_frames: int = 0,
    times_ns: Sequence[float] | None = None,
    temperatures_k: Sequence[float] | None = None,
    potential_energies_kj_mol: Sequence[float] | None = None,
    contact_cutoff_angstrom: float = 4.5,
    clash_cutoff_angstrom: float = 2.0,
) -> dict[str, Any]:
    """Load frames from a DCD file or multi-model PDB and run persistence analysis."""
    if not _is_strict_int(stride) or stride < 1:
        raise ValueError(f"invalid_stride: expected int >= 1 (got {stride!r})")
    if not _is_strict_int(max_frames) or max_frames < 0:
        raise ValueError(f"invalid_max_frames: expected int >= 0 (got {max_frames!r})")
    if trajectory_dcd is not None:
        atoms = parse_pdb_atoms(topology_pdb)
        if not atoms:
            raise ValueError("empty_topology_pdb: topology_pdb contains no ATOM/HETATM records")
        dcd = read_dcd_frames(trajectory_dcd, expected_n_atoms=len(atoms), stride=stride, max_frames=max_frames)
        frames, source_frames, frame_indices, source_kind = dcd["frames"], dcd["total_frames"], dcd["frame_indices"], "dcd"
    else:
        pdb_text, source_name, _ = _load_pdb_text(topology_pdb)
        parsed = _parse_pdb_text(pdb_text, source_name, strict_resseq=True)
        atoms, all_frames = parsed["atoms"], parsed["frames"]
        source_frames = len(all_frames)
        frame_indices = list(range(0, source_frames, stride))[:max_frames] if max_frames > 0 else list(range(0, source_frames, stride))
        frames, source_kind = [all_frames[i] for i in frame_indices], "multimodel_pdb"

    metrics = _compute_md_persistence_from_atoms(
        atoms, frames, peptide_chains=peptide_chains, receptor_chains=receptor_chains,
        times_ns=times_ns, temperatures_k=temperatures_k, potential_energies_kj_mol=potential_energies_kj_mol,
        contact_cutoff_angstrom=contact_cutoff_angstrom, clash_cutoff_angstrom=clash_cutoff_angstrom,
    )
    metrics.update({"trajectory_source": source_kind, "source_frames": source_frames, "stride": stride, "frame_indices": frame_indices})
    return metrics


# ---------------------------------------------------------------------------
# 4. Self-Contained Offline Mol* 5.13.0 HTML Viewer Exporter
# ---------------------------------------------------------------------------
def _compress_index_ranges(indices: Sequence[int]) -> list[list[int]]:
    if not indices:
        return []
    ranges, start, prev = [], indices[0], indices[0]
    for idx in indices[1:]:
        if idx == prev + 1:
            prev = idx
        else:
            ranges.append([start, prev])
            start = prev = idx
    ranges.append([start, prev])
    return ranges


def _classify_displayed_components(atoms: Sequence[dict[str, Any]], kept_indices: Sequence[int]) -> dict[str, list[list[int]]]:
    groups: dict[tuple[Any, ...], list[tuple[int, dict[str, Any]]]] = {}
    for disp_idx, atom in enumerate(atoms[i] for i in kept_indices):
        groups.setdefault(_residue_group_key(atom, disp_idx), []).append((disp_idx, atom))
    buckets: dict[str, list[int]] = {"polymer": [], "peptide_sticks": [], "lipid": [], "ion": [], "water": [], "other": []}
    poly_res: dict[str, set[tuple[Any, ...]]] = {}
    poly_atoms: dict[str, list[int]] = {}
    for key, entries in groups.items():
        grp = [a for _, a in entries]
        rn = str(grp[0].get("resname", "")).strip().upper()
        if rn in WATER_RESNAMES:
            cat = "water"
        elif _is_monoatomic_ion_group(grp):
            cat = "ion"
        elif rn in _PROTEIN_RESNAMES or rn in _NUCLEIC_RESNAMES:
            cat = "polymer"
            ch = str(grp[0].get("chain", grp[0].get("chain_id", "")))
            poly_res.setdefault(ch, set()).add(key)
            poly_atoms.setdefault(ch, []).extend(i for i, _ in entries)
        elif rn in _LIPID_RESNAMES:
            cat = "lipid"
        else:
            cat = "other"
        buckets[cat].extend(i for i, _ in entries)
    for ch, residues in poly_res.items():
        if len(residues) <= 25:
            buckets["peptide_sticks"].extend(poly_atoms[ch])
    return {k: _compress_index_ranges(sorted(v)) for k, v in buckets.items() if v}


def _data_script_block(element_id: str, mime: str, text: str) -> str:
    return f'<script type="{mime}" id="{element_id}">{text.replace("<", "\\u003c")}</script>'


_VIEWER_CSS: str = (
    "html,body{margin:0;height:100%;background:#fff;color:#1b2d27;font:14px system-ui,-apple-system,sans-serif}"
    "body{display:flex;flex-direction:column}header{padding:10px 16px;border-bottom:1px solid #d9e3de;background:#f8fbf9}"
    ".heading{display:flex;align-items:center;gap:12px;flex-wrap:wrap}.brand{font-size:16px;font-weight:700}"
    ".brand span{font-weight:400;color:#4d6a5f}.badge{font-size:12px;padding:2px 8px;border-radius:999px;background:#e6f2ec;color:#155c3c}"
    "#files{color:#365047;overflow-wrap:anywhere;font-size:13px}#status{margin-top:5px;font-size:13px;color:#4d6a5f}"
    "#status.error{color:#a72121;white-space:pre-wrap}#playback{display:flex;align-items:center;gap:8px;margin-top:8px;flex-wrap:wrap}"
    "#playback[hidden]{display:none}button,select{border:1px solid #b7ccc0;border-radius:5px;padding:5px 10px;background:#fff;cursor:pointer;font:inherit}"
    "button:disabled,select:disabled{opacity:.5;cursor:default}#frame{flex:1;min-width:120px;accent-color:#16794c}"
    "#frame-label{white-space:nowrap;font-variant-numeric:tabular-nums;font-size:13px}#viewer{position:relative;flex:1;min-height:360px}\n"
)

_VIEWER_JS: str = """\
'use strict';
async function startPepPilotMolstar() {
  const el = id => document.getElementById(id);
  let playing = false, timer = null, epoch = 0, current = 0, coordNode = null, viewer = null;
  const pause = () => { playing = false; epoch++; if (timer !== null) { clearTimeout(timer); timer = null; } const b = el('play'); if (b) b.textContent = 'Play'; };
  const fail = err => {
    pause(); const st = el('status'); st.className = 'error';
    st.textContent = 'Unable to display structure: ' + (err && err.message ? err.message : String(err));
    const nav = el('playback'); if (nav) for (const c of nav.querySelectorAll('button,input,select')) c.disabled = true;
  };
  const decodeB64 = b64 => { const r = atob(b64.replace(/\\\\u003c/g, '<').trim()), o = new Uint8Array(r.length); for (let i = 0; i < r.length; i++) o[i] = r.charCodeAt(i); return o; };
  const expand = rs => { const a = []; for (const p of rs || []) for (let i = p[0]; i <= p[1]; i++) a.push(i); return a; };
  try {
    const meta = JSON.parse(el('peppilot-meta').textContent);
    const pdbText = el('peppilot-pdb').textContent.replace(/\\\\u003c/g, '<');
    const n = meta.displayed_atoms, fc = meta.displayed_frames, bytes = decodeB64(el('peppilot-frames-b64').textContent);
    if (bytes.length !== n * 12 * fc) throw new Error('Embedded coordinates length mismatch.');
    const xyz = new Float32Array(bytes.buffer, bytes.byteOffset, bytes.length / 4);
    const frameAt = i => ({ elementCount: n, time: { value: i, unit: 'step' }, xyzOrdering: { isIdentity: true }, x: xyz.subarray(i*n*3, i*n*3+n), y: xyz.subarray(i*n*3+n, i*n*3+2*n), z: xyz.subarray(i*n*3+2*n, i*n*3+3*n) });
    if (typeof molstar === 'undefined') throw new Error('Mol* ' + meta.molstar_version + ' did not load from CDN.');
    el('status').textContent = 'Initializing Mol* viewer...';
    viewer = await molstar.Viewer.create('viewer', { extensions: [], customFormats: [], layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowLeftPanel: false, layoutShowLog: false, viewportShowExpand: false, viewportShowAnimation: false, viewportShowTrajectoryControls: false, volumeStreamingDisabled: true, viewportBackgroundColor: '#ffffff' });
    if (!viewer.plugin.canvas3d) throw new Error('WebGL is unavailable in this browser.');
    const plugin = viewer.plugin; plugin.canvas3d.setProps({ camera: { mode: 'orthographic' } });
    const data = await plugin.builders.data.rawData({ data: pdbText, label: meta.structure_name || 'structure.pdb' });
    const traj = await plugin.builders.structure.parseTrajectory(data, 'pdb'), builder = plugin.builders.structure;
    const model = await builder.createModel(traj), structure = await builder.createStructure(model, { name: 'model', params: {} });
    if (!model || !model.obj || !structure || !structure.obj) throw new Error('Mol* failed to build structure.');
    if (model.obj.data.atomicHierarchy.atoms._rowCount !== n) throw new Error('Mol* atom count mismatch.');
    const idxExpr = ids => ({ head: { name: 'structure-query.generator.atom-groups' }, args: { 'atom-test': { head: { name: 'core.set.has' }, args: [{ head: { name: 'core.type.set' }, args: ids }, { head: { name: 'structure-query.atom-property.core.source-index' }, args: [] }] } } });
    const reprMap = {
      polymer: { type: 'cartoon', color: 'chain-id' },
      peptide_sticks: { type: 'ball-and-stick', typeParams: { sizeFactor: 0.18 }, color: 'element-symbol' },
      lipid: { type: 'ball-and-stick', typeParams: { sizeFactor: 0.15 }, color: 'element-symbol' },
      ion: { type: 'spacefill', typeParams: { sizeFactor: 0.5 }, color: 'element-symbol' },
      water: { type: 'gaussian-surface', typeParams: { alpha: 0.22, resolution: 2, ignoreHydrogens: true }, color: 'uniform', colorParams: { value: 0x87ceeb } },
      other: { type: 'ball-and-stick', color: 'element-symbol' }
    };
    let added = false;
    for (const [kind, ranges] of Object.entries(meta.component_ranges || {})) {
      const ids = expand(ranges); if (!ids.length || !reprMap[kind]) continue;
      const comp = await builder.tryCreateComponentFromExpression(structure, idxExpr(ids), 'peppilot-' + kind, { label: kind });
      if (comp) { await builder.representation.addRepresentation(comp, reprMap[kind]); added = true; }
    }
    if (!added) await builder.representation.addRepresentation(structure, { type: 'ball-and-stick', color: 'element-symbol' });
    if (meta.has_unit_cell && fc === 1) await builder.tryCreateUnitcell(model);
    if (fc > 1) coordNode = await plugin.build().to(model).insert(molstar.lib.plugin.StateTransforms.Model.ModelWithCoordinates, { frameIndex: 0, frameCount: fc, atomicCoordinateFrame: frameAt(0) }).commit();
    const stride = meta.stride || 1;
    const show = () => { el('frame').value = String(current + 1); el('frame-label').textContent = (current + 1) + ' / ' + fc + ' (source ' + (current * stride + 1) + ')'; };
    el('status').textContent = n.toLocaleString() + ' atoms · ' + fc.toLocaleString() + ' frame' + (fc === 1 ? '' : 's') + ' · Drag to rotate, scroll to zoom';
    el('playback').hidden = fc <= 1;
    if (fc <= 1) { window.addEventListener('pagehide', () => viewer.dispose()); return; }
    let pending = null, updating = null;
    const seek = idx => {
      pending = ((idx % fc) + fc) % fc;
      if (!updating) updating = (async () => { try { while (pending !== null) { const nx = pending; pending = null; await plugin.build().to(coordNode).update({ frameIndex: nx, frameCount: fc, atomicCoordinateFrame: frameAt(nx) }).commit(); current = nx; show(); } } finally { updating = null; } })();
      return updating;
    };
    const tick = async run => {
      if (!playing || run !== epoch) return;
      const t0 = performance.now(); try { await seek(current + 1); } catch (e) { fail(e); return; }
      const iv = 1000 / Math.max(1, Number(el('speed').value || 20));
      if (playing && run === epoch) timer = setTimeout(() => tick(run), Math.max(0, iv - (performance.now() - t0)));
    };
    el('play').onclick = () => { if (playing) pause(); else { playing = true; el('play').textContent = 'Pause'; tick(++epoch); } };
    const move = async idx => { pause(); try { await seek(idx); } catch (e) { fail(e); } };
    el('previous').onclick = () => move(current - 1); el('next').onclick = () => move(current + 1);
    el('frame').oninput = evt => move(Number(evt.target.value) - 1); el('frame').max = String(fc); show();
    document.addEventListener('visibilitychange', () => { if (document.hidden) pause(); });
    window.addEventListener('pagehide', () => { pause(); viewer.dispose(); });
  } catch (err) { fail(err); }
}
if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', startPepPilotMolstar); else startPepPilotMolstar();
"""


def _render_molstar_html(meta: dict[str, Any], filtered_pdb: str, frames_b64: str) -> str:
    src_label = f"{meta['structure_name']} + {meta['trajectory_name']}" if meta["trajectory_name"] else meta["structure_name"]
    badge = html.escape(
        f"stage: {meta['stage']} · {meta['displayed_atoms']:,}/{meta['total_atoms']:,} atoms · "
        f"{meta['displayed_frames']:,}/{meta['source_frames']:,} frames (stride {meta['stride']})", quote=True,
    )
    meta_json = json.dumps(meta, separators=(",", ":"))
    safe_js = _VIEWER_JS.replace("</script", "<\\/script")
    return "".join([
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n',
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n',
        f"<title>{html.escape(meta['title'], quote=True)}</title>\n",
        f'<link rel="stylesheet" href="{MOLSTAR_CDN_CSS_URL}" integrity="{MOLSTAR_CSS_SRI}" crossorigin="anonymous">\n',
        f"<style>\n{_VIEWER_CSS}</style>\n</head>\n<body>\n<header>\n",
        f'  <div class="heading"><span class="brand">PepPilot <span>Mol*</span></span><span class="badge">{badge}</span><span id="files">{html.escape(src_label, quote=True)}</span></div>\n',
        '  <div id="status" role="status">Loading Mol* viewer...</div>\n',
        '  <nav id="playback" aria-label="Trajectory playback" hidden>\n',
        '    <button id="previous" type="button" aria-label="Previous frame">&#9664;</button>'
        '<button id="play" type="button">Play</button>'
        '<button id="next" type="button" aria-label="Next frame">&#9654;</button>\n',
        f'    <input id="frame" type="range" min="1" max="{max(1, meta["displayed_frames"])}" value="1" aria-label="Trajectory frame">'
        '<output id="frame-label" for="frame"></output>'
        '<label for="speed">Speed <select id="speed"><option value="10">10 fps</option><option value="20" selected>20 fps</option><option value="30">30 fps</option><option value="60">60 fps</option></select></label>\n',
        '  </nav>\n</header>\n<main id="viewer" aria-label="3D molecular structure"></main>\n',
        _data_script_block("peppilot-meta", "application/json", meta_json), "\n",
        _data_script_block("peppilot-pdb", "text/plain", filtered_pdb), "\n",
        _data_script_block("peppilot-frames-b64", "application/octet-stream", frames_b64), "\n",
        f'<script src="{MOLSTAR_CDN_JS_URL}" integrity="{MOLSTAR_JS_SRI}" crossorigin="anonymous"></script>\n',
        f"<script>\n{safe_js}</script>\n</body>\n</html>\n",
    ])


def _pack_planar_frames_b64(
    planar_frames: Sequence[tuple[Sequence[float], Sequence[float], Sequence[float]]], n_atoms: int
) -> str:
    packer = struct.Struct(f"<{n_atoms}f")
    chunks = [p for xs, ys, zs in planar_frames for p in (packer.pack(*xs), packer.pack(*ys), packer.pack(*zs))]
    return base64.b64encode(b"".join(chunks)).decode("ascii")


def export_molstar_html(
    structure_pdb: str | Path,
    *,
    trajectory_dcd: str | Path | None = None,
    output_html: str | Path | None = None,
    stage: str = "auto",
    strip_water: bool | None = None,
    strip_ions: bool | None = None,
    max_frames: int = 250,
    max_bytes: int = 8_000_000,
    title: str | None = None,
) -> dict[str, Any]:
    """Export a self-contained HTML5 Mol* 5.13.0 viewer for a PDB complex or MD trajectory."""
    if not isinstance(stage, str) or stage not in VALID_STAGES:
        raise ValueError(f"invalid_stage: expected one of {sorted(VALID_STAGES)}, got {stage!r}")
    if not _is_strict_int(max_frames) or max_frames < 0:
        raise ValueError(f"invalid_max_frames: expected int >= 0 (got {max_frames!r})")
    if not _is_strict_int(max_bytes) or max_bytes < 1024:
        raise ValueError(f"invalid_max_bytes: expected int >= 1024 (got {max_bytes!r})")
    if (strip_water is not None and not isinstance(strip_water, bool)) or (strip_ions is not None and not isinstance(strip_ions, bool)):
        raise ValueError("invalid_strip_flags: strip_water and strip_ions must be bool or None")

    pdb_text, structure_name, pdb_resolved = _load_pdb_text(structure_pdb)
    parsed_pdb = _parse_pdb_text(pdb_text, structure_name)
    total_atoms: int = parsed_pdb["n_atoms"]

    dcd_resolved = Path(trajectory_dcd).expanduser().resolve() if trajectory_dcd is not None else None
    dcd_header = _inspect_dcd_header(dcd_resolved, expected_n_atoms=total_atoms) if dcd_resolved is not None else None
    traj_name = dcd_resolved.name if dcd_resolved is not None else None
    out_resolved = Path(output_html).expanduser().resolve() if output_html is not None else None
    if out_resolved is not None and out_resolved in {p for p in (pdb_resolved, dcd_resolved) if p is not None}:
        raise ValueError("output_overwrites_input: output_html must not overwrite input files")

    source_frames = dcd_header["total_frames"] if dcd_header is not None else parsed_pdb["n_models"]
    resolved_stage = ("prod" if (trajectory_dcd is not None or source_frames > 1) else "prep") if stage == "auto" else stage
    kept = filter_solute_atoms(
        parsed_pdb["atoms"],
        strip_water=(resolved_stage == "prod") if strip_water is None else strip_water,
        strip_ions=(resolved_stage == "prod") if strip_ions is None else strip_ions,
    )
    displayed_atoms = len(kept)
    comp_ranges = _classify_displayed_components(parsed_pdb["atoms"], kept)

    if dcd_header is not None:
        _, f0_planar, f0_ucs = _stream_dcd_planar_frames(dcd_header, stride=1, max_frames=1, kept_indices=kept)
        frame0_coords, display_uc = list(zip(*f0_planar[0], strict=True)), f0_ucs[0] or parsed_pdb["unit_cell"]
    else:
        frame0_coords, display_uc = [parsed_pdb["frames"][0][i] for i in kept], parsed_pdb["unit_cell"]

    filtered_pdb = build_filtered_pdb(parsed_pdb, kept, frame_coords=frame0_coords, unit_cell=display_uc)
    resolved_title = title if title is not None else f"{Path(traj_name or structure_name).stem} ({resolved_stage}) - PepPilot Mol*"
    base_meta: dict[str, Any] = {
        "title": resolved_title, "stage": resolved_stage, "structure_name": structure_name,
        "trajectory_name": traj_name, "total_atoms": total_atoms, "displayed_atoms": displayed_atoms,
        "source_frames": source_frames, "has_unit_cell": display_uc is not None,
        "molstar_version": MOLSTAR_VERSION, "component_ranges": comp_ranges,
    }

    b64_per_frame = 16 * displayed_atoms
    shell_bytes = len(_render_molstar_html({**base_meta, "displayed_frames": source_frames, "stride": source_frames}, filtered_pdb, "").encode("utf-8"))
    max_by_bytes = (max_bytes - shell_bytes) // b64_per_frame if max_bytes > shell_bytes else 0
    if max_by_bytes < 1:
        raise ValueError(f"molstar_byte_budget_exceeded: 1 frame requires {shell_bytes + b64_per_frame} > {max_bytes}")

    target_max = max_by_bytes if max_frames == 0 else min(max_frames, max_by_bytes)
    while True:
        stride = 1 if source_frames <= target_max else math.ceil(source_frames / target_max)
        if dcd_header is not None:
            retained, planar, _ = _stream_dcd_planar_frames(dcd_header, stride=stride, max_frames=target_max, kept_indices=kept)
            frames_b64 = _pack_planar_frames_b64(planar, displayed_atoms)
        else:
            retained = list(range(0, source_frames, stride))[:target_max]
            frames_b64 = _pack_planar_frames_b64(
                [([parsed_pdb["frames"][fi][i][0] for i in kept], [parsed_pdb["frames"][fi][i][1] for i in kept], [parsed_pdb["frames"][fi][i][2] for i in kept]) for fi in retained],
                displayed_atoms,
            )
        displayed_frames = len(retained)
        html_text = _render_molstar_html({**base_meta, "displayed_frames": displayed_frames, "stride": stride}, filtered_pdb, frames_b64)
        html_raw = html_text.encode("utf-8")
        if len(html_raw) <= max_bytes:
            break
        if target_max <= 1:
            raise ValueError(f"molstar_byte_budget_exceeded: 1 frame requires {len(html_raw)} > {max_bytes}")
        target_max -= 1

    output_str = str(_atomic_write_bytes(out_resolved, html_raw)) if out_resolved is not None else None
    result: dict[str, Any] = {
        "ok": True, "output_html": output_str, "html_sha256": hashlib.sha256(html_raw).hexdigest(),
        "html_bytes": len(html_raw), "stage": resolved_stage, "total_atoms": total_atoms,
        "displayed_atoms": displayed_atoms, "source_frames": source_frames,
        "displayed_frames": displayed_frames, "stride": stride,
        "molstar_version": MOLSTAR_VERSION, "data_privacy_warning": DATA_PRIVACY_WARNING,
    }
    if out_resolved is None:
        result["html"] = html_text
    return result
