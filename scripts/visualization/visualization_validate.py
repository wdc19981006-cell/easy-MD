#!/usr/bin/env python
"""Validate the saved PyMOL objects and their actual PLIP distance geometry."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from visualization.provenance import contact_record, digest, read_source

RUNNER = r'''
import json
import math
import sys
from pathlib import Path
from pymol import cmd
scene_dir, master_path, pse_path, complex_path = sys.argv[1:]
sys.path.insert(0, scene_dir)
from scene import (DASH_SETTINGS, PALETTES, contact_residues, resolve_objects, check_editability,
                   segments_by_id, segment_indices, measurement_segments, scene_atom_indices)
master = json.loads(Path(master_path).read_text(encoding="utf-8"))
cmd.load(pse_path, partial=0)
objects = cmd.get_names("objects")
names, contract = resolve_objects(cmd)
expected = segments_by_id(master)
segments = measurement_segments(cmd, names["Interactions"])
flat = [segment for parts in expected.values() for segment in parts]
indices = segment_indices(flat, segments) if len(flat) == len(segments) else None
saved_ids = getattr(cmd.get_session().get("session"), "easy_md_plip_ids", None)
assignments = {}
if indices is not None:
    offset = 0
    for key, parts in expected.items():
        assignments[key] = indices[offset:offset + len(parts)]
        offset += len(parts)
settings = {key: cmd.get_setting_float(key, names["Interactions"]) for key in DASH_SETTINGS} if segments else {
    key: cmd.get_setting_float(key) for key in DASH_SETTINGS
}
checks = {
    "four_objects_only": set(objects) == set(names.values()) and not cmd.get_names("selections"),
    "interactions_match_plip_geometry": indices is not None,
    "interaction_ids_bound_to_segments": (
        (saved_ids is None and master.get("schema_version", 1) < 2)
        or (isinstance(saved_ids, list) and len(saved_ids) == len(segments) and indices is not None
            and all(saved_ids[position] == key for key, positions in assignments.items() for position in positions))),
    "dash_settings_match": all(math.isclose(settings[key], value, abs_tol=1e-6)
                               for key, value in DASH_SETTINGS.items()),
}
residues = []
if checks["four_objects_only"]:
    residues = sorted({(atom.chain, atom.resi, atom.resn)
                       for atom in cmd.get_model(names["Contact_Residues"]).atom})
    checks["structure_objects_valid"] = (
        cmd.get_type(names["Protein"]) == cmd.get_type(names["Ligand"]) == "object:molecule"
        and cmd.count_atoms(names["Protein"]) > 0 and cmd.count_atoms(names["Ligand"]) > 0
        and all(any(chain == c and resi == r and (not resn or resn == n)
                    for c, r, n in residues) for chain, resi, resn in contact_residues(master))
    )
    if complex_path:
        cmd.load(complex_path, "_reference")
        ligand, contacts = scene_atom_indices(cmd, master, "_reference")
        checks["structure_objects_valid"] &= (
            cmd.count_atoms(names["Ligand"]) == len(ligand)
            and cmd.count_atoms(names["Contact_Residues"]) == len(contacts)
            and cmd.count_atoms(names["Protein"]) + len(ligand) == cmd.count_atoms("_reference")
        )
        def fingerprint(atoms):
            return sorted((a.chain, a.resi, a.resn, a.name, a.alt, tuple(round(v, 3) for v in a.coord))
                          for a in atoms)
        ligand_indices = set(ligand)
        original = [a for a in cmd.get_model("_reference").atom if a.index in ligand_indices]
        checks["ligand_pose_and_site_match"] = fingerprint(cmd.get_model(names["Ligand"]).atom) == fingerprint(original)
else:
    checks["structure_objects_valid"] = False
lengths = [round(math.dist(a, b), 4) for a, b in segments]
editability = None
if contract is not None:
    editability = check_editability(cmd, names)
    checks["native_menu_editability"] = all(editability.values())
    palette = PALETTES.get(contract.get("palette"))
    checks["scene_palette_matches"] = palette is not None and palette == contract.get("colors")
    if palette:
        for role, color in [("Protein", "protein"), ("Contact_Residues", "contacts"), ("Ligand", "ligand")]:
            indices = []
            selection = names[role] + (" and elem C" if role != "Protein" else "")
            cmd.iterate(selection, "indices.append(color)", space={"indices": indices})
            expected_color = tuple(int(palette[color][i:i+2], 16)/255 for i in (0, 2, 4))
            checks["scene_palette_matches"] &= all(
                all(abs(a-b) < 1e-5 for a,b in zip(cmd.get_color_tuple(index), expected_color)) for index in indices)
print(json.dumps({"objects": objects, "segment_count": len(segments), "checks": checks, "assignments": assignments,
                  "segment_lengths": lengths,
                  "object_roles": names, "scene_contract": contract, "editability": editability,
                  "id_binding": "session" if saved_ids is not None else "legacy_geometry",
                  "dash_settings": settings, "contact_residues": residues}))
'''


def validate(
    master_path: Path,
    pse_path: Path,
    pml_path: Path,
    pymol_python: str,
    min_pse_bytes: int = 1024,
    timeout: int = 120,
    *,
    complex_pdb: Path | None = None,
) -> dict[str, object]:
    if complex_pdb is not None:
        master, identity = read_source(master_path, complex_pdb)
    else:
        master, identity = json.loads(master_path.read_text(encoding="utf-8")), None
    expected = int(master.get("interaction_count", 0))
    details: dict[str, object] = {}
    error = None
    try:
        process = subprocess.run(
            [pymol_python, "-B", "-c", RUNNER, str(Path(__file__).resolve().parent),
             str(master_path.resolve()), str(pse_path.resolve()),
             str(complex_pdb.resolve()) if complex_pdb else ""], capture_output=True, encoding="utf-8", errors="replace",
            env={**os.environ, "PYTHONIOENCODING": "utf-8"},
            timeout=timeout, cwd=str(pse_path.parent),
        )
        if process.returncode != 0:
            error = process.stderr[-2000:] or f"PyMOL validation exited {process.returncode}"
        else:
            details = json.loads(process.stdout.splitlines()[-1])
    except Exception as exc:
        error = str(exc)
    pse_size = pse_path.stat().st_size if pse_path.is_file() else 0
    assignments = details.get("assignments", {})
    checks = {
        "pml_exists_nonempty": pml_path.is_file() and pml_path.stat().st_size > 0,
        "pse_size_valid": pse_size >= min_pse_bytes,
        "master_count_valid": expected == len(master["interactions"]),
        "session_readable": bool(details) and error is None,
        **details.get("checks", {}),
    }
    return {
        "success": all(checks.values()),
        "expected_interaction_count": expected,
        "rendered_segment_count": details.get("segment_count"),
        "dash_settings": details.get("dash_settings", {}),
        "contact_residues": details.get("contact_residues", []),
        "pse_bytes": pse_size,
        "checks": checks,
        "pymol_objects": details.get("objects", []),
        "object_roles": details.get("object_roles", {}),
        "scene_contract": details.get("scene_contract"),
        "editability": details.get("editability"),
        "identity": identity,
        "pse_sha256": digest(pse_path) if pse_size else None,
        "id_binding": details.get("id_binding"),
        "records": [{**contact_record(row),
                     "status": "displayed" if row["interaction_id"] in assignments else "unverified",
                     "saved_segment_indices": assignments.get(row["interaction_id"], []),
                     "saved_segment_lengths_A": [details["segment_lengths"][i]
                                                 for i in assignments.get(row["interaction_id"], [])],
                     "reason": None if row["interaction_id"] in assignments else "No verified saved measurement"}
                    for row in master["interactions"]],
        "error": error,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--master", required=True)
    parser.add_argument("--pse", required=True)
    parser.add_argument("--pml", required=True)
    parser.add_argument("--pymol-python", required=True)
    parser.add_argument("--min-pse-bytes", type=int, default=1024)
    parser.add_argument("--metadata")
    args = parser.parse_args()
    result = validate(
        Path(args.master).resolve(), Path(args.pse).resolve(),
        Path(args.pml).resolve(), args.pymol_python, args.min_pse_bytes,
    )
    if args.metadata:
        Path(args.metadata).write_text(
            json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0 if result["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
