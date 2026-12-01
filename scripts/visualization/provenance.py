"""Bind both views to the exact PLIP master, complex and ligand site."""
import hashlib
import json
from pathlib import Path


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_source(master_path, complex_path):
    master = json.loads(Path(master_path).read_text(encoding="utf-8"))
    rows = master["interactions"]
    ids = [row["interaction_id"] for row in rows]
    if (master["source"] != "PLIP" or master["interaction_count"] != len(rows)
            or not all(ids) or len(set(ids)) != len(ids)):
        raise ValueError("Invalid PLIP master source, record count or interaction IDs")
    identity = {"master_sha256": digest(master_path), "complex_sha256": digest(complex_path),
                "ligand_site": master["ligand_site"]}
    recorded = master.get("complex_sha256")
    if recorded is not None and recorded != identity["complex_sha256"]:
        raise ValueError("Complex was changed after the PLIP master was written")
    return master, identity


def contact_record(row):
    fields = ("interaction_id", "interaction_type", "protein_chain",
              "protein_residue_name", "protein_residue_number", "distance")
    return {key: row.get(key) for key in fields}


def compare_views(master, identity, two_d, three_d):
    expected = {row["interaction_id"]: contact_record(row) for row in master["interactions"]}
    checks = {"same_master_pose_and_site": two_d.get("identity") == three_d.get("identity") == identity,
              "saved_pymol_geometry_and_pose": bool(three_d.get("success")),
              "all_export_formats_valid": bool(two_d.get("success"))}
    views = {}
    for name, records in [("2d", two_d.get("records", [])), ("3d", three_d.get("records", []))]:
        by_id = {row["interaction_id"]: row for row in records}
        views[name] = by_id
        checks[name + "_ids_types_residues_and_distances"] = (
            len(records) == len(by_id) and {key: contact_record(row) for key, row in by_id.items()} == expected)
    checks["all_2d_decisions_explained"] = all(
        (row["status"] == "displayed" and row.get("anchor_type"))
        or (row["status"] == "hidden" and row.get("reason"))
        or (row["status"] == "summarized" and row.get("reason") and
            views["2d"].get(row.get("representative_id"), {}).get("status") == "displayed" and
            all(row.get(field) == views["2d"][row["representative_id"]].get(field)
                for field in ("interaction_type", "protein_chain", "protein_residue_name", "protein_residue_number")))
        for row in views["2d"].values())
    checks["at_least_one_mapped_contact_when_present"] = (
        not expected or any(row["status"] == "displayed" for row in views["2d"].values()))
    checks["saved_distances_agree_with_plip"] = all(
        row["distance"] is None or (row.get("saved_segment_lengths_A") and
                                   abs(min(row["saved_segment_lengths_A"]) - row["distance"]) <= .025)
        for row in views["3d"].values())
    rows = [{**row, "2d": views["2d"].get(key), "3d": views["3d"].get(key)}
            for key, row in expected.items()]
    return {"success": all(checks.values()), "identity": identity, "checks": checks, "interactions": rows}
