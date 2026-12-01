#!/usr/bin/env python
"""Render the PLIP master using RDKit and a single editable SVG layout."""
from __future__ import annotations

import argparse
import copy
import json
import math
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

from analysis.interaction_report import DISPLAY
from common import atomic_write_json
from visualization.provenance import contact_record, digest, read_source

SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
COLORS = dict(zip(DISPLAY, ("#1765a3", "#71603e", "#bd3b35", "#7043a7",
                           "#a2670c", "#127c7d", "#4676a3", "#5c6476")))
FORMATS = ("svg", "pdf", "png")
DEFAULT_STYLE = "reference-circles"
STYLES = (DEFAULT_STYLE, "ligplot-inspired", "standard")
# Stroke and fill from the residue-circle template. Keep each PLIP type distinct.
CIRCLES = {
    "hydrogen_bond": ("#42BC55", "#D3EEC5"), "hydrophobic": ("#B3D98D", "#E4EED6"),
    "salt_bridge": ("#F0B64F", "#F9E7BE"), "pi_stacking": ("#CD87C4", "#EFDCF0"),
    "pi_cation": ("#E5B75C", "#F8E9C7"), "halogen_bond": ("#83C8C9", "#D9EEEE"),
    "water_bridge": ("#86BCD9", "#DCEBF4"), "metal_coordination": ("#AF91D0", "#E8DFF1"),
}


def _svg(parent, tag, text=None, **attributes):
    element = ET.SubElement(parent, f"{{{SVG}}}{tag}", {key.replace("_", "-"): str(value)
                                                     for key, value in attributes.items()})
    element.text = text
    return element


def _atoms(lines):
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            yield int(line[6:11]), line, tuple(float(line[i:i + 8]) for i in (30, 38, 46))


def build_atom_map(complex_path, pose_path, site, sdf_path):
    """Use PDB identity/coordinates and pose connectivity, then apply SDF bond orders."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    complex_atoms = {i: (line, point) for i, line, point in _atoms(
        complex_path.read_text(encoding="utf-8").splitlines())
        if (line[17:20].strip(), line[21:22].strip(), line[22:27].strip()) ==
        (site["resname"], site["chain"], str(site["residue_number"]))}
    pose_lines = pose_path.read_text(encoding="utf-8").splitlines()
    pose_to_site = {}
    for serial, line, point in _atoms(pose_lines):
        matches = [i for i, (other, xyz) in complex_atoms.items()
                   if line[76:78].strip().upper() == other[76:78].strip().upper()
                   and math.dist(point, xyz) <= .002]
        if len(matches) != 1:
            raise ValueError(f"Cannot bind pose atom {serial} uniquely to the PLIP ligand site")
        pose_to_site[serial] = matches[0]
    if not complex_atoms or set(pose_to_site.values()) != set(complex_atoms) or len(pose_to_site) != len(complex_atoms):
        raise ValueError("Pose/PLIP ligand atom inventories differ")
    connectivity = []
    for line in pose_lines:
        if line.startswith("CONECT"):
            serials = [int(line[i:i + 5]) for i in range(6, len(line), 5) if line[i:i + 5].strip()]
            if len(serials) > 1 and all(i in pose_to_site for i in serials):
                connectivity.append("CONECT" + "".join(f"{pose_to_site[i]:5d}" for i in serials))
    block = "\n".join([line for line, _ in complex_atoms.values()] + connectivity + ["END", ""])
    pose = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False, proximityBonding=not connectivity)
    if pose is None or pose.GetNumAtoms() != len(complex_atoms):
        raise ValueError("RDKit did not load the exact PLIP ligand atom inventory")
    heavy = Chem.RemoveHs(pose, sanitize=False)
    # Some Windows RDKit builds cannot open a non-ASCII filename through the C++ API.
    with sdf_path.open("rb") as stream:
        template = next(Chem.ForwardSDMolSupplier(stream, removeHs=True), None)
    if template is None or heavy.GetNumAtoms() != template.GetNumAtoms() or heavy.GetNumBonds() != template.GetNumBonds():
        raise ValueError("Pose and SDF template have different heavy-atom topology")
    molecule = AllChem.AssignBondOrdersFromTemplate(template, heavy)
    # Preserve stereochemical meaning from the docked 3D geometry.
    Chem.AssignStereochemistryFrom3D(molecule)
    mapping = {a.GetPDBResidueInfo().GetSerialNumber(): a.GetIdx() for a in molecule.GetAtoms()}
    return molecule, mapping, complex_atoms


def draw_ligand(molecule, width, height, *, circles=False):
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    rdDepictor.Compute2DCoords(molecule)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height, -1, -1, True)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.bondLineWidth = 1.25 if molecule.GetNumAtoms() > 120 else 2
    options.addStereoAnnotation = True
    options.padding = .08
    if circles:
        options.padding = .14
        options.updateAtomPalette({6: (.39,.41,.43), 8: (.84,.23,.24), 7: (.26,.34,.72),
                                   16: (.73,.57,.19), 15: (.80,.45,.16)})
    drawer.DrawMolecule(molecule)
    positions = [(pt.x, pt.y) for pt in (drawer.GetDrawCoords(i) for i in range(molecule.GetNumAtoms()))]
    drawer.FinishDrawing()
    drawing = ET.fromstring(drawer.GetDrawingText())
    return drawing, positions


def _coordinate_matches(row, mapping, atoms):
    xyz = row.get("ligand_coordinate")
    if xyz is None or len(xyz) != 3:
        return []
    return [i for i in mapping if math.dist(atoms[i][1], xyz) <= .025]


def verified_serial_offset(rows, mapping, atoms):
    """Detect a legacy serial shift only with corroborating exact atom coordinates."""
    offsets = []
    for row in rows:
        serials = row.get("ligand_atom_serials") or []
        if len(serials) == 1 and not any((row.get(key) or {}).get("ligand")
                                         for key in ("ring_center", "charge_center")):
            matches = _coordinate_matches(row, mapping, atoms)
            if len(matches) == 1:
                offsets.append(matches[0] - serials[0])
    return offsets[0] if len(offsets) >= 2 and len(set(offsets)) == 1 else 0


def mapped_anchor(row, mapping, atoms, serial_offset=0):
    """Return the atom or projected PLIP group members; reject ambiguous anchors."""
    ring = (row.get("ring_center") or {}).get("ligand")
    charge = (row.get("charge_center") or {}).get("ligand")
    center = ring or charge
    serials = row.get("ligand_atom_serials") or []
    if center:
        for offset in dict.fromkeys((0, serial_offset)):
            members = [i + offset for i in serials]
            if not members or len(set(members)) != len(members) or not all(i in mapping for i in members):
                continue
            xyz = [atoms[i][1] for i in members]
            mean = tuple(sum(axis) / len(xyz) for axis in zip(*xyz))
            if math.dist(mean, center) <= .06:
                return tuple(mapping[i] for i in members), "ring_center" if ring else "charge_center", members
        raise ValueError("PLIP center does not agree with any verified member mapping")
    matches = _coordinate_matches(row, mapping, atoms)
    if len(matches) != 1:
        raise ValueError("PLIP endpoint does not resolve to one drawn ligand atom by coordinate")
    return (mapping[matches[0]],), "ligand_atom", matches


def _point(start, end, t):
    return tuple(a + (b - a) * t for a, b in zip(start, end))


def _intersect(a, b, c, d):
    """Position along a->b of a proper segment crossing, if any."""
    rx, ry = b[0] - a[0], b[1] - a[1]
    sx, sy = d[0] - c[0], d[1] - c[1]
    cross = rx * sy - ry * sx
    if abs(cross) < 1e-8:
        return None
    dx, dy = c[0] - a[0], c[1] - a[1]
    t, u = (dx * sy - dy * sx) / cross, (dx * ry - dy * rx) / cross
    return t if 0 < t < 1 and 0 <= u <= 1 else None


def _distance_to_segment(point, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    if not (dx or dy):
        return math.dist(point, a)
    t = ((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / (dx * dx + dy * dy)
    return math.dist(point, _point(a, b, min(1, max(0, t))))


def _hits_card(a, b, center):
    x, y = center
    corners = [(x - 54, y - 17), (x + 54, y - 17), (x + 54, y + 17), (x - 54, y + 17)]
    return any(_intersect(a, b, c, d) is not None for c, d in zip(corners, corners[1:] + corners[:1]))


def place_residue_labels(groups, points, bonds, width, height):
    """Pack cards on a perimeter grid and choose routes that avoid the ligand."""
    slots = [(x, y) for x in (76, width - 76) for y in range(128, height - 110, 43)]
    slots += [(x, y) for x in range(190, width - 140, 117) for y in (105, height - 99)]
    placed = []
    for key, entries in groups.items():
        options = []
        for row, indices, kind in entries:
            anchor = tuple(sum(axis) / len(indices) for axis in zip(*(points[i] for i in indices)))
            for center in slots:
                dx, dy = center[0] - anchor[0], center[1] - anchor[1]
                boundary = min(54 / max(abs(dx), 1e-6), 17 / max(abs(dy), 1e-6))
                endpoint = _point(anchor, center, 1 - boundary)
                if any((abs(center[0] - card[0]) < 112 and abs(center[1] - card[1]) < 38)
                       or _hits_card(anchor, endpoint, card) or _hits_card(a, b, center)
                       for _, card, a, b in placed):
                    continue
                length = math.dist(anchor, endpoint)
                # Start the route outside the atom glyph. A small dot keeps group center identity.
                a = _point(anchor, endpoint, (9 if kind == "ligand_atom" else 3) / length)
                if any(_distance_to_segment(p, a, endpoint) < 11 for i, p in enumerate(points) if i not in indices):
                    continue
                crossings = [t for i, j in bonds if (t := _intersect(a, endpoint, points[i], points[j])) is not None]
                if crossings and kind == "ligand_atom":
                    continue
                route_cost = sum(_intersect(a, endpoint, old_a, old_b) is not None for _, _, old_a, old_b in placed)
                options.append((length + 100 * route_cost + 500 * len(crossings),
                                row["interaction_id"], center, anchor, a, endpoint, crossings, kind))
        if not options:
            continue
        _, key_id, center, anchor, start, end, crossings, kind = min(options)
        slots.remove(center)
        placed.append(((key, key_id, anchor, crossings, kind), center, start, end))
    return placed


def _residue(row):
    name = row.get("protein_residue_name") or "SITE"
    number = row.get("protein_residue_number") or ""
    chain = row.get("protein_chain") or ""
    return f"{name}{number} ({chain})" if chain else f"{name}{number}"


def place_residue_circles(groups, points, bonds, width, height):
    """Place nodes around the ligand and prefer short leaders with few crossings."""
    n = max(24, len(groups))
    slots = [(width / 2 + (width / 2 - 110) * math.cos(2 * math.pi * i / n),
              height / 2 - 5 + (height / 2 - 125) * math.sin(2 * math.pi * i / n))
             for i in range(n)]
    placed = []
    for key, entries in groups.items():
        options = []
        for row, indices, kind in entries:
            anchor = tuple(sum(axis) / len(indices) for axis in zip(*(points[i] for i in indices)))
            for center in slots:
                length = math.dist(anchor, center)
                start = _point(anchor, center, 10 / length)
                end = _point(center, anchor, 34 / length)
                crossings = [t for a, b in bonds
                             if (t := _intersect(start, end, points[a], points[b])) is not None]
                close = sum(_distance_to_segment(p, start, end) < 10 for i, p in enumerate(points)
                            if i not in indices)
                overlaps = sum(_intersect(start, end, a, b) is not None for _, _, a, b in placed)
                score = length + 700 * len(crossings) + 350 * close + 180 * overlaps
                options.append((score, row["interaction_id"], center, start, end, anchor, crossings, kind))
        _, ident, center, start, end, anchor, crossings, kind = min(options)
        slots.remove(center)
        placed.append(((key, ident, anchor, crossings, kind), center, start, end))
    return placed


def _line(parent, a, b, color):
    return _svg(parent, "line", x1=round(a[0], 2), y1=round(a[1], 2), x2=round(b[0], 2),
                y2=round(b[1], 2), stroke=color, stroke_width=1.9, stroke_dasharray="5 3",
                stroke_linecap="round")


def _spoked_arc(parent, center, toward, color):
    angle = math.atan2(toward[1] - center[1], toward[0] - center[0])

    def polar(radius, offset):
        direction = angle + math.radians(offset)
        return tuple(round(v, 2) for v in (center[0] + radius * math.cos(direction),
                                           center[1] + radius * math.sin(direction)))

    a, b = polar(11, -60), polar(11, 60)
    _svg(parent, "path", d=f"M {a[0]} {a[1]} A 11 11 0 0 1 {b[0]} {b[1]}",
         fill="none", stroke=color, stroke_width=1.65)
    for offset in (-60, -30, 0, 30, 60):
        start, end = polar(11, offset), polar(17, offset)
        _svg(parent, "line", x1=start[0], y1=start[1], x2=end[0], y2=end[1], stroke=color, stroke_width=1.45)


def layout_svg(master, molecule, mapping, atoms, style=DEFAULT_STYLE):
    schematic = style == "ligplot-inspired"
    circles = style == "reference-circles"
    colors = {**COLORS, "hydrogen_bond": "#198047", "hydrophobic": "#ae443a"} if schematic else COLORS
    if circles:
        colors = {kind: pair[0] for kind, pair in CIRCLES.items()}
    groups = defaultdict(list)
    records = {}
    serial_offset = verified_serial_offset(master["interactions"], mapping, atoms)
    for row in master["interactions"]:
        key = row["interaction_id"]
        records[key] = {**contact_record(row), "status": "hidden"}
        try:
            indices, kind, serials = mapped_anchor(row, mapping, atoms, serial_offset)
        except ValueError as error:
            records[key]["reason"] = str(error)
        else:
            records[key].update(anchor_type=kind, ligand_atom_indices=list(indices),
                                mapped_ligand_atom_serials=serials, plip_ligand_atom_serials=row.get("ligand_atom_serials") or [],
                                reason="No clear route from the mapped ligand endpoint")
            groups[(_residue(row), row["interaction_type"])].append((row, indices, kind))
    width, height = 1050, max(650, 43 * (len(groups) // 2 + 1) + 255)
    lig_w, lig_h = (640 if molecule.GetNumAtoms() > 120 else 530), min(440, height - 240)
    if circles:
        # Increase the perimeter for dense interfaces so adjacent nodes stay apart.
        height = max(850, 250 + 2 * math.ceil(12 * len(groups)))
        width = height + 250
        lig_w, lig_h = 600, 440
    lig_x, lig_y = (width - lig_w) / 2, (height - lig_h) / 2
    ligand, coords = draw_ligand(molecule, lig_w, lig_h, circles=circles)
    points = [(x + lig_x, y + lig_y) for x, y in coords]
    bonds = [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in molecule.GetBonds()]
    place = place_residue_circles if circles else place_residue_labels
    placements = place(groups, points, bonds, width, height)
    routed_groups = {item[0][0] for item in placements}
    details = [key for key in groups if key not in routed_groups]
    overview_height = height
    if details:
        height += 90 + math.ceil(len(details) / 5) * 138
    svg = ET.Element(f"{{{SVG}}}svg", width=str(width), height=str(height), viewBox=f"0 0 {width} {height}",
                     role="img")
    _svg(svg, "title", f"{master.get('protein', 'Protein')} / {master.get('ligand', 'Ligand')} PLIP interactions")
    _svg(svg, "rect", width=width, height=height, fill="white")
    font = "Arial, Liberation Sans, sans-serif"
    _svg(svg, "text", "Binding interaction schematic" if schematic else "Protein-ligand contacts",
         x=32, y=40, font_family=font, font_size=27,
         font_weight=700, fill="#172338")
    subtitle = f"{master.get('protein', 'Protein')}  /  {master.get('ligand', 'Ligand')}"
    if len(subtitle) > 95:
        subtitle = subtitle[:92] + "..."
    _svg(svg, "text", subtitle + f"  |  {master['interaction_count']} PLIP records", x=32, y=67,
         font_family=font, font_size=15, fill="#475569")
    lines = _svg(svg, "g", id="contact-lines")
    cards = _svg(svg, "g", id="residue-circles" if circles else "residue-labels", font_family=font)
    expected_labels = []

    def mark_group(group, key, anchor, representation):
        members = [row["interaction_id"] for row, _, _ in groups[group]]
        records[key].update(status="displayed", reason=None, anchor_svg=list(anchor), group_size=len(members),
                            representation=representation)
        for member in members:
            if member != key:
                records[member].update(status="summarized", reason="Same residue and PLIP type",
                                       representative_id=key)
        return members

    for group, center, start, end in placements:
        (label, interaction_type), key, anchor, crossings, kind = group
        color = colors[interaction_type]
        hydrophobic = schematic and interaction_type == "hydrophobic"
        hbond = schematic and interaction_type == "hydrogen_bond"
        members = mark_group((label, interaction_type), key, anchor, "residue_circle_leader" if circles else "leader")
        line_group = _svg(lines, "g", id=key, data_interaction_ids=" ".join(members),
                          data_interaction_type=interaction_type)
        # A projected ring center may sit inside a ring. Leave real gaps wherever
        # its leader crosses a bond so the chemical bonds remain unambiguous.
        length = math.dist(start, end)
        intervals = [0.0]
        gap = 6 / length
        for t in sorted(crossings):
            if t - gap > intervals[-1]:
                intervals.extend((t - gap, min(1.0, t + gap)))
            elif len(intervals) > 1:
                intervals[-1] = max(intervals[-1], min(1.0, t + gap))
        intervals.append(1.0 - min(17 / length, .25) if hydrophobic else 1.0)
        for lower, upper in zip(intervals[::2], intervals[1::2]):
            if upper > lower:
                line = _line(line_group, _point(start, end, lower), _point(start, end, upper), color)
                if hydrophobic:
                    line.set("opacity", "0.48")
                    line.set("stroke-width", "1")
                    line.set("stroke-dasharray", "1 4")
        if hydrophobic:
            _spoked_arc(line_group, end, start, color)
        if hbond and records[key]["distance"] is not None:
            px, py = _point(start, end, .52)
            label_distance = f"{records[key]['distance']:.2f} Å"
            _svg(line_group, "text", label_distance, x=px, y=py, text_anchor="middle",
                 font_family=font, font_size=12, font_weight=600, fill=color,
                 stroke="white", stroke_width=4, paint_order="stroke")
            expected_labels.append(label_distance)
        if kind != "ligand_atom":
            _svg(line_group, "circle", cx=round(anchor[0], 2), cy=round(anchor[1], 2), r=2.7, fill=color)
        x, y = center
        if circles:
            _svg(cards, "circle", cx=x, cy=y, r=32, fill=CIRCLES[interaction_type][1], stroke=color)
            row = records[key]
            name = row["protein_residue_name"] or "SITE"
            location = ":".join(str(v) for v in (row["protein_chain"], row["protein_residue_number"])
                                if v is not None and v != "")
            for text, dy in ((name, -3), (location, 12)):
                _svg(cards, "text", text, x=x, y=y+dy, font_size=12, text_anchor="middle", fill="#47534A")
                expected_labels.append(text)
            if len(members) > 1:
                _svg(cards, "text", f"×{len(members)}", x=x+26, y=y-27, font_size=10, fill="#47534A")
            continue
        if not schematic:
            _svg(cards, "rect", x=x - 54, y=y - 17, width=108, height=34, rx=6, fill="#f8fafc", stroke=color)
        _svg(cards, "text", label, x=x, y=y + (4 if len(members) == 1 else 0), font_size=13,
             text_anchor="middle", fill="#172338", font_weight=700)
        expected_labels.append(label)
        if len(members) > 1:
            _svg(cards, "text", f"{len(members)} contacts", x=x, y=y + 12, font_size=10,
                 text_anchor="middle", fill=color)
    if details:
        _svg(svg, "text", "Mapped contacts within the ligand projection", x=32, y=overview_height - 45,
             font_family=font, font_size=20, font_weight=700, fill="#172338")
        _svg(svg, "text", "Each inset centers on its measured PLIP atom or group. Colored markers identify the anchors.",
             x=32, y=overview_height - 23, font_family=font, font_size=13, fill="#475569")
        for i, (label, interaction_type) in enumerate(details):
            row, indices, kind = groups[(label, interaction_type)][0]
            x, y = 32 + i % 5 * 200, overview_height + i // 5 * 138
            p, q = (sum(axis) / len(indices) for axis in zip(*(coords[j] for j in indices)))
            color = colors[interaction_type]
            members = mark_group((label, interaction_type), row["interaction_id"], (p + lig_x, q + lig_y), "anchor_inset")
            card = _svg(svg, "g", id=row["interaction_id"], data_interaction_ids=" ".join(members),
                        data_interaction_type=interaction_type, font_family=font)
            _svg(card, "rect", x=x, y=y, width=186, height=129, rx=5, fill="#f8fafc", stroke="#d4dce8")
            inset = _svg(card, "svg", x=x + 5, y=y + 6, width=176, height=82, overflow="hidden")
            inset.set("viewBox", f"{p - 52} {q - 24.2} 104 48.4")
            inset.extend(copy.deepcopy(list(ligand)))
            _svg(inset, "circle", cx=p, cy=q, r=3.7, fill=color, stroke="white", stroke_width=1.4)
            _svg(card, "text", label, x=x + 9, y=y + 102, font_size=13, font_weight=700, fill="#172338")
            qualifier = f" ({len(members)})" if len(members) > 1 else ""
            detail = DISPLAY[interaction_type] + qualifier
            if schematic and interaction_type == "hydrogen_bond" and row.get("distance") is not None:
                detail += f" · {row['distance']:.2f} Å"
                expected_labels.append(detail)
            _svg(card, "text", detail, x=x + 9, y=y + 120, font_size=11, fill=color)
            expected_labels.append(label)

    ligand.set("x", str(lig_x))
    ligand.set("y", str(lig_y))
    svg.insert(5, ligand)
    kinds = list(dict.fromkeys(row["interaction_type"] for row in master["interactions"]))
    for i, kind in enumerate(kinds):
        x, y = 34 + (i % 4) * 254, height - 58 + (i // 4) * 20
        if circles:
            _svg(svg, "circle", cx=x+10, cy=y-4, r=7, fill=CIRCLES[kind][1], stroke=colors[kind])
        elif schematic and kind == "hydrophobic":
            _spoked_arc(svg, (x + 3, y - 4), (x + 24, y - 4), colors[kind])
        else:
            _line(svg, (x, y - 4), (x + 24, y - 4), colors[kind])
        _svg(svg, "text", DISPLAY[kind], x=x + 31, y=y, font_size=13, font_family=font, fill="#354258")
    hidden = sum(row["status"] == "hidden" for row in records.values())
    _svg(svg, "text", f"PLIP defines all contacts.   {hidden} record(s) omitted from drawing; see the view audit.",
         x=34, y=height - 15, font_size=11, font_family=font, fill="#475569")
    report_labels = expected_labels + [DISPLAY[k] for k in kinds]
    return svg, list(records.values()), report_labels, serial_offset


def browser_path(configured=None):
    if configured:
        path = Path(configured).expanduser()
        return str(path) if path.is_file() else None
    candidates = ["chrome", "google-chrome", "chromium", "chromium-browser", "msedge",
                  "C:/Program Files/Google/Chrome/Application/chrome.exe",
                  "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"]
    return next((p for candidate in candidates if (p := shutil.which(candidate))), None)


def _render_browser(browser, page, target, width, height, scratch):
    flags = [browser, "--headless", "--disable-gpu", "--disable-background-networking",
             "--no-first-run", "--no-default-browser-check", "--hide-scrollbars",
             f"--user-data-dir={scratch / ('profile_' + target.suffix[1:])}"]
    if target.suffix == ".pdf":
        flags += ["--no-pdf-header-footer", f"--print-to-pdf={target}"]
    else:
        flags += [f"--window-size={width},{height}", "--force-device-scale-factor=2", f"--screenshot={target}"]
    result = subprocess.run(flags + [page.as_uri()], capture_output=True, timeout=90, check=False)
    if result.returncode or not target.is_file() or not target.stat().st_size:
        error = result.stderr.decode("utf-8", errors="replace")[-1500:]
        raise RuntimeError(f"Chromium {target.suffix} export failed (exit {result.returncode}): {error}")


def _verify_pdf(path, width, height, labels):
    from pypdf import PdfReader

    pdf = PdfReader(path)
    if len(pdf.pages) != 1:
        raise ValueError("Expected exactly one PDF figure page")
    page = pdf.pages[0]
    if abs(float(page.mediabox.width) - width * .75) > 2 or abs(float(page.mediabox.height) - height * .75) > 2:
        raise ValueError("PDF page does not match the SVG canvas")
    text = " ".join(page.extract_text().split())
    missing = sorted({label for label in labels if label not in text})
    if page.images or missing:
        raise ValueError(f"PDF contains raster images or lost vector text: {missing}")


def verify_svg_records(path, records):
    root = ET.parse(path)
    expected = {}
    for row in records:
        if row["status"] == "displayed":
            expected[row["interaction_id"]] = ([row["interaction_id"]], row["interaction_type"])
    for row in records:
        if row["status"] == "summarized":
            expected[row["representative_id"]][0].append(row["interaction_id"])
    rendered = {}
    for node in root.iter():
        if "data-interaction-ids" in node.attrib:
            key = node.attrib["id"]
            if key in rendered:
                raise ValueError(f"Duplicate SVG measurement group: {key}")
            rendered[key] = (sorted(node.attrib["data-interaction-ids"].split()),
                             node.attrib["data-interaction-type"])
    if rendered != {key: (sorted(ids), kind) for key, (ids, kind) in expected.items()}:
        raise ValueError("SVG contact IDs or types do not match the display ledger")
    if list(root.iter(f"{{{SVG}}}image")):
        raise ValueError("SVG must use vector artwork")


def render_2d(master_path, complex_path, pose_path, sdf_path, output, browser=None, *,
              style=DEFAULT_STYLE, allow_existing_directory=False):
    """Build all formats in a fresh directory and retain per-format outcomes."""
    if style not in STYLES:
        raise ValueError(f"Unknown 2D interaction style: {style}")
    output.mkdir(parents=True, exist_ok=allow_existing_directory)
    planned = [output / f"interaction_2D.{fmt}" for fmt in FORMATS] + [output / "display_2d.json"]
    if any(path.exists() for path in planned):
        raise FileExistsError(f"2D output already exists in {output}")
    report = {"formats": {}, "records": [], "identity": None, "success": False, "style": style}
    try:
        master, identity = read_source(master_path, complex_path)
        report["identity"] = identity
        report["pose_pdb_sha256"] = digest(pose_path)
        report["ligand_sdf_sha256"] = digest(sdf_path)
        if master.get("pose_pdb_sha256") not in (None, report["pose_pdb_sha256"]):
            raise ValueError("Best pose was changed after the PLIP master was written")
        molecule, mapping, atoms = build_atom_map(complex_path, pose_path, master["ligand_site"], sdf_path)
        svg, report["records"], labels, corrected_offset = layout_svg(master, molecule, mapping, atoms, style)
        report["coordinate_verified_serial_offset"] = corrected_offset
        width, height = int(svg.get("width")), int(svg.get("height"))
        target = output / "interaction_2D.svg"
        svg_text = ET.tostring(svg, encoding="unicode")
        target.write_text(svg_text, encoding="utf-8")
        verify_svg_records(target, report["records"])
        report["formats"]["svg"] = {"status": "SUCCESS", "sha256": digest(target)}
        with tempfile.TemporaryDirectory(prefix="easy-md-2d-") as directory:
            scratch = Path(directory).resolve()
            page = scratch / "figure.html"
            page.write_text(f"<!doctype html><meta charset='utf-8'><style>@page{{size:{width}px {height}px;margin:0}}"
                            "body{margin:0}svg{display:block}</style>" + svg_text, encoding="utf-8")
            executable = browser_path(browser)
            for fmt in ("pdf", "png"):
                try:
                    if not executable:
                        raise FileNotFoundError("Install Chromium or set paths.svg_browser")
                    work = scratch / f"figure.{fmt}"
                    _render_browser(executable, page, work, width, height, scratch)
                    if fmt == "pdf":
                        _verify_pdf(work, width, height, labels)
                    else:
                        from PIL import Image

                        with Image.open(work) as img:
                            if img.format != "PNG" or img.width < width * 2 or img.height < height * 2:
                                raise ValueError("PNG preview is invalid or smaller than 2x the SVG canvas")
                            img.verify()
                    final = output / f"interaction_2D.{fmt}"
                    shutil.copyfile(work, final)
                    report["formats"][fmt] = {"status": "SUCCESS", "sha256": digest(final)}
                except Exception as error:
                    report["formats"][fmt] = {"status": "FAILED", "error": str(error)}
    except Exception as error:
        for fmt in FORMATS:
            report["formats"].setdefault(fmt, {"status": "FAILED", "error": str(error)})
    report["coverage"] = {status: sum(row["status"] == status for row in report["records"])
                          for status in ("displayed", "summarized", "hidden")}
    report["coverage"]["complete"] = report["coverage"]["hidden"] == 0
    report["success"] = report["coverage"]["complete"] and all(
        report["formats"].get(fmt, {}).get("status") == "SUCCESS" for fmt in FORMATS)
    atomic_write_json(output / "display_2d.json", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("master", "complex", "pose", "sdf", "output-dir"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--browser")
    parser.add_argument("--style", choices=STYLES, default=DEFAULT_STYLE)
    args = parser.parse_args()
    report = render_2d(args.master, args.complex, args.pose, args.sdf, args.output_dir, args.browser, style=args.style)
    print(json.dumps({"success": report["success"], "formats": report["formats"]}, indent=2))
    return 0 if report["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
