"""Synthetic ligands exercise layout, format failures, and legacy atom mapping."""
import importlib.util
import json
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from interaction_2d import browser_path, mapped_anchor, render_2d, verified_serial_offset


class EndpointTests(unittest.TestCase):
    def test_shift_requires_exact_coordinates_from_multiple_atoms_and_group_center(self):
        points = {23: ("C1", (0, 0, 0)), 24: ("C2", (1, 0, 0)), 25: ("C3", (2, 0, 0))}
        mapping = {23: 0, 24: 1, 25: 2}
        a = {"ligand_atom_serials": [24], "ligand_coordinate": [0, 0, 0]}
        b = {"ligand_atom_serials": [25], "ligand_coordinate": [1, 0, 0]}
        group = {"ligand_atom_serials": [24, 25], "ring_center": {"ligand": [.5, 0, 0]}}
        self.assertEqual(verified_serial_offset([a], mapping, points), 0)
        self.assertEqual(verified_serial_offset([a, b], mapping, points), -1)
        with self.assertRaisesRegex(ValueError, "verified member mapping"):
            mapped_anchor(group, mapping, points)
        self.assertEqual(mapped_anchor(group, mapping, points, -1), ((0, 1), "ring_center", [23, 24]))
        with self.assertRaisesRegex(ValueError, "one drawn ligand atom"):
            mapped_anchor({"ligand_coordinate": [9, 9, 9]}, mapping, points)


@unittest.skipUnless(importlib.util.find_spec("rdkit") and importlib.util.find_spec("PIL"),
                     "RDKit and Pillow required")
class ExportTests(unittest.TestCase):
    def setUp(self):
        import math
        from rdkit import Chem
        from rdkit.Chem import AllChem

        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.pose, self.complex = self.root / "pose.pdb", self.root / "complex.pdb"
        self.master, self.sdf = self.root / "master.json", self.root / "ligand.sdf"
        mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1CO"))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        Chem.MolToPDBFile(mol, str(self.pose))
        self.complex.write_text(self.pose.read_text(encoding="utf-8"), encoding="utf-8")
        with Chem.SDWriter(str(self.sdf)) as writer:
            writer.write(mol)
        coords = {i: tuple(round(x, 3) for x in mol.GetConformer().GetAtomPosition(i))
                  for i in range(mol.GetNumAtoms())}
        center = [sum(axis) / 6 for axis in zip(*(coords[i] for i in range(6)))]
        rows = []
        for number, kind, indices, point in (
            ("I0001", "hydrogen_bond", [7], coords[7]),
            ("I0002", "hydrophobic", [6], coords[6]),
            ("I0003", "hydrophobic", [1], coords[1]),
            ("I0004", "pi_stacking", list(range(6)), center),
        ):
            distance = math.dist(point, (0, 0, 4))
            rows.append({"interaction_id": number, "interaction_type": kind,
                         "protein_residue_name": "TYR", "protein_residue_number": "37", "protein_chain": "A",
                         "ligand_coordinate": point, "distance": distance,
                         "ligand_atom_serials": [i + 1 for i in indices],
                         "ring_center": {"ligand": point} if kind == "pi_stacking" else {}})
        self.master.write_text(json.dumps({"source": "PLIP", "interaction_count": len(rows), "interactions": rows,
                                          "ligand_site": {"resname": "UNL", "chain": "", "residue_number": 1}}),
                               encoding="utf-8")

    def test_svg_preserves_types_and_explains_grouping_when_browser_is_missing(self):
        output = self.root / "missing_browser"
        args = self.master, self.complex, self.pose, self.sdf, output
        result = render_2d(*args, browser=self.root / "does_not_exist")
        self.assertFalse(result["success"])
        self.assertEqual({key: value["status"] for key, value in result["formats"].items()},
                         {"svg": "SUCCESS", "pdf": "FAILED", "png": "FAILED"})
        svg = ET.parse(output / "interaction_2D.svg")
        self.assertEqual(result["style"], "reference-circles")
        nodes = svg.findall(".//{*}g[@id='residue-circles']/{*}circle")
        self.assertEqual({(n.get("stroke"), n.get("fill")) for n in nodes},
                         {("#42BC55", "#D3EEC5"), ("#B3D98D", "#E4EED6"), ("#CD87C4", "#EFDCF0")})
        groups = {node.attrib["data-interaction-type"]: node.attrib["data-interaction-ids"].split()
                  for node in svg.iter() if "data-interaction-type" in node.attrib}
        self.assertEqual(groups, {"hydrogen_bond": ["I0001"], "hydrophobic": ["I0002", "I0003"],
                                  "pi_stacking": ["I0004"]})
        self.assertEqual(sorted(row["status"] for row in result["records"]),
                         ["displayed", "displayed", "displayed", "summarized"])
        self.assertFalse((output / "interaction_2D.pdf").exists())
        with self.assertRaises(FileExistsError):
            render_2d(*args)

    @unittest.skipUnless(browser_path() and importlib.util.find_spec("pypdf"), "Chromium and pypdf required")
    def test_real_vector_pdf_and_high_resolution_preview(self):
        result = render_2d(self.master, self.complex, self.pose, self.sdf, self.root / "render", style="standard")
        self.assertTrue(result["success"], result["formats"])
        self.assertEqual(result["style"], "standard")
        self.assertEqual(set(result["formats"]), {"svg", "pdf", "png"})

    @unittest.skipUnless(browser_path() and importlib.util.find_spec("pypdf"), "Chromium and pypdf required")
    def test_ligplot_style_preserves_contact_ids_and_labels_hydrogen_bond_distance(self):
        output = self.root / "schematic"
        payload = render_2d(self.master, self.complex, self.pose, self.sdf, output, style="ligplot-inspired")
        self.assertTrue(payload["success"], payload["formats"])
        self.assertEqual(payload["style"], "ligplot-inspired")
        rows = {record["interaction_id"]: record for record in payload["records"]}
        svg = ET.parse(output / "interaction_2D.svg")
        groups = {node.attrib["data-interaction-type"]: node for node in svg.iter()
                  if "data-interaction-type" in node.attrib}
        ns = {"svg": "http://www.w3.org/2000/svg"}
        self.assertEqual(groups["hydrogen_bond"].attrib["data-interaction-ids"], "I0001")
        label = groups["hydrogen_bond"].find("svg:text", ns)
        self.assertEqual(label.text, f"{rows['I0001']['distance']:.2f} Å")
        self.assertIsNotNone(groups["hydrophobic"].find("svg:path", ns))
