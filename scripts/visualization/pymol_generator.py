#!/usr/bin/env python
"""Generate a strict PyMOL fallback from PLIP coordinates only."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path
from typing import Any

if __package__:
    from .scene import DEFAULT_PALETTE, PALETTES, interaction_segments
else:
    from scene import DEFAULT_PALETTE, PALETTES, interaction_segments


def generate_pml(
    master_path: Path,
    complex_pdb: Path,
    output_pml: Path,
    output_pse: Path,
    *,
    palette: str = DEFAULT_PALETTE,
) -> dict[str, Any]:
    if palette not in PALETTES:
        raise ValueError(f"Unknown PyMOL palette: {palette}")
    master = json.loads(master_path.read_text(encoding="utf-8"))
    interaction_segments(master)
    output_pml.parent.mkdir(parents=True, exist_ok=True)
    base = output_pml.parent.resolve()
    relative = lambda path: Path(os.path.relpath(path.resolve(), base)).as_posix()
    lines = [
        "# Open the saved PSE without rebuilding or overwriting personal display changes.",
        "python",
        "import json",
        "from pathlib import Path",
        "_pse_cmd = cmd",
        "_base = Path(_pse_cmd._pymol.__script__).resolve().parent",
        Path(__file__).with_name("scene.py").read_text(encoding="utf-8"),
        f"_saved_pse = _base / {ascii(relative(output_pse))}",
        "if _saved_pse.is_file():",
        "    _pse_cmd.reinitialize()",
        "    _pse_cmd.load(str(_saved_pse), partial=0)",
        "else:",
        f"    master = json.loads((_base / {ascii(relative(master_path))}).read_text(encoding='utf-8'))",
        f"    create_scene(_pse_cmd, master, str(_base / {ascii(relative(complex_pdb))}), interaction_segments(master), palette={palette!r})",
        "    save_scene(_pse_cmd, _saved_pse)",
        "python end",
    ]
    output_pml.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "source": "custom_pml_from_plip_master",
        "interaction_count": len(master["interactions"]),
        "pml": str(output_pml),
        "pse": str(output_pse),
        "palette": palette,
    }


def run_pymol(pymol_python: str, pml: Path, timeout: int = 120) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [pymol_python, "-B", "-c", "from pymol import cmd; import sys; cmd.do('@' + sys.argv[1], echo=0)",
         pml.name], capture_output=True, encoding="utf-8", errors="replace", timeout=timeout,
        env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        cwd=str(pml.parent),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--master", required=True)
    parser.add_argument("--complex", required=True)
    parser.add_argument("--pml", required=True)
    parser.add_argument("--pse", required=True)
    parser.add_argument("--pymol-python")
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--palette", choices=PALETTES, default=DEFAULT_PALETTE)
    args = parser.parse_args()
    metadata = generate_pml(
        Path(args.master).resolve(), Path(args.complex).resolve(),
        Path(args.pml).resolve(), Path(args.pse).resolve(), palette=args.palette,
    )
    if args.run:
        if not args.pymol_python:
            parser.error("--run requires --pymol-python")
        result = run_pymol(args.pymol_python, Path(args.pml).resolve())
        metadata.update({"returncode": result.returncode, "stdout": result.stdout[-2000:], "stderr": result.stderr[-2000:]})
    print(json.dumps(metadata, indent=2, ensure_ascii=False))
    return int(args.run and (result.returncode != 0 or not Path(args.pse).is_file()))


if __name__ == "__main__":
    raise SystemExit(main())
