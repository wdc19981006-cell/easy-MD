# Output and interaction contracts

## Contents

- Result tree
- Stage status
- Interaction master schema
- Visualization metadata

## Result tree

```text
<Protein>_<Ligand>/
  run_status.json
  metadata.json
  docking/
    config.txt
    docking.log
    scores.csv
    runs/run1/{docked.pdbqt,log.txt}
    runs/run2/{docked.pdbqt,log.txt}
    runs/run3/{docked.pdbqt,log.txt}
  structure/
    original.pdb
    protein_clean.pdb
    receptor.pdbqt
    ligand.sdf
    ligand.pdbqt
    best_pose.pdb
    best_pose.pdbqt
    complex_for_visualization.pdb
  analysis/
    interaction_summary.txt
    interaction_summary.json
    interaction_master.json
    plip_report.xml
    visualizer_data.pkl
  visualization/
    interaction_visualization.pse
    interaction_visualization.pml
    visualization_metadata.json
```

Run the shared Vina configuration from `docking/`. It points to the prepared
inputs in `../structure/`; seed folders contain only the pose outputs and
logs. Structure preparation and PLIP use temporary working directories.
The run root also contains the `.easy-md-run` safety marker. The standard
workflow does not produce 2D interaction diagrams.

## Stage status

`run_status.json` stores independent `acquisition`, `preparation`, `docking`,
`interaction`, `visualization`, and `packaging` states. Preserve successful
stage artifacts when a later stage fails.

## Interaction master schema

`interaction_master.json` uses `source: PLIP` and a flat `interactions` list.
Every record includes:

```text
interaction_id
interaction_type
protein_chain
protein_residue_name
protein_residue_number
protein_atom_name
ligand_atom_name
protein_atom_names
ligand_atom_names
protein_atom_serials
ligand_atom_serials
distance
angle
protein_coordinate
ligand_coordinate
ring_center: {protein, ligand}
charge_center: {protein, ligand}
plip_source
```

Atom-pair interactions store atom names and coordinates. Group interactions
store member atom-name lists and PLIP ring/charge centers. Original atom
serials are retained only for traceability and are never the sole locator.

## Visualization metadata

`visualization_metadata.json` records the native attempt, selected source,
PLIP interaction count, actual saved distance segment count, PSE byte size, object inventory,
validation checks, and any native/fallback errors.

The session contains `Protein`, `Contact_Residues`, `Ligand`, and
`Interactions`. Each can be toggled independently. Empty contact and
interaction objects appear as empty groups when applicable. The PSE opens
directly; to rerender the fallback PML, set PyMOL's working directory to
`visualization/` and run `@interaction_visualization.pml`.

## PyMOL 与 2D 图

新生成的 PSE 默认显示紫色蛋白、薄荷绿配体和深绿接触残基，使用白底和黑色无描边标签。四个对象名带任务后缀。蛋白默认不透明，使用 Setting → Transparency → Cartoon 调节丝带透明度，使用 Setting → Label → Size 调节字号，使用接触残基对象右侧 L → residues 添加标注。

2D 图采用白底和彩色圆形残基节点，按 PLIP 类型配色，同时导出可编辑 SVG、矢量 PDF 和 PNG。导出需要本机 Chromium 系浏览器及 pypdf。配置 visualization.palette 可选 purple-green 或 ice-blue-amber，interaction.diagram_style 可选 reference-circles、ligplot-inspired 或 standard。

PML 依据自身目录打开同目录 PSE。保存的 PSE 缺失时才从 PLIP master 和复合物生成。新会话校验会检查透明度、字体和字号的全局设置继承，以及原生标签菜单命令。历史会话继续按几何契约读取。
