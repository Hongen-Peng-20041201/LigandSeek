"""在新的 ChimeraX 窗口打开本文件. 只需要同目录的清单和样本副本."""

from io import StringIO
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
from chimerax.atomic import Atom, Residue, Residues
from chimerax.core.commands import run
from chimerax.core.errors import UserError
from chimerax.core.models import Model
from chimerax.core.session import save
from chimerax.graphics.camera import OrthographicCamera
from chimerax.map import volume_from_grid_data
from chimerax.map.molmap import molmap
from chimerax.map_data import ArrayGridData
from chimerax.sdf.sdf import read_sdf
from chimerax.std_commands.split import molecule_from_atoms


def group(name, parent):
    """为一组可独立开关的子模型分配父节点. 编号由 ChimeraX 管理."""
    model = Model(name, session)
    session.models.add([model], parent=parent)
    return model


def add_sticks(structure, parent, name, color, visible):
    """每个实例或构象都是一个结构模型, 不合并同名配体."""
    structure.name = name
    session.models.add([structure], parent=parent)
    structure.residues.ribbon_displays = False
    structure.atoms.hides = 0
    structure.atoms.draw_modes = Atom.STICK_STYLE
    structure.atoms.colors = color
    structure.atoms.displays = True
    structure.bonds.halfbonds = True
    structure.bonds.radii = 0.25
    structure.bonds.displays = True
    structure.display = visible


# ================================================================================================
folder = Path(__file__).resolve().parent
target = folder.parent / "visualization.cxs"
if target.exists() or target.is_symlink():
    raise UserError("Move the existing visualization.cxs before creating another session.")
if session.models.list():
    raise UserError("Open this script in a fresh ChimeraX window.")
scene = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
run(session, "set bgColor white")
session.main_view.camera = OrthographicCamera()
run(session, "lighting soft")
run(session, "lighting depthCue false")

# 先提取沉积配体, 再从两份受体中都移除非聚合物, 避免把配体计入受体表面.
structures = []
if scene["reference"]:
    structures.append(("Reference receptor", scene["reference"]))
label = "CryoAtom2 receptor" if scene["source"] == "ca2" else "Input receptor"
structures.append((label, scene["receptor"]))
reference_models = []
for index, (label, source) in enumerate(structures):
    models, _ = session.open_command.open_data(str(folder / source))
    structure = models[0]
    if source == scene["reference"]:
        lookup = {}
        for residue in structure.residues:
            key = (residue.chain_id, residue.number, residue.insertion_code.strip(), residue.name)
            lookup.setdefault(key, []).append(residue)
        for ligand in scene["ligands"]:
            parts = []
            for part in ligand["residues"]:
                key = (part["chain"], part["number"], part["insertion"], part["name"])
                matches = lookup.get(key, [])
                if len(matches) > 1:
                    matches = [r for r in matches if r.mmcif_chain_id == part["label_asym_id"]]
                if len(matches) != 1:
                    raise UserError("Cannot identify reference residue %s in %s" % (key, source))
                parts.append(matches[0])
            model = molecule_from_atoms(structure, Residues(parts).atoms, ligand["name"])
            for original, duplicate in zip(sorted(parts, key=lambda r: structure.residues.index(r)), model.residues):
                duplicate.insertion_code = original.insertion_code
            reference_models.append((ligand, model))
    extra = structure.residues.filter(structure.residues.polymer_types == Residue.PT_NONE)
    if len(extra):
        extra.delete()
    if not structure.num_atoms:
        raise UserError("No polymer atoms in " + source)
    parent = group(label, None)
    structure.name = "Atoms"
    session.models.add([structure], parent=parent)
    structure.display = False
    surface = molmap(session, structure.atoms, 10, replace=False, show_dialog=False)
    session.models.add([surface], parent=parent)
    surface.name = "Receptor surface (10 Å)"
    # 埋藏的配体可被整张表面完全遮住. 保留原始等值面和坐标, 让正面透出棒状模型.
    surface.set_parameters(surface_colors=[(0.55, 0.63, 0.75, 0.28)])
    surface.update_drawings()
    parent.display = index == 0

# exp.npz 记录网格下角点. ChimeraX 的原点是首个体素中心, 三轴顺序为 XYZ.
with np.load(folder / scene["grid"], allow_pickle=False) as grid:
    step = grid["voxel_size"].astype(float)
    first = grid["origin"].astype(float) + 0.5 * step
density = np.load(folder / scene["density"], allow_pickle=False)[0]
grid = ArrayGridData(density, origin=tuple(first), step=tuple(step), name="Experimental density")
volume = volume_from_grid_data(grid, session, style="surface", show_dialog=False)
volume.display = False

for small, title in [(True, "Reference small molecules"), (False, "Other reference ligands")]:
    subset = [(ligand, model) for ligand, model in reference_models if (ligand["type_tag"] == "small_molecule") == small]
    if not subset:
        continue
    parent = group(title, None)
    for ligand, model in subset:
        name = ligand["name"]
        if small:
            tag = {True: "eligible", False: "not eligible", None: "eligibility unknown"}[ligand["eligible"]]
            name += " (" + tag + ")"
        part = ligand["residues"][0]
        name += " · Chain {chain} · {number}{insertion}".format(**part)
        add_sticks(model, parent, name, (0, 201, 186, 255), small)

if scene["poses"]:
    poses = group("Predicted poses", None)
    site = "Blob" if scene["masks"] else "Site"
    for request in scene["poses"]:
        parent = group(f"{site} {request['id']} · {request['name']}", poses)
        # 按物理记录截取原 SDF, 保留 RDKit 写出的首行空标题. 不重新构象化或对齐.
        text = (folder / request["sdf"]).read_text(encoding="utf-8")
        records = re.split(r"^\$\$\$\$[ \t]*\n?", text, flags=re.MULTILINE)
        for rank, item in enumerate(request["ranks"], 1):
            record = records[item["sdf_index"]] + "$$$$\n"
            (model,), _ = read_sdf(session, StringIO(record), request["sdf"], auto_style=False)
            name = f"Rank {rank} · sample {item['sample_index']}"
            add_sticks(model, parent, name, (246, 72, 142, 255), rank == 1)

if scene["blobs"]:
    parent = group("Find blobs", None)
    with np.load(folder / scene["masks"], allow_pickle=False) as regions:
        offsets = regions["voxel_offsets"]
        voxels = regions["voxel_index_global_zyx"].astype(np.int64)
    for region in scene["blobs"]:
        number = region["id"]
        label = f"Blob {number}" + (" (high confidence)" if region["selected"] else "")
        points = voxels[offsets[number]:offsets[number + 1]]
        # 在轮廓四周各补一层零, 保留贴边和单体素区域. 不做平滑或重采样.
        low = points.min(axis=0) - 1
        mask = np.zeros(points.max(axis=0) - low + 2, dtype=np.float32)
        mask[tuple((points - low).T)] = 1
        grid = ArrayGridData(mask, origin=tuple(first + step * low[::-1]), step=tuple(step), name=label)
        blob = volume_from_grid_data(grid, session, style="surface", open_model=False, show_dialog=False)
        session.models.add([blob], parent=parent)
        blob.new_region(ijk_step=(1, 1, 1))
        blob.set_parameters(surface_levels=[0.5], surface_colors=[(89 / 255, 117 / 255, 189 / 255, 0.60)],
                            smoothing=False, subdivision=False)
        blob.display = False

session.main_view.view_all(pad=0.04)
if session.ui.is_gui:
    session.update_loop.update_graphics_now()
with TemporaryDirectory(dir=target.parent) as scratch:
    path = Path(scratch) / target.name
    save(session, str(path), include_maps=True)
    if target.exists():
        raise UserError("The destination already exists.")
    path.rename(target)
session.logger.info(f"Saved {target}")
