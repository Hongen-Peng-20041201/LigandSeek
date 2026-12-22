"""在新的 ChimeraX 窗口打开本文件. 同时读取同目录的 bench.py、清单和样本副本."""

from io import StringIO
import json
from pathlib import Path
from runpy import run_path
import re
from time import monotonic

import numpy as np
from chimerax.atomic import Atom, Residue, Residues
from chimerax.core.commands import run
from chimerax.core.errors import UserError
from chimerax.core.models import Model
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


def identity_window(rows, switch, parent, bench):
    """Keep the Qt window local to this launch. Only native models go into a saved session."""
    from Qt.QtCore import Qt, QPoint
    from Qt.QtWidgets import (QApplication, QDialog, QLabel, QLineEdit, QPushButton,
                              QScrollArea, QTableWidget, QTableWidgetItem, QVBoxLayout,
                              QHeaderView, QAbstractItemView)
    from chimerax.core.models import MODEL_DISPLAY_CHANGED, REMOVE_MODELS

    main = session.ui.main_window
    dialog = QDialog(main, Qt.WindowType.Tool)
    dialog.setWindowTitle("Ligand identities")
    dialog.setObjectName("LigandSeekIdentities")
    layout = QVBoxLayout(dialog)
    # 工作台是本次会话的独立窗口. 关闭后仍可从身份表重新打开.
    edit = QPushButton("Open docking workbench…")
    edit.clicked.connect(bench.show)
    layout.addWidget(edit)
    source = next((r["source"] for r in rows if r["source"] != "manual"), "manual")
    layout.addWidget(QLabel(f"Input order: {source}    ·    M = manual assignment" if
                            any(r["source"] == "manual" for r in rows) else f"Input order: {source}"))
    table = QTableWidget(len(rows), 4)
    table.setHorizontalHeaderLabels(["ID", "CCD", "Input SMILES", ""])
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
    table.verticalHeader().hide()
    table.setAlternatingRowColors(True)
    table.setShowGrid(False)
    table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
    table.setColumnWidth(0, 56)
    table.setColumnWidth(1, 74)
    table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
    table.setColumnWidth(3, 76)
    layout.addWidget(table)
    for i, row in enumerate(rows):
        for column, key in enumerate(("id", "ccd")):
            item = QTableWidgetItem(row[key] or "—")
            if not row["valid"]:
                item.setToolTip("This input did not yield a valid identity.")
                item.setForeground(Qt.GlobalColor.darkRed)
            table.setItem(i, column, item)
        # Scroll only the SMILES cell, so its ID and copy action stay visible.
        field = QLineEdit(row["smiles"])
        field.setReadOnly(True)
        field.setFrame(False)
        field.setCursorPosition(0)
        field.setFixedWidth(field.fontMetrics().horizontalAdvance(field.text()) + 24)
        scroll = QScrollArea()
        scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(field)
        table.setCellWidget(i, 2, scroll)
        button = QPushButton("Copy")
        button.setAutoDefault(False)
        button.setToolTip(f"Copy the complete SMILES for {row['id']}")
        button.clicked.connect(lambda checked=False, text=row["smiles"]: QApplication.clipboard().setText(text))
        table.setCellWidget(i, 3, button)
        table.setRowHeight(i, max(field.sizeHint().height() + 24, button.sizeHint().height() + 8))
    area = main.graphicsArea()
    dialog.setFixedWidth(min(560, max(360, area.width() - 32)))
    dialog.resize(dialog.width(), min(410, table.verticalHeader().length() + 145))
    dialog.move(area.mapToGlobal(QPoint(16, 34)))

    def update(trigger, model):
        if model in (parent, switch):
            dialog.setVisible(switch.visible)

    def closed(result):
        if not switch.deleted:
            switch.display = False

    def removed(trigger, models):
        if switch in models:
            for handler in handlers:
                handler.remove()
            dialog.hide()
            dialog.deleteLater()

    handlers = [session.triggers.add_handler(MODEL_DISPLAY_CHANGED, update),
                session.triggers.add_handler(REMOVE_MODELS, removed)]
    dialog.finished.connect(closed)
    dialog.show()


def categories(parent, items):
    """Create only populated subgroups. Both are enabled when their parent is shown."""
    groups = {}
    for flag, name in ((True, "High-confidence blobs"), (False, "Other blobs")):
        if any((item["selected"] is True) == flag for item in items):
            groups[flag] = group(name, parent)
    return groups


def label_offset(view, row, height, placed):
    """Keep the text next to its true anchor, choosing the clearer side in the opening view."""
    x, y, _ = view.camera.position.inverse() * tuple(row["center"])
    width = (0.51 * len(row["label"]) + 0.5) * height
    choices = []
    for dy in (0.15, -1.15, -0.5, 0.7, -1.7, 1.3, -2.3):
        for dx in (0.12 * height, -width - 0.12 * height):
            left, bottom = x + dx, y + dy * height
            right, top = left + width, bottom + 1.08 * height
            overlap = sum(max(0, min(right, r) - max(left, l)) * max(0, min(top, t) - max(bottom, b))
                          for l, b, r, t in placed)
            choices.append((overlap, (left, bottom, right, top), (dx, dy * height, 0)))
    _, box, offset = min(choices, key=lambda choice: choice[0])
    placed.append(box)
    return offset


def add_labels(parent, rows):
    from chimerax.geometry import translation
    from chimerax.label.label3d import ModelLabel, labels_model

    labels = group("Match labels" if scene["blobs"] else "Build labels", parent)
    labels.display = False
    groups = categories(labels, scene["blobs"]) if scene["blobs"] else None
    # Scale text to the fitted scene so a dense overview stays legible at different display DPIs.
    view = session.main_view
    height = min(12, 0.013 * min(view.window_size)) * view.pixel_size()
    placed = []
    for row in rows:
        owner = groups[row["selected"] is True] if groups and "selected" in row else labels
        anchor = group(("Site " if row.get("kind") == "site" else "Blob ") + row["label"], owner)
        # A translated, geometry-free model anchors native 3D text without adding atoms.
        anchor.position = translation(row["center"])
        settings = dict(text=row["label"], size=32, height=height, offset=label_offset(view, row, height, placed),
                        color=(16, 45, 83, 255), background=(255, 255, 255, 138))
        labels_model(anchor, create=True).add_labels([anchor], ModelLabel, session.main_view,
                                                     settings=settings, on_top=True)



started = monotonic()
folder = Path(__file__).resolve().parent
if session.models.list():
    raise UserError("Open this script in a fresh ChimeraX window.")
scene = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
run(session, "set bgColor white")
session.main_view.camera = OrthographicCamera()
run(session, "lighting soft")
run(session, "lighting depthCue false")

# 先提取沉积配体, 再从两份受体中都移除非聚合物, 避免把配体计入受体表面.
session.logger.info("LigandSeek: loading receptors and computing surfaces")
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
session.logger.info("LigandSeek: loading density and ligands")
density = np.load(folder / scene["density"], allow_pickle=False)[0]
grid = ArrayGridData(density, origin=tuple(first), step=tuple(step), name="Experimental density")
volume = volume_from_grid_data(grid, session, style="surface", show_dialog=False)
volume.display = False

for small, title in [(True, "Reference small molecules"), (False, "Other reference ligands")]:
    subset = [(ligand, model) for ligand, model in reference_models if (ligand["type_tag"] == "small_molecule") == small]
    if not subset:
        continue
    parent = group(title, None)
    parent.display = small
    for ligand, model in subset:
        name = ligand["name"]
        if small:
            tag = {True: "eligible", False: "not eligible", None: "eligibility unknown"}[ligand["eligible"]]
            name += " (" + tag + ")"
        part = ligand["residues"][0]
        name += " · Chain {chain} · {number}{insertion}".format(**part)
        add_sticks(model, parent, name, (0, 201, 186, 255), True)

if scene["poses"]:
    title = "Predicted poses (known site)" if scene["known_site"] else "Predicted poses"
    poses = group(title, None)
    for request in scene["poses"]:
        parent = group(f"{request['kind'].title()} {request['id']} · {request['name']}", poses)
        # 按物理记录截取原 SDF, 保留 RDKit 写出的首行空标题. 不重新构象化或对齐.
        text = (folder / request["sdf"]).read_text(encoding="utf-8")
        records = re.split(r"^\$\$\$\$[ \t]*\n?", text, flags=re.MULTILINE)
        for rank, item in enumerate(request["ranks"], 1):
            record = records[item["sdf_index"]] + "$$$$\n"
            (model,), _ = read_sdf(session, StringIO(record), request["sdf"], auto_style=False)
            name = f"Rank {rank} · sample {item['sample_index']}"
            add_sticks(model, parent, name, (246, 72, 142, 255), rank == 1)

if scene["blobs"]:
    session.logger.info("LigandSeek: preparing Find regions")
    parent = group("Find blobs", None)
    parent.display = False
    groups = categories(parent, scene["blobs"])
    with np.load(folder / scene["masks"], allow_pickle=False) as regions:
        offsets = regions["voxel_offsets"]
        voxels = regions["voxel_index_global_zyx"].astype(np.int64)
    for region in scene["blobs"]:
        number = region["id"]
        label = f"Blob {number}" + (f" · {region['name']}" if region["name"] else "")
        points = voxels[offsets[number]:offsets[number + 1]]
        # 在轮廓四周各补一层零, 保留贴边和单体素区域. 不做平滑或重采样.
        low = points.min(axis=0) - 1
        mask = np.zeros(points.max(axis=0) - low + 2, dtype=np.float32)
        mask[tuple((points - low).T)] = 1
        grid = ArrayGridData(mask, origin=tuple(first + step * low[::-1]), step=tuple(step), name=label)
        blob = volume_from_grid_data(grid, session, style="surface", open_model=False, show_dialog=False)
        session.models.add([blob], parent=groups[region["selected"] is True])
        blob.new_region(ijk_step=(1, 1, 1))
        blob.set_parameters(surface_levels=[0.5], surface_colors=[(89 / 255, 117 / 255, 189 / 255, 0.60)],
                            smoothing=False, subdivision=False)
        blob.display = True

session.main_view.view_all(pad=0.04)
identities = group("Ligand identities", None)
inputs = group("Input ligands", identities)
# 混合运行分别保留两种编号. 原有已知位点样例只有构象, 无 Find 掩膜.
centers = scene["blobs"] or [r for r in scene["poses"] if r["kind"] == "blob"]
centers = centers + [dict(r, kind="site") for r in scene["sites"]]
rows = [r for r in centers if r.get("label") and r["center"] is not None]
if rows:
    add_labels(identities, rows)
if session.ui.is_gui:
    session.update_loop.update_graphics_now()
    bench = run_path(str(folder / "bench.py"))["DockingBench"](session, volume, scene)
    identity_window(scene["identities"], inputs, identities, bench)
session.logger.info(f"LigandSeek: scene ready in {monotonic() - started:.1f} s")
