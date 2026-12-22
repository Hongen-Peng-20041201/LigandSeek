"""在本机 ChimeraX 用 DockingBench 编辑 decisions.json. 只读导出的场景, 用户确认的修改留在内存直到另存.

上表显示本次导出的计划与执行结果. 下表是下一次运行的决定, 按文件顺序保存 decisions.json 数组.
每项用 blob_id 和 action 干预已有候选, 或者用 center_xyz_A (XYZ Å) 和 smiles 指定独立位点.
两者都可附 seed. 决定文件保留用户原文, 供推理入口查找或准备模型身份. 面板编号只用于查阅.
"""

import json
from pathlib import Path

import numpy as np
from Qt.QtCore import QEvent, QPoint, Qt, QRegularExpression
from Qt.QtGui import QRegularExpressionValidator
from Qt.QtWidgets import (QAbstractItemView, QApplication, QComboBox, QDialog, QDoubleSpinBox, QFileDialog,
                          QGridLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QListWidget, QMessageBox, QPushButton,
                          QTableWidget, QTableWidgetItem, QVBoxLayout)
from chimerax.atomic.structure import AtomsDrawing, PickedAtom
from chimerax.core.models import REMOVE_MODELS
from chimerax.map import Volume
from chimerax.markers import MarkerSet


# 相机局部坐标系的单位步长. 屏幕向右、向上为 +X、+Y, 视线向里为 -Z.
STEPS = {
    Qt.Key.Key_Left: (-1, 0, 0), Qt.Key.Key_Right: (1, 0, 0),
    Qt.Key.Key_Up: (0, 1, 0), Qt.Key.Key_Down: (0, -1, 0),
    Qt.Key.Key_W: (0, 0, -1), Qt.Key.Key_S: (0, 0, 1),
}


# ================================================================================================


class DockingBench(QDialog):
    """在独立工具窗预览 XYZ 和编辑请求, 不连接服务器或启动模型.

    session 是本窗口的 ChimeraX 会话. volume 是实验图模型, 它的局部坐标已经是地图的 XYZ Å.
    scene.identity_rows 保留导出时各区域或位点的中心、计划与实际结果. identities 按原输入次序排列.
    entries 仅含已确认的决定. editing 是正在编辑的列表下标, None 表示下一次确认新增一条.
    """

    def __init__(self, session, volume, scene):
        """创建只读结果表、单条决定编辑区和待保存列表. 标记与其他模型共用场景变换."""
        main = session.ui.main_window
        super().__init__(main, Qt.WindowType.Tool)
        self.setWindowTitle("LigandSeek · Docking workbench")
        self.setObjectName("LigandSeekBench")
        self.session, self.volume = session, volume
        self.canvas = main.graphics_window
        self.rows = scene["identity_rows"]
        self.matched = {row["blob_id"] for row in self.rows if row["match_id"]}
        self.available = {row["blob_id"] for row in self.rows if row["blob_id"] is not None and
                          (scene["known_site"] or row["high_confidence"] is not None)}
        self.entries, self.editing = [], None
        self.drag_offset = None
        self.placing = False
        self.marker = None
        self.handler = session.triggers.add_handler(REMOVE_MODELS, self.remove_scene)

        self.setStyleSheet("""
            QDialog { background: #f6f8fb; color: #16304b; }
            QLabel { color: #253f59; }
            QTableWidget, QListWidget, QComboBox, QLineEdit, QDoubleSpinBox {
                background: white; color: #183550; padding: 3px; border: 1px solid #ccd7e1; border-radius: 3px; }
            QListWidget::item:selected, QTableWidget::item:selected { background: #d9ecfb; color: #103c60; }
            QPushButton { background: white; color: #16486c; border: 1px solid #b6c8d8;
                          padding: 5px 10px; border-radius: 4px; }
            QPushButton:hover { background: #e6f3fa; }
            QPushButton:checked, QPushButton#primary { background: #086865; color: white; }
            QPushButton#motion:checked { background: #b42332; border-color: #b42332; color: white; font-weight: bold; }
            QPushButton:disabled { color: #8598ac; }
        """)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(15, 14, 15, 14)
        layout.setSpacing(8)
        title = QLabel(f"<b>{scene['sample_id']}</b>　·　Exported results")
        layout.addWidget(title)
        table = self.results = QTableWidget(len(self.rows), 5)
        table.setHorizontalHeaderLabels(["Target", "Match", "Build", "Plan", "Result"])
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        table.verticalHeader().hide()
        table.verticalHeader().setDefaultSectionSize(table.fontMetrics().height() + 8)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        for n, row in enumerate(self.rows):
            name = f"Blob {row['blob_id']}" if row["blob_id"] is not None else f"Site {row['site_id']}"
            values = (name, row["match_id"], row["build_id"], " ".join(filter(None, (row["plan_action"], row["chosen_id"]))), row["status"])
            for col, text in enumerate(values):
                item = QTableWidgetItem(text or "—")
                detail = [str(row["center_xyz_A"]) + " Å"]
                for key in ("selection_source", "reason", "sampling_seed", "stereo_source", "manual_input_smiles"):
                    if row[key] is not None:
                        detail.append(key + "  " + str(row[key]))
                item.setToolTip("\n".join(detail))
                table.setItem(n, col, item)
        table.setMaximumHeight(146)
        table.cellClicked.connect(self.load_result)
        layout.addWidget(table)
        table.setVisible(bool(self.rows))
        title.setVisible(bool(self.rows))

        tools = QHBoxLayout()
        layout.addLayout(tools)
        for caption, slot in (("New site", lambda: self.leave_draft("switch") and self.new_site()),
                              ("Use center as site", self.use_center)):
            button = QPushButton(caption)
            button.setAutoDefault(False)
            tools.addWidget(button)
            button.clicked.connect(slot)
        self.place = QPushButton("Place")
        self.motion = QPushButton("Move")
        self.motion.setObjectName("motion")
        for button in (self.place, self.motion):
            button.setAutoDefault(False)
            button.setCheckable(True)
            tools.addWidget(button)
        self.place.clicked.connect(lambda active: self.pick_mode("place" if active else "browse"))
        self.motion.clicked.connect(lambda active: self.pick_mode("move" if active else "browse"))
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setMinimumHeight(38)
        layout.addWidget(self.status)

        form = QGridLayout()
        layout.addLayout(form)
        self.target = QLabel("New site")
        form.addWidget(self.target, 0, 0)
        self.action = QComboBox()
        self.action.addItems(["dock", "auto", "skip"])
        form.addWidget(self.action, 0, 1)
        self.seed = QLineEdit()
        self.seed.setPlaceholderText("Seed (optional)")
        self.seed.setValidator(QRegularExpressionValidator(QRegularExpression("[0-9]{0,10}"), self))
        form.addWidget(self.seed, 0, 2, 1, 2)
        form.addWidget(QLabel("XYZ / Å"), 1, 0)
        self.xyz = []
        for axis in range(3):
            field = QDoubleSpinBox()
            field.setRange(-1e6, 1e6)
            field.setDecimals(6)
            field.setSingleStep(0.5)
            field.setKeyboardTracking(False)
            field.valueChanged.connect(self.preview)
            form.addWidget(field, 1, axis + 1)
            self.xyz.append(field)
        form.addWidget(QLabel("Depth"), 2, 0)
        for column, key in enumerate((Qt.Key.Key_S, Qt.Key.Key_W), 1):
            move = QPushButton("Nearer" if key == Qt.Key.Key_S else "Farther")
            move.setAutoDefault(False)
            move.clicked.connect(lambda checked=False, k=key: self.step(k))
            form.addWidget(move, 2, column)
        form.addWidget(QLabel("0.5 Å / click"), 2, 3)
        self.ligands = QComboBox()
        self.ligands.addItem("Custom", "")
        for row in scene["identities"]:
            if row["valid"]:
                self.ligands.addItem(row["id"] + "  " + (row["ccd"] or ""), row["smiles"])
        self.smiles = QLineEdit()
        self.smiles.setPlaceholderText("SMILES · optional for Blob overrides")
        self.ligands.activated.connect(lambda i: self.smiles.setText(self.ligands.itemData(i)))
        self.smiles.textEdited.connect(lambda _: self.ligands.setCurrentIndex(0))
        form.addWidget(self.ligands, 3, 0)
        form.addWidget(self.smiles, 3, 1, 1, 3)
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        self.notice.setMinimumHeight(34)
        layout.addWidget(self.notice)
        self.confirm = QPushButton("Add decision")
        self.confirm.setObjectName("primary")
        self.confirm.setAutoDefault(False)
        self.confirm.clicked.connect(self.apply_decision)
        layout.addWidget(self.confirm)
        layout.addWidget(QLabel("<b>Next run</b>　·　Select a row to edit it"))
        self.queue = QListWidget()
        self.queue.setMaximumHeight(117)
        self.queue.itemClicked.connect(self.edit_decision)
        layout.addWidget(self.queue)
        footer = QHBoxLayout()
        layout.addLayout(footer)
        for caption, slot in (("Remove", self.remove_entry), ("Import…", self.load_file), ("Save as…", self.save_file)):
            button = QPushButton(caption)
            button.setAutoDefault(False)
            button.clicked.connect(slot)
            footer.addWidget(button)
        self.resize(550, 660)
        area = main.graphicsArea()
        self.move(area.mapToGlobal(QPoint(max(10, area.width() - self.width() - 18), 24)))
        self.new_site()
        # 只监听画布和工具窗按钮. 命令行、数值框、列表、下拉菜单等保留自己的按键语义.
        for surface in (self.canvas, self.canvas.widget, *self.findChildren(QPushButton)):
            surface.installEventFilter(self)

    def set_center(self, xyz):
        """同时写入三轴 (3,) Å, 三项均就绪才更新预览, 不提交决定."""
        for field, value in zip(self.xyz, xyz):
            field.blockSignals(True)
            field.setValue(float(value))
            field.blockSignals(False)
        if self.isVisible():
            self.preview()

    def preview(self):
        """只显示当前编辑点. (3,) XYZ Å 始终相对实验图, 颜色只反映是否处于移动模式."""
        xyz = tuple(field.value() for field in self.xyz)
        color = (237, 35, 48, 255) if self.motion.isChecked() else (246, 130, 34, 255)
        if self.marker is None or self.marker.deleted:
            markers = MarkerSet(self.session, "Docking preview")
            self.session.models.add([markers])
            self.marker = markers.create_marker(xyz, color, 1.25)
        self.marker.structure.scene_position = self.volume.scene_position
        self.marker.coord = xyz
        self.marker.color = color
        self.marker.display = True

    def pick_mode(self, mode):
        """Place 只等一次落点, Move 持续到用户结束移动或离开当前编辑任务. 两者都只编辑独立位点."""
        self.drag_offset = None
        self.placing = False
        self.place.setChecked(mode == "place")
        self.motion.setChecked(mode == "move")
        self.place.setText("Cancel place" if mode == "place" else "Place")
        self.motion.setText("Finish move" if mode == "move" else "Move")
        if mode != "browse":
            self.use_center()
        if mode == "place":
            self.status.setText("Place · Click an atom to snap to its center, or click elsewhere at the current depth.")
        elif mode == "move":
            self.motion.setFocus()
            self.status.setText(f"<b>Moving {self.target.text()}</b> · Drag the red point or use the arrow keys.<br>"
                                "W deeper · S nearer · 0.5 Å per step")
        else:
            self.status.setText("Browse · Place a point or move the current site.")
            if self.isVisible() and self.marker is not None and not self.marker.deleted and self.marker.display:
                self.preview()

    def step(self, key):
        """按当前视角平移 0.5 Å. 相机和实验图分别对方向做正逆变换, 平移量不参与方向计算."""
        if self.blob is not None:
            self.use_center()
        camera = self.session.main_view.camera
        direction = camera.position.transform_vector(STEPS[key])  # (3,), 场景中向右、向上或沿视线的有符号单位向量.
        delta = self.volume.scene_position.inverse().transform_vector(direction)
        self.set_center(np.array([f.value() for f in self.xyz]) + 0.5 * delta)

    def eventFilter(self, widget, event):
        """只消费编辑位点的事件. 返回 False 时 ChimeraX 继续按原鼠标绑定处理完整的拖动过程.

        鼠标在窗口左上角为原点, Y 向下. 相机射线、原子中心和拖动偏移在场景系中计算,
        最终对落点做实验图逆变换, 写回地图局部 (X, Y, Z) Å. 拖动保持预览球中心的深度.
        """
        if not self.isVisible() or not (self.place.isChecked() or self.motion.isChecked()):
            return False
        kind = event.type()
        if kind in (QEvent.Type.ShortcutOverride, QEvent.Type.KeyPress, QEvent.Type.KeyRelease):
            if (not self.motion.isChecked() or event.key() not in STEPS
                    or event.modifiers() not in (Qt.KeyboardModifier.NoModifier, Qt.KeyboardModifier.KeypadModifier)
                    or QApplication.activePopupWidget() or QApplication.activeModalWidget()):
                return False
            # 系统长按会重复产生 KeyPress. 不在 ShortcutOverride 或 KeyRelease 再移动一次.
            event.accept()
            if kind == QEvent.Type.KeyPress:
                self.step(event.key())
            return True
        if widget is not self.canvas:
            return False

        left = Qt.MouseButton.LeftButton
        if kind == QEvent.Type.MouseButtonRelease and event.button() == left:
            handled = self.drag_offset is not None or self.placing
            self.drag_offset = None
            self.placing = False
            return handled
        if kind == QEvent.Type.MouseButtonPress and event.button() == left:
            self.placing = False
            self.drag_offset = None
            if event.modifiers():
                return False
        elif kind == QEvent.Type.MouseMove and event.buttons() & left:
            if self.placing:
                return True
            if self.drag_offset is None:
                return False
        else:
            return False

        view = self.session.main_view
        pos = event.position()
        transform = self.volume.scene_position
        anchor = transform * tuple(f.value() for f in self.xyz)
        if self.place.isChecked():
            # 只保留原子球与其父模型的拾取路径. 表面、键和 MarkerSet 里的伪原子不能作为吸附来源.
            hit = view.picked_object(pos.x(), pos.y(), exclude=lambda d: (
                not d.pickable or isinstance(d, (Volume, MarkerSet))
                or (not d.empty_drawing() and not isinstance(d, AtomsDrawing))))
            self.pick_mode("move")
            self.placing = True
            if isinstance(hit, PickedAtom):
                atom = hit.atom
                self.set_center(transform.inverse() * atom.scene_coord)
                self.notice.setText(f"Snapped to {atom}.")
                return True
            self.notice.setText("No atom hit. Placed at the current depth.")
        elif kind == QEvent.Type.MouseButtonPress:
            if self.marker.deleted or not self.marker.display or not self.marker.structure.visible:
                return False
            # win_coord 的 Y 从下向上计数. 至少保留 6 个界面像素供缩小时抓取, 不对前方表面做拾取.
            x, y, _ = view.win_coord(anchor)
            radius = max(6.0, self.marker.radius / view.pixel_size(anchor))
            if np.hypot(pos.x() - x, pos.y() - (view.window_size[1] - y)) > radius:
                return False

        # 射线与过球心的等深平面相交. 按下时记住抓取位置与球心的差, 避免拖动第一帧发生跳跃.
        origin, ray = view.camera.ray(pos.x(), pos.y(), view.window_size)
        normal = view.camera.view_direction()
        point = origin + ray * (np.dot(anchor - origin, normal) / np.dot(ray, normal))
        if self.placing:
            self.set_center(transform.inverse() * point)
        elif kind == QEvent.Type.MouseButtonPress:
            self.drag_offset = anchor - point
        else:
            self.set_center(transform.inverse() * (point + self.drag_offset))
        return True

    def draft(self):
        """比较当前目标和输入值, 忽略相机、预览颜色等不写入决定的显示状态."""
        return (self.blob, self.action.currentText(), self.smiles.text().strip(),
                self.seed.text(), tuple(f.value() for f in self.xyz))

    def leave_draft(self, operation):
        """切换目标或另存前解决未确认修改. 删除和导入会移除原决定, 只提供明确放弃或返回两项."""
        if self.draft() == self.initial and not (operation == "import" and self.entries):
            return True
        dialog = QMessageBox(self)
        dialog.setWindowTitle("Unconfirmed changes")
        role = QMessageBox.ButtonRole
        keep = None
        if operation == "import":
            dialog.setWindowTitle("Import decisions")
            dialog.setText("Replace Next run and any unconfirmed edits with the imported file?")
            label = "Replace"
        elif operation == "remove":
            dialog.setText(f"Remove {self.target.text()} and discard your edits?")
            label = "Remove"
        else:
            dialog.setText(f"Keep your changes to {self.target.text()} in Next run?")
            keep = dialog.addButton("Confirm and continue", role.AcceptRole)
            label = "Discard and continue"
        discard = dialog.addButton(label, role.DestructiveRole)
        back = dialog.addButton("Return to editing", role.RejectRole)
        dialog.setDefaultButton(back)
        dialog.exec()
        if dialog.clickedButton() is discard:
            if operation == "save":
                self.refresh()
            return True
        if keep is not None and dialog.clickedButton() is keep and self.apply_decision():
            return True
        self.queue.setCurrentRow(-1 if self.editing is None else self.editing)
        self.results.clearSelection()
        if self.motion.isChecked():
            self.motion.setFocus()
        return False

    def select_target(self, blob):
        """已有区域只允许改选择与种子. 编辑坐标需先转为独立 XYZ 位点."""
        self.blob = blob
        if blob is None:
            # editing 是混合列表下标. 仅前面的独立位点占用 Site 编号, 新草稿按追加位置预览.
            site = sum("blob_id" not in d for d in self.entries[:self.editing])
            self.target.setText(f"Site {site}" + (" · Draft" if self.editing is None else ""))
        else:
            self.target.setText(f"Blob {blob}")
        self.action.setEnabled(blob is not None)
        self.smiles.setPlaceholderText("SMILES · required for a site" if blob is None else "SMILES · optional for Blob overrides")
        for field in self.xyz:
            field.setEnabled(blob is None)
        self.confirm.setText("Add decision" if self.editing is None else "Update decision")

    def new_site(self):
        """以当前旋转中心开始一条空白决定. 输入区与已确认列表分别维护."""
        self.pick_mode("browse")
        self.editing = None
        self.queue.setCurrentRow(-1)
        self.results.clearSelection()
        self.select_target(None)
        self.action.setCurrentText("dock")
        self.seed.clear()
        self.smiles.clear()
        self.ligands.setCurrentIndex(0)
        self.set_center(self.volume.scene_position.inverse() * self.session.main_view.center_of_rotation)
        self.initial = self.draft()
        self.notice.setText("XYZ uses map coordinates. Confirm to add this site to Next run.")

    def use_center(self):
        """从区域派生独立位点, 原区域的决定保持不变."""
        if self.blob is not None:
            source = self.blob
            self.editing = None
            self.queue.setCurrentRow(-1)
            self.select_target(None)
            self.action.setCurrentText("dock")
            self.notice.setText(f"Draft from Blob {source}. The original Blob stays unchanged.")
        self.preview()

    def load_result(self, index, column=0):
        """选择已导出的行. 预览其中心, 用户可从这里再加入一条决定."""
        if not self.leave_draft("switch"):
            return
        row = self.rows[index]
        self.new_site()
        self.results.selectRow(index)
        # 只在点云中显示、没有进入 Find 候选清单的区域不能靠编号干预. selected=False 仍是有效候选.
        number = row["blob_id"] if row["blob_id"] in self.available else None
        if number is not None:
            existing = next((i for i, d in enumerate(self.entries) if d.get("blob_id") == number), None)
            if existing is not None:
                self.queue.setCurrentRow(existing)
                self.edit_decision(self.queue.currentItem())
                return
        self.select_target(number)
        self.set_center(row["center_xyz_A"])
        self.smiles.setText(row["manual_input_smiles"] or (row["chosen_smiles"] if number is None else "") or "")
        self.initial = self.draft()
        if number is None:
            self.notice.setText("This copies the exported site. Confirm to add it to the next run.")
        elif number in self.matched:
            self.notice.setText("Keep SMILES empty to use Match, or choose an input below.")
        else:
            self.notice.setText("No Match assignment. Choose an input or enter a SMILES to dock.")

    def edit_decision(self, item):
        """按文件下标编辑待保存的决定, 同坐标的两条请求可以分别修改."""
        # 确认草稿会重绘列表并销毁旧的 QListWidgetItem. 先保存目标下标, 确认只会原位修改或在末尾追加.
        index = self.queue.row(item)
        if index == self.editing:
            if self.motion.isChecked():
                self.motion.setFocus()
            return
        if not self.leave_draft("switch"):
            return
        self.editing = index
        self.queue.setCurrentRow(index)
        self.results.clearSelection()
        edit = self.entries[self.editing]
        number = edit.get("blob_id")
        self.select_target(number)
        self.action.setCurrentText(edit.get("action", "auto" if number is not None else "dock"))
        self.smiles.setText(edit.get("smiles", ""))
        self.ligands.setCurrentIndex(0)
        self.seed.setText(str(edit.get("seed", "")))
        center = edit.get("center_xyz_A")
        if number is not None:
            center = next((r["center_xyz_A"] for r in self.rows if r["blob_id"] == number), None)
        if center is not None:
            self.set_center(center)
        self.initial = self.draft()
        self.pick_mode("move" if self.motion.isChecked() and number is None else "browse")
        self.notice.setText(f"Editing {self.target.text()}. Confirm to update it.")

    def apply_decision(self):
        """确认后写入内存列表并返回 True. Blob 以编号唯一定位, XYZ 以列表位置区分.

        输入不完整时保留编辑目标, 用户可以填好 SMILES 或修改种子后再次确认.
        独立位点只含原图坐标 center_xyz_A、smiles 和可选的 seed. 草稿来源和显示编号只留在窗口.
        """
        text = self.smiles.text().strip()
        seed = self.seed.text().strip()
        if seed and int(seed) >= 2**32:
            self.notice.setText("Use a seed from 0 to 4294967295.")
            return
        if self.blob is None:
            if not text:
                self.notice.setText("Choose an input or enter a SMILES for this site.")
                return
            entry = {"center_xyz_A": [f.value() for f in self.xyz], "smiles": text}
        else:
            entry = {"blob_id": self.blob, "action": self.action.currentText()}
            if entry["action"] == "dock" and not text and self.blob not in self.matched:
                self.notice.setText("No Match assignment. Choose an input or enter a SMILES to dock.")
                return
            if text and entry["action"] != "skip":
                entry["smiles"] = text
        if seed:
            entry["seed"] = int(seed)
        if self.editing is None:
            self.entries.append(entry)
        else:
            self.entries[self.editing] = entry
        self.refresh()
        return True

    def remove_entry(self):
        """只移除列表中明确选中的待保存决定, 场景和历史结果均不改动."""
        if self.editing is not None and self.queue.currentRow() == self.editing and self.leave_draft("remove"):
            self.entries.pop(self.editing)
            self.refresh()

    def refresh(self):
        """按已确认的顺序重绘待保存列表. 每一条 XYZ 都占用独立的站点序号."""
        self.queue.clear()
        site_id = 0
        for entry in self.entries:
            if "blob_id" in entry:
                name = f"Blob {entry['blob_id']}   {entry.get('action', 'auto')}"
            else:
                name = f"Site {site_id}   " + ", ".join(f"{v:.3f}" for v in entry["center_xyz_A"])
                site_id += 1
            self.queue.addItem(name + "   " + entry.get("smiles", ""))
        self.new_site()
        if self.marker is not None and not self.marker.deleted:
            self.marker.display = False
        self.notice.setText(f"{len(self.entries)} confirmed. Save as decisions.json to send to the server.")

    def load_file(self):
        """读入一个用户选定的 JSON 数组. 重复区域编号或无法解析时保留原列表."""
        name, _ = QFileDialog.getOpenFileName(self, "Import decisions", "", "JSON (*.json)")
        if not name:
            return
        try:
            entries = json.loads(Path(name).read_text(encoding="utf-8-sig"))
            if not isinstance(entries, list) or not all(isinstance(d, dict) for d in entries):
                self.notice.setText("Choose a decisions.json list. Your edits are unchanged.")
                return
            numbers = [d["blob_id"] for d in entries if "blob_id" in d]
            if not set(numbers) <= self.available:
                self.notice.setText("A Blob is missing from this run. Check the file or use a site.")
                return
            if len(numbers) != len(set(numbers)):
                self.notice.setText("Duplicate blob_id. Use separate XYZ sites for repeated docking.")
                return
            for item in entries:
                if (("blob_id" in item) == ("center_xyz_A" in item)
                        or not isinstance(item.get("smiles", ""), str)
                        or type(item.get("seed", 0)) is not int or not 0 <= item.get("seed", 0) < 2**32
                        or item.get("action", "dock") not in ("auto", "dock", "skip")):
                    self.notice.setText("Check target, action, SMILES and seed. Your edits are unchanged.")
                    return
                if ("blob_id" in item and item.get("action") == "dock" and item["blob_id"] not in self.matched
                        and not item.get("smiles", "").strip()):
                    self.notice.setText("A Blob without Match needs a SMILES to dock. Your edits are unchanged.")
                    return
                if "blob_id" not in item:
                    x, y, z = item["center_xyz_A"]
                    if item.get("action", "dock") != "dock" or not item.get("smiles", "").strip() or not np.isfinite([x, y, z]).all():
                        self.notice.setText("Each site needs a SMILES and three finite coordinates.")
                        return
        except (OSError, KeyError, ValueError, TypeError) as error:
            self.notice.setText("Cannot import decisions. " + str(error))
            return
        if self.leave_draft("import"):
            self.entries = entries
            self.refresh()

    def save_file(self):
        """仅另存已确认的请求. 面板中的 L 编号和未提交的标记不写入 JSON."""
        if not self.leave_draft("save"):
            return
        name, _ = QFileDialog.getSaveFileName(self, "Save decisions", "decisions.json", "JSON (*.json)")
        if name:
            Path(name).write_text(json.dumps(self.entries, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            self.notice.setText(f"Saved {len(self.entries)} decisions to {name}")

    def hideEvent(self, event):
        """隐藏窗口时不接管主视窗鼠标, 关闭预览标记."""
        self.pick_mode("browse")
        if self.marker is not None and not self.marker.deleted:
            self.marker.display = False
        super().hideEvent(event)

    def remove_scene(self, trigger, removed):
        """随实验图解除事件监听. 用户保存的普通 CXS 不依赖本窗口."""
        if self.volume in removed:
            self.handler.remove()
            self.canvas.removeEventFilter(self)
            self.canvas.widget.removeEventFilter(self)
            self.hide()
            self.deleteLater()
