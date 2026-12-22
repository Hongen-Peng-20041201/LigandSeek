"""在独立 ChimeraX 图形窗口用 File > Open 运行本测试. 无需服务器或样本, 不写入决定文件.

测试直接加载仓库中的工作台. 使用临时模型模拟变换后的实验图坐标系, 结束时关闭测试模型.
"""

from pathlib import Path
from runpy import run_path

import numpy as np
from Qt.QtCore import QEvent, QPointF, Qt
from Qt.QtGui import QKeyEvent, QMouseEvent
from Qt.QtWidgets import QApplication
from chimerax.core.models import Model
from chimerax.geometry import rotation, translation
from chimerax.graphics.camera import OrthographicCamera


def check_site_move(session):
    """用实际画布派发 Qt 事件, 验证相机方向、拖动偏移、输入框和混合决定的编号与写入."""
    view = session.main_view
    if session.models.list():
        raise RuntimeError("Run the site test in a fresh ChimeraX window.")
    source = Path(__file__).resolve().parents[1] / "visualization" / "bench.py"
    bench = run_path(str(source))["DockingBench"]
    volume = Model("Test map frame", session)
    session.models.add([volume])
    original = view.camera
    view.camera = OrthographicCamera()
    view.camera.field_width = 160
    view.camera.position = rotation((0, 1, 0), 37)
    volume.scene_position = translation((3, 5, 8)) * rotation((0, 0, 1), 21)
    scene = dict(sample_id="test", identities=[], identity_rows=[])
    panel = bench(session, volume, scene)
    panel.show()
    QApplication.processEvents()

    def xyz():
        return np.array([field.value() for field in panel.xyz])

    def press(widget, key, repeat=False):
        for kind in (QEvent.Type.KeyPress, QEvent.Type.KeyRelease):
            text = chr(key).lower() if key < 128 else ""
            event = QKeyEvent(kind, key, Qt.KeyboardModifier.NoModifier, text, repeat, 1)
            QApplication.sendEvent(widget, event)

    def mouse(kind, x, y):
        point = QPointF(x, y)
        left, none = Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton
        button = none if kind == QEvent.Type.MouseMove else left
        buttons = none if kind == QEvent.Type.MouseButtonRelease else left
        event = QMouseEvent(kind, point, point, point, button, buttons, Qt.KeyboardModifier.NoModifier)
        QApplication.sendEvent(panel.canvas, event)

    try:
        panel.entries = [{"blob_id": 9, "action": "skip"}]
        panel.refresh()
        panel.place.click()
        down, up = QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease
        mouse(down, 100, 90)
        mouse(up, 100, 90)
        assert panel.motion.isChecked() and panel.motion.text() == "Finish move"
        assert "Moving Site 0" in panel.status.text()
        camera_axes = view.camera.position.axes()
        key = Qt.Key
        for k, axis, sign in ((key.Key_Right, 0, 1), (key.Key_Left, 0, -1),
                              (key.Key_Up, 1, 1), (key.Key_Down, 1, -1),
                              (key.Key_W, 2, -1), (key.Key_S, 2, 1)):
            start = xyz()
            press(panel.canvas, k)
            delta = volume.scene_position.transform_vector(xyz() - start)
            np.testing.assert_allclose(delta, 0.5 * sign * camera_axes[axis], atol=2e-6)

        start = xyz()
        for _ in range(3):
            press(panel.motion, key.Key_W, repeat=True)
        np.testing.assert_allclose(np.linalg.norm(xyz() - start), 1.5, atol=5e-6)
        start = xyz()
        press(panel.smiles, key.Key_W)
        assert panel.smiles.text() == "w"
        np.testing.assert_array_equal(xyz(), start)

        # 从球心右侧按下, 向右下拖动. 球心应只增加相对位移, 深度不变.
        mouse(down, 104, 90)
        mouse(QEvent.Type.MouseMove, 124, 100)
        mouse(up, 124, 100)
        delta = volume.scene_position.transform_vector(xyz() - start)
        expected = view.pixel_size(panel.marker.scene_coord) * (20 * camera_axes[0] - 10 * camera_axes[1])
        np.testing.assert_allclose(delta, expected, atol=3e-6)
        assert panel.motion.isChecked()
        panel.motion.click()
        assert len(panel.entries) == 1
        panel.smiles.setText("CCO")
        point = list(xyz())
        panel.confirm.click()
        assert panel.entries[1] == {"center_xyz_A": point, "smiles": "CCO"}
        panel.edit_decision(panel.queue.item(1))
        panel.motion.click()
        press(panel.canvas, key.Key_S)
        panel.confirm.click()
        assert len(panel.entries) == 2 and panel.entries[1]["center_xyz_A"] != point
        assert not panel.motion.isChecked()
        session.logger.info("Site movement checks passed.")
    finally:
        panel.hide()
        models = [volume]
        if panel.marker is not None and not panel.marker.deleted:
            models.append(panel.marker.structure)
        session.models.close(models)
        view.camera = original


check_site_move(session)
