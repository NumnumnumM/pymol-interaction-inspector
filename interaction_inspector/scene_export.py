"""Export the current camera as a ray-traced PNG with sharp 2D captions.

The native scene is touched only inside a reversible, undo-paused transaction.
CGO screen glyphs are excluded from the ray image and painted with Qt at the
output resolution. Molecular cylinders retain their world-space radii, so
their width scales with the camera and output size without changing styles.
"""

from collections import Counter
from contextlib import contextmanager
from math import radians, tan
from pathlib import Path
import os
import tempfile

from pymol import cmd
from .qt_compat import QtCore, QtGui, QtWidgets

from . import bridge
from .structure_guard import check_signature, _pause_undo


MIN_EDGE, MAX_EDGE = 512, 6144
PUBLICATION_PRESET = {
    "ray_trace_mode": 1,
    "ray_shadows": 0,
    "ambient": 0.45,
    "direct": 0.55,
    "spec_reflect": 0.25,
    "depth_cue": 0,
    "ray_trace_gain": 0.005,
}
TYPE_NAMES = {
    "hbond": "H bond", "hydrophobic": "Hydrophobic", "salt_bridge": "Salt bridge",
    "pi_stacking": "\u03c0 stacking", "cation_pi": "Cation\u2013\u03c0", "water_bridge": "Water bridge",
    "halogen_bond": "Halogen bond", "metal_coordination": "Metal coord.",
}


def export_dimensions(viewport, long_edge):
    """Keep the current camera aspect ratio; custom sizes are memory bounded."""
    if isinstance(long_edge, bool) or int(long_edge) != long_edge or not MIN_EDGE <= int(long_edge) <= MAX_EDGE:
        raise ValueError("图片最长边须为 {}\u2013{} 的整数像素。".format(MIN_EDGE, MAX_EDGE))
    width, height = map(int, viewport)
    if min(width, height) <= 0:
        raise ValueError("当前三维视口尺寸无效。")
    factor = int(long_edge) / max(width, height)
    return max(1, round(width * factor)), max(1, round(height * factor))


def validate_scene_source(result):
    """Reject detached, retired or changed analyses before touching the scene."""
    guard = bridge.result_guard(result)
    if guard is None:
        raise bridge.SourceChangedError("本次分析没有有效的三维来源，请重新分析后导出图片。")
    current, reason = check_signature(guard)
    if not current:
        raise bridge.SourceChangedError(reason or "结构已变化，请重新分析后导出图片。")
    if result["name"] not in cmd.get_names("group_objects"):
        raise bridge.SourceChangedError("本次分析的三维结果组已清除，请重新分析。")


class _Projection:
    def __init__(self, view, viewport, fov, ortho):
        self.view, (self.width, self.height), self.ortho = view, viewport, ortho
        self.focal = min(viewport) / (2 * tan(radians(max(1., min(179., fov))) / 2))

    def camera_point(self, point):
        delta = [p - origin for p, origin in zip(point, self.view[12:15])]
        return tuple(self.view[9+i] + sum(delta[j] * self.view[3*j+i] for j in range(3)) for i in range(3))

    def project(self, point):
        x, y, z = self.camera_point(point)
        scale = self.focal / max(.001, -self.view[11] if self.ortho else -z)
        return self.width / 2 + x * scale, self.height / 2 - y * scale

    def visible(self, point):
        depth = -self.camera_point(point)[2]
        x, y = self.project(point)
        return max(.001, self.view[15]) <= depth <= self.view[16] and 0 <= x <= self.width and 0 <= y <= self.height


def _enabled():
    # get_vis retains local enabled flags, including objects inside a disabled
    # group. They are restored independently, without ever enabling all objects.
    return {name: bool(data[0]) for name, data in cmd.get_vis().items()}


def _actually_enabled(name, flags, group=None):
    return flags.get(name, False) and (not group or flags.get(group, False))


def _caption_snapshot(result, visible_indices, flags):
    """Capture presentation metadata without refreshing/rebuilding live CGOs."""
    scene = bridge._SCENES[result["name"]]
    display = bridge._FOCUS_DISPLAYS.get(result["name"])
    allowed = set(range(len(result["interactions"]))) if visible_indices is None else set(visible_indices)
    captions, hidden_labels, annotations = [], [], []
    if display is not None:
        shown = _actually_enabled(display.geometry_name, flags, result["name"])
        indices = tuple(i for i in display.displayed_indices if i in allowed) if shown else ()
        if _actually_enabled(display.annotation_name, flags, result["name"]):
            captions = [dict(spec) for spec in display._specs
                        if set(spec.get("source_indices", ())) & set(indices)]
            annotations.append(display.annotation_name)
        return indices, captions, hidden_labels, annotations
    indices = tuple(i for kind, members in scene.row_indices.items()
                    if _actually_enabled(result["scene_objects"].get(kind), flags, result["name"])
                    for i in members if i in allowed)
    if not flags.get(result["name"], False):
        return (), captions, hidden_labels, annotations
    live = {}
    cmd.iterate("%" + scene.scope,
                "live[(model,rank,segi,chain,resi,resn,name,alt)] = (model,index,reps)",
                space={"live": live})
    from pymol.constants import repmasks
    for residue, (anchor, text) in scene.anchors.items():
        atom = live.get(anchor)
        if anchor not in scene.labels or atom is None or not atom[2] & repmasks["labels"] or not flags.get(atom[0], False):
            continue
        hidden_labels.append((atom[0], atom[1]))
        captions.append(dict(text=text, anchor=scene.anchor_positions[residue],
                             color=(.94, .96, 1.), role="residue",
                             below=scene.roles[residue] == "B", overview=True))
    return indices, captions, hidden_labels, annotations


@contextmanager
def _render_transaction(background, hidden_labels, annotations, publication_preset=False):
    base_settings = ("bg_rgb", "bg_gradient", "opaque_background", "ray_opaque_background", "antialias")
    settings = base_settings + (tuple(PUBLICATION_PRESET) if publication_preset else ())
    old_settings = {name: cmd.get(name) for name in settings}
    old_view, old_state, old_viewport = tuple(cmd.get_view()), cmd.get_state(), tuple(cmd.get_viewport())
    old_flags = _enabled()
    from .residue_scene import _indices
    selection = _indices(hidden_labels)
    with _pause_undo():
        try:
            for name in annotations:
                cmd.disable(name)
            if hidden_labels:
                cmd.hide("labels", selection)
            cmd.set("antialias", 2, quiet=1)
            if publication_preset:
                for key, val in PUBLICATION_PRESET.items():
                    cmd.set(key, val, quiet=1)
            if background == "current":
                # The live viewport always displays its background. Native
                # PyMOL defaults can nevertheless make ray PNGs transparent;
                # reserve alpha for the explicit Transparent option.
                cmd.set("opaque_background", 1, quiet=1)
                cmd.set("ray_opaque_background", 1, quiet=1)
            if background in ("white", "transparent"):
                cmd.set("bg_gradient", 0, quiet=1)
                cmd.set("opaque_background", int(background == "white"), quiet=1)
                cmd.set("ray_opaque_background", int(background == "white"), quiet=1)
                if background == "white":
                    cmd.bg_color("white")
            yield
        finally:
            # Try every restoration even when rendering or a single native
            # restore fails. Never recreate a deleted object or source analysis.
            errors = []
            def restore(function, *args, **kwargs):
                try:
                    function(*args, **kwargs)
                except Exception as error:
                    errors.append(error)
            for name, value in old_settings.items():
                restore(cmd.set, name, value, quiet=1)
            if hidden_labels:
                restore(cmd.show, "labels", selection)
            names = set(cmd.get_names("all"))
            for name in annotations:
                if name in names:
                    restore(cmd.enable if old_flags.get(name) else cmd.disable, name)
            if cmd.get_state() != old_state:
                restore(cmd.set, "state", old_state, quiet=1)
            if tuple(cmd.get_viewport()) != old_viewport:
                restore(cmd.viewport, *old_viewport)
            if tuple(cmd.get_view()) != old_view:
                restore(cmd.set_view, old_view, animate=0)
            restore(cmd.refresh)
            if errors:
                raise RuntimeError("图片导出后的三维场景恢复未完成：" + str(errors[0])) from errors[0]


def _font(cap_px):
    font = QtGui.QFont("Arial")
    if not QtGui.QFontMetricsF(font).inFont("A"):
        # The Qt offscreen platform can start with an empty font database on
        # Windows. Register an existing OS font in memory; no installation or
        # user-runtime write is needed. Normal desktop sessions skip this path.
        fonts = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
        for filename in ("arial.ttf", "segoeui.ttf"):
            candidate = fonts / filename
            if candidate.is_file():
                font_id = QtGui.QFontDatabase.addApplicationFont(str(candidate))
                families = QtGui.QFontDatabase.applicationFontFamilies(font_id)
                if families:
                    font = QtGui.QFont(families[0])
                    break
    font.setPixelSize(max(1, round(cap_px / .72)))
    metrics = QtGui.QFontMetricsF(font)
    if metrics.capHeight() > 0:
        font.setPixelSize(max(1, round(font.pixelSize() * cap_px / metrics.capHeight())))
    return font


def _overlap(first, second):
    return max(0., min(first.right(), second.right()) - max(first.left(), second.left())) * max(
        0., min(first.bottom(), second.bottom()) - max(first.top(), second.top()))


def _caption_boxes(captions, projection, scale):
    """Keep captions attached to endpoints/segments at output pixel density."""
    from .focus_display import FocusDisplay
    placed, result = [], []
    role_order = {"distance": 0, "atom": 1, "water": 2, "residue": 3}
    multiple = sum(spec["role"] == "distance" for spec in captions) > 1
    for spec in sorted(captions, key=lambda item: role_order.get(item["role"], 3)):
        if not projection.visible(spec["anchor"]):
            continue
        cap = 12 * scale * {"distance": .90, "atom": .72, "water": .72, "residue": .78}[spec["role"]]
        font = _font(cap)
        metrics = QtGui.QFontMetricsF(font)
        pad = 1.5 * scale
        width, height = metrics.horizontalAdvance(spec["text"]) + 2*pad, metrics.height() + 2*pad
        if spec.get("overview"):
            x, y = projection.project(spec["anchor"])
            y += 12*scale if spec.get("below") else -12*scale
            candidates = [((x-width/2, y-height/2, width, height), {})]
        else:
            candidates = FocusDisplay._attached_candidates(spec, projection, width, height, scale, multiple)
        for box, _metadata in candidates:
            rectangle = QtCore.QRectF(*box)
            margin = 2 * scale
            if rectangle.left() < margin or rectangle.top() < margin or rectangle.right() > projection.width-margin or rectangle.bottom() > projection.height-margin:
                continue
            if any(_overlap(rectangle, previous) > 0 for previous in placed):
                continue
            placed.append(rectangle)
            result.append((spec, rectangle, font, pad))
            break
    return result


def _paint_captions(painter, captions, projection, scale):
    for spec, rectangle, font, pad in _caption_boxes(captions, projection, scale):
        path = QtGui.QPainterPath()
        path.addText(rectangle.x()+pad, rectangle.y()+pad+QtGui.QFontMetricsF(font).ascent(), font, spec["text"])
        pen = QtGui.QPen(QtGui.QColor(9, 13, 19, 235))
        pen.setWidthF(1.6 * scale)
        pen.setJoinStyle(QtCore.Qt.RoundJoin)
        painter.setPen(pen)
        painter.setBrush(QtGui.QColor(9, 13, 19, 235))
        painter.drawPath(path)
        # Fill after the outline. Stroking and filling in one draw lets the
        # black pen cover thin letter interiors at small cap heights.
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor.fromRgbF(*spec["color"]))
        painter.drawPath(path)


def _endpoint(result, row, side):
    atom = result["atoms"].get(row[side+"_ids"][0], {})
    return "{} {}{}".format(atom.get("resn", ""), atom.get("resi", ""),
                           " ("+atom["chain"]+")" if atom.get("chain") else "").strip()


def _paint_legend(painter, result, indices, width, height, scale, title, legend):
    from .i18n import tr
    margin, pad, line = 18*scale, 12*scale, 21*scale
    if title:
        font = _font(12*scale)
        metrics = QtGui.QFontMetricsF(font)
        text = metrics.elidedText(tr(title), QtCore.Qt.ElideRight, max(1, int(width-2*margin-2*pad)))
        rect = QtCore.QRectF(margin, margin, metrics.horizontalAdvance(text)+2*pad, line+pad)
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor(250, 252, 255, 228))
        painter.drawRoundedRect(rect, 4*scale, 4*scale)
        painter.setPen(QtGui.QColor(25, 35, 46))
        painter.setFont(font)
        painter.drawText(rect.adjusted(pad, 0, -pad, 0), QtCore.Qt.AlignVCenter, text)
    if not legend or not indices:
        return
    counts = Counter(result["interactions"][i]["type"] for i in indices)
    entries = [(kind, "{}  \u00b7  {}".format(tr(TYPE_NAMES[kind]), counts[kind])) for kind in TYPE_NAMES if counts[kind]]
    endpoints = sorted({(_endpoint(result, result["interactions"][i], "a"), _endpoint(result, result["interactions"][i], "b")) for i in indices})
    detail = "A: {}   B: {}".format(*endpoints[0]) if len(endpoints) == 1 else "{} contacts \u00b7 {} residue pairs".format(len(indices), len(endpoints))
    font = _font(9*scale)
    metrics = QtGui.QFontMetricsF(font)
    max_width = width-2*margin-2*pad
    detail = metrics.elidedText(detail, QtCore.Qt.ElideRight, max(1, int(max_width)))
    panel_width = min(width-2*margin, max(metrics.horizontalAdvance(detail), *(metrics.horizontalAdvance(text)+26*scale for _kind, text in entries))+2*pad)
    panel_height = (len(entries)+1)*line+2*pad
    rect = QtCore.QRectF(margin, height-margin-panel_height, panel_width, panel_height)
    painter.setPen(QtCore.Qt.NoPen)
    painter.setBrush(QtGui.QColor(250, 252, 255, 232))
    painter.drawRoundedRect(rect, 5*scale, 5*scale)
    painter.setFont(font)
    y = rect.y()+pad
    for kind, text in entries:
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor.fromRgbF(*bridge.COLORS[kind]))
        painter.drawEllipse(QtCore.QPointF(rect.x()+pad+4*scale, y+line/2), 3.6*scale, 3.6*scale)
        painter.setPen(QtGui.QColor(37, 48, 61))
        painter.drawText(QtCore.QRectF(rect.x()+pad+19*scale, y, panel_width-pad-19*scale, line), QtCore.Qt.AlignVCenter, text)
        y += line
    painter.setPen(QtGui.QColor(80, 91, 104))
    painter.drawText(QtCore.QRectF(rect.x()+pad, y, panel_width-2*pad, line), QtCore.Qt.AlignVCenter, detail)


def export_scene_png(result, path, long_edge=2048, background="current", *,
                     legend=True, title="", visible_indices=None, publication_preset=False):
    """Atomically save the current scene, preserving camera, styles and visibility.

    Call on the PyMOL/Qt thread. ``long_edge`` is 512\u20136144 pixels; the
    viewport aspect ratio is preserved. The return value is ``(width,height)``.
    A closed/changed source is rejected even if its historical data still exist.
    """
    if background not in ("current", "white", "transparent"):
        raise ValueError("图片背景须为 current、white 或 transparent。")
    destination = Path(path).expanduser().absolute()
    if destination.suffix.lower() != ".png":
        raise ValueError("三维图片须使用 .png 扩展名。")
    if not destination.parent.is_dir():
        raise ValueError("图片保存目录不存在。")
    viewport = tuple(cmd.get_viewport())
    dimensions = export_dimensions(viewport, long_edge)
    validate_scene_source(result)
    flags = _enabled()
    indices, captions, hidden_labels, annotations = _caption_snapshot(result, visible_indices, flags)
    camera = tuple(cmd.get_view(4))
    projection = _Projection(camera, dimensions, cmd.get_setting_float("field_of_view"), cmd.get_setting_int("orthoscopic"))
    # Geometric widths are world-space. Pixel captions use a stable viewport
    # density, including HiDPI, instead of remaining 12 pixels in a 4K output.
    from .focus_display import _camera
    source_scale = max(1., _camera()[-1])
    scale = min(dimensions) / min(viewport) * source_scale
    with tempfile.TemporaryDirectory(prefix="_ia_scene_export_", dir=str(destination.parent)) as temp:
        native = Path(temp) / "native.png"
        with _render_transaction(background, hidden_labels, annotations, publication_preset=publication_preset):
            cmd.png(str(native), width=dimensions[0], height=dimensions[1], dpi=300, ray=1, quiet=1)
        validate_scene_source(result)
        image = QtGui.QImage(str(native))
        if image.isNull() or (image.width(), image.height()) != dimensions:
            raise RuntimeError("PyMOL 没有生成所需尺寸的图片。")
        image = image.convertToFormat(QtGui.QImage.Format_ARGB32)
        painter = QtGui.QPainter(image)
        try:
            painter.setRenderHint(QtGui.QPainter.Antialiasing)
            painter.setRenderHint(QtGui.QPainter.TextAntialiasing)
            _paint_captions(painter, captions, projection, scale)
            _paint_legend(painter, result, indices, *dimensions, scale, str(title).strip()[:200], legend)
        finally:
            painter.end()
        complete = Path(temp) / "complete.png"
        if not image.save(str(complete), "PNG"):
            raise OSError("无法写入 PNG 图片。")
        os.replace(str(complete), str(destination))
    return dimensions


# Also expose the short name used by CLI/integration callers.
export_scene = export_scene_png


def build_scene_pml(result, output_png="figure.png", long_edge=2048, background="white", *,
                    publication_preset=True, title=""):
    """Build a reproducible PyMOL .pml command script without mutating the live scene."""
    if background not in ("current", "white", "transparent"):
        raise ValueError("图片背景须为 current、white 或 transparent。")
    validate_scene_source(result)
    viewport = tuple(cmd.get_viewport())
    width, height = export_dimensions(viewport, long_edge)
    view = tuple(cmd.get_view(4))
    fov = cmd.get_setting_float("field_of_view")
    ortho = cmd.get_setting_int("orthoscopic")
    state = cmd.get_state()
    lines = [
        "# Reproducible PyMOL render script generated by Interaction Inspector",
        "# Result group: {}".format(result.get("name", "")),
    ]
    if title:
        lines.append("# Title: {}".format(str(title).strip().replace("\n", " ")))
    lines.extend([
        "# Target A: {}".format(result.get("selection_a", "")),
        "# Target B: {}".format(result.get("selection_b", "")),
        "",
        "set state, {}".format(int(state)),
        "set field_of_view, {:.4f}".format(float(fov)),
        "set orthoscopic, {}".format(int(ortho)),
        "set antialias, 2",
    ])
    if background == "white":
        lines.extend(["set bg_gradient, 0", "bg_color white",
                      "set opaque_background, 1", "set ray_opaque_background, 1"])
    elif background == "transparent":
        lines.extend(["set bg_gradient, 0",
                      "set opaque_background, 0", "set ray_opaque_background, 0"])
    else:
        lines.extend(["set opaque_background, 1", "set ray_opaque_background, 1"])
    if publication_preset:
        lines.append("")
        lines.append("# Publication lighting & outline preset")
        for key, val in PUBLICATION_PRESET.items():
            lines.append("set {}, {}".format(key, val))
    lines.append("")
    lines.append("# Exact camera matrix")
    rows = [", ".join("{:.6f}".format(view[r * 3 + c]) for c in range(3)) for r in range(6)]
    lines.append("set_view (\\")
    for idx, row_text in enumerate(rows):
        lines.append("    {}{}\\".format(row_text, "," if idx < 5 else ""))
    lines.append(")")
    lines.extend([
        "",
        "# Render high-resolution PNG",
        "viewport {}, {}".format(width, height),
        "ray {}, {}".format(width, height),
        'png "{}", dpi=300'.format(str(output_png).replace('"', '\\"')),
        "",
    ])
    return "\n".join(lines)


def export_scene_pml(result, path, long_edge=2048, background="white", *,
                     publication_preset=True, title=""):
    """Atomically save a reproducible .pml rendering script."""
    destination = Path(path).expanduser().absolute()
    if destination.suffix.lower() != ".pml":
        raise ValueError("脚本须使用 .pml 扩展名。")
    if not destination.parent.is_dir():
        raise ValueError("脚本保存目录不存在。")
    script = build_scene_pml(
        result, output_png=destination.with_suffix(".png").name,
        long_edge=long_edge, background=background,
        publication_preset=publication_preset, title=title,
    )
    tmp = destination.with_suffix(".pml.tmp")
    try:
        tmp.write_text(script, encoding="utf-8")
        os.replace(str(tmp), str(destination))
    except Exception:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
        raise
    return destination


class SceneExportDialog(QtWidgets.QDialog):
    """A compact current-camera export sheet; no scene changes until Save."""
    def __init__(self, result, parent=None, visible_indices=None):
        super().__init__(parent)
        from .controls import TargetComboBox, ChevronSpinBox, install_control_style
        from .fluent import install_fluent
        self.setObjectName("iiSettings")
        self.theme = None
        self.result, self.visible_indices = result, visible_indices
        self.setWindowTitle("导出三维图片与脚本")
        self.setMinimumWidth(450)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(18, 16, 18, 16)
        layout.setSpacing(10)
        head = QtWidgets.QHBoxLayout()
        dot = QtWidgets.QLabel()
        dot.setObjectName("iiBrandDot")
        head.addWidget(dot)
        heading = QtWidgets.QLabel("导出三维视图（Ray PNG / .pml 脚本）")
        heading.setObjectName("iiHeading")
        head.addWidget(heading)
        head.addStretch(1)
        layout.addLayout(head)
        intro = QtWidgets.QLabel("保留当前三维视角与画面比例，生成光追 PNG 图片或可复现 .pml 脚本；不会改动当前 PyMOL 场景。")
        intro.setObjectName("iiMuted")
        intro.setWordWrap(True)
        layout.addWidget(intro)
        form = QtWidgets.QFormLayout()
        form.setSpacing(9)
        self.size = TargetComboBox()
        for text, value in (("2048 px（常规汇报）", 2048), ("4096 px（论文高清）", 4096), ("自定义最长边", 0)):
            self.size.addItem(text, value)
        self.custom_size = ChevronSpinBox()
        self.custom_size.setRange(MIN_EDGE, MAX_EDGE)
        self.custom_size.setValue(3072)
        self.custom_size.setSuffix(" px")
        self.custom_size.hide()
        size_row = QtWidgets.QWidget()
        sizes = QtWidgets.QHBoxLayout(size_row)
        sizes.setContentsMargins(0, 0, 0, 0)
        sizes.addWidget(self.size, 1)
        sizes.addWidget(self.custom_size)
        form.addRow("图片尺寸", size_row)
        self.dimensions = QtWidgets.QLabel()
        self.dimensions.setObjectName("iiMuted")
        form.addRow("", self.dimensions)
        self.background = TargetComboBox()
        for text, value in (("当前背景", "current"), ("白色（论文推荐）", "white"), ("透明（PNG Alpha）", "transparent")):
            self.background.addItem(text, value)
        form.addRow("背景", self.background)
        self.title_edit = QtWidgets.QLineEdit()
        self.title_edit.setMaxLength(200)
        self.title_edit.setPlaceholderText("可选")
        form.addRow("图片标题", self.title_edit)
        self.legend = QtWidgets.QCheckBox("显示类型图例与简洁端点说明")
        self.legend.setChecked(True)
        form.addRow("", self.legend)
        self.publication_preset = QtWidgets.QCheckBox("应用出版级光照与轮廓预设（可逆，不修改当前视图）")
        self.publication_preset.setToolTip(
            "导出时临时应用柔和环境光、去雾、关闭生硬阴影与 ray_trace_mode=1 细腻轮廓；导出结束后自动完整恢复原场景。"
        )
        self.publication_preset.setChecked(False)
        form.addRow("", self.publication_preset)
        layout.addLayout(form)
        self.status = QtWidgets.QLabel("大尺寸图片需要更多渲染时间；也可导出 .pml 脚本至集群或离线批处理渲染。")
        self.status.setObjectName("iiMuted")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        footer = QtWidgets.QHBoxLayout()
        footer.setSpacing(8)
        self.pml_button = QtWidgets.QPushButton("导出 .pml…")
        self.pml_button.setObjectName("iiSecondaryBtn")
        self.pml_button.setToolTip("导出包含精确视角矩阵、光照参数与 ray 命令的 PyMOL 脚本")
        self.pml_button.clicked.connect(self._save_pml)
        footer.addWidget(self.pml_button)
        self.copy_button = QtWidgets.QPushButton("复制图像")
        self.copy_button.setObjectName("iiSecondaryBtn")
        self.copy_button.setToolTip("渲染当前三维视图并直接复制到系统剪贴板，便于粘贴至 PPT / Word")
        self.copy_button.clicked.connect(self._copy_png)
        footer.addWidget(self.copy_button)
        footer.addStretch(1)
        self.buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Save | QtWidgets.QDialogButtonBox.Cancel)
        save_btn = self.buttons.button(QtWidgets.QDialogButtonBox.Save)
        save_btn.setText("保存 PNG…")
        save_btn.setObjectName("iiExport")
        self.buttons.button(QtWidgets.QDialogButtonBox.Cancel).setText("取消")
        self.buttons.accepted.connect(self._save)
        self.buttons.rejected.connect(self.reject)
        footer.addWidget(self.buttons)
        layout.addLayout(footer)
        self.size.currentIndexChanged.connect(self._update_dimensions)
        self.custom_size.valueChanged.connect(self._update_dimensions)
        self._update_dimensions()
        self._control_style = install_control_style(self)
        self._fluent = install_fluent(self)
        from .i18n import install_live_i18n
        install_live_i18n(self)

    def set_theme(self, theme):
        from .theme import PANEL_STYLE
        self.theme = theme
        self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet(PANEL_STYLE.substitute(theme.values) + """
QSpinBox {background:%(surface)s; color:%(text)s; border:1px solid %(border)s;
    border-radius:6px; padding:5px 8px; selection-background-color:%(selected)s;
    selection-color:%(select_ink)s;}
QSpinBox:focus {border-color:%(focus)s;}
""" % theme.values)

    def _long_edge(self):
        return self.size.currentData() or self.custom_size.value()

    def _update_dimensions(self, *_args):
        self.custom_size.setVisible(self.size.currentData() == 0)
        width, height = export_dimensions(cmd.get_viewport(), self._long_edge())
        self.dimensions.setText("{} × {} px · 保持画面比例".format(width, height))

    def _save_pml(self):
        from .export_names import suggested_scene_export_stem
        try:
            validate_scene_source(self.result)
        except Exception as error:
            self.status.setText(str(error))
            return
        display = bridge._FOCUS_DISPLAYS.get(self.result["name"])
        indices = tuple(display.displayed_indices) if display is not None else self.visible_indices
        stem = suggested_scene_export_stem(self.result, indices, detail=display is not None)
        from .i18n import tr
        path, _selected = QtWidgets.QFileDialog.getSaveFileName(self, tr("导出 PyMOL 脚本"), stem + ".pml", tr("PyMOL 脚本 (*.pml)"))
        if not path:
            return
        if not path.lower().endswith(".pml"):
            path += ".pml"
        try:
            saved = export_scene_pml(
                self.result, path, self._long_edge(), self.background.currentData(),
                publication_preset=self.publication_preset.isChecked(), title=self.title_edit.text(),
            )
            self.status.setText("已导出可复现脚本：" + str(saved))
        except Exception as error:
            self.status.setText("脚本导出失败：" + str(error))

    def _copy_png(self):
        try:
            validate_scene_source(self.result)
        except Exception as error:
            self.status.setText(str(error))
            return False
        display = bridge._FOCUS_DISPLAYS.get(self.result["name"])
        indices = tuple(display.displayed_indices) if display is not None else self.visible_indices
        self.buttons.setEnabled(False)
        self.pml_button.setEnabled(False)
        self.copy_button.setEnabled(False)
        self.status.setText("正在渲染并复制到剪贴板，请稍候…")
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            with tempfile.TemporaryDirectory(prefix="ii_clip_") as directory:
                tmp = Path(directory) / "scene.png"
                width, height = export_scene_png(
                    self.result, tmp, self._long_edge(), self.background.currentData(),
                    legend=self.legend.isChecked(), title=self.title_edit.text(),
                    visible_indices=indices, publication_preset=self.publication_preset.isChecked(),
                )
                image = QtGui.QImage(str(tmp))
                clipboard = QtWidgets.QApplication.clipboard()
                if image.isNull() or clipboard is None:
                    raise RuntimeError("无法读取渲染图像写入剪贴板。")
                clipboard.setImage(image)
                self.status.setText("已复制到剪贴板 · {} × {} px".format(width, height))
                return True
        except Exception as error:
            self.status.setText("复制失败：" + str(error))
            return False
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
            self.buttons.setEnabled(True)
            self.pml_button.setEnabled(True)
            self.copy_button.setEnabled(True)

    def _save(self):
        from .export_names import suggested_scene_export_stem
        try:
            validate_scene_source(self.result)
        except Exception as error:
            self.status.setText(str(error))
            return
        display = bridge._FOCUS_DISPLAYS.get(self.result["name"])
        indices = tuple(display.displayed_indices) if display is not None else self.visible_indices
        stem = suggested_scene_export_stem(self.result, indices, detail=display is not None)
        from .i18n import tr
        path, _selected = QtWidgets.QFileDialog.getSaveFileName(self, tr("保存三维图片"), stem+".png", tr("PNG 图片 (*.png)"))
        if not path:
            return
        if not path.lower().endswith(".png"):
            path += ".png"
        self.buttons.setEnabled(False)
        self.pml_button.setEnabled(False)
        self.copy_button.setEnabled(False)
        self.status.setText("正在渲染图片，请稍候…")
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            width, height = export_scene_png(
                self.result, path, self._long_edge(), self.background.currentData(),
                legend=self.legend.isChecked(), title=self.title_edit.text(),
                visible_indices=indices, publication_preset=self.publication_preset.isChecked(),
            )
            self.status.setText("已保存 {} × {} px · {}".format(width, height, path))
        except Exception as error:
            self.status.setText("图片导出失败：" + str(error))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
            self.buttons.setEnabled(True)
            self.pml_button.setEnabled(True)
            self.copy_button.setEnabled(True)


def show_scene_export(parent, result, visible_indices=None):
    dialog = SceneExportDialog(result, parent, visible_indices)
    dialog.show()
    return dialog
