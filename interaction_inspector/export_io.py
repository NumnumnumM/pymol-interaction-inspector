"""Shared atomic file export, PNG/SVG/PDF serialization, and clipboard helpers.

Centralizes QSaveFile atomic commits, QBuffer image/vector serialization,
XML-safe SVG metadata injection (via ``svg_xml.apply_svg_metadata``), and
OS clipboard copying for ``diagram_export``, ``scene_export``,
``ensemble_charts``, and ``interaction_map``.
"""

from pathlib import Path

from .qt_compat import QtCore, QtGui, QtWidgets, import_qt_submodule
from .svg_xml import apply_svg_metadata


def _as_qbytearray(data):
    if isinstance(data, QtCore.QByteArray):
        return data
    if isinstance(data, str):
        return QtCore.QByteArray(data.encode("utf-8"))
    return QtCore.QByteArray(bytes(data))


def save_bytes_atomic(path, data, *, error_prefix="无法保存文件"):
    """Write ``data`` to ``path`` atomically via QSaveFile; raise ValueError on failure."""
    payload = _as_qbytearray(data)
    target = Path(str(path))
    output = QtCore.QSaveFile(str(target))
    if not output.open(QtCore.QIODevice.WriteOnly):
        raise ValueError("{}：{}".format(error_prefix, output.errorString()))
    written = output.write(payload)
    if written != payload.size():
        output.cancelWriting()
        raise ValueError("{}：写入不完整。".format(error_prefix))
    if not output.commit():
        raise ValueError("{}：{}".format(error_prefix, output.errorString()))
    return True


def render_png_bytes(image, *, error_message="无法编码 PNG 图片。"):
    """Encode a ``QImage`` or ``QPixmap`` to PNG bytes using an in-memory ``QBuffer``."""
    if image is None or image.isNull():
        raise ValueError(error_message)
    buffer = QtCore.QBuffer()
    if not buffer.open(QtCore.QIODevice.WriteOnly):
        raise ValueError(error_message)
    try:
        if not image.save(buffer, "PNG"):
            raise ValueError(error_message)
        return bytes(buffer.data())
    finally:
        buffer.close()


def save_png_atomic(path, image, *, error_prefix="无法保存图片", error_message="无法编码 PNG 图片。"):
    """Encode ``image`` as PNG and commit it atomically to ``path``."""
    png_bytes = render_png_bytes(image, error_message=error_message)
    return save_bytes_atomic(path, png_bytes, error_prefix=error_prefix)


def _normalize_qsize(size):
    if isinstance(size, QtCore.QSize):
        return QtCore.QSize(max(1, size.width()), max(1, size.height()))
    w, h = size
    return QtCore.QSize(max(1, round(w)), max(1, round(h)))


def render_svg_bytes(
    size,
    paint_fn,
    *,
    title="",
    description="",
    resolution=96,
    view_box=None,
    error_message="无法创建 SVG 图片。",
):
    """Render vector graphics via ``QSvgGenerator`` into XML-safe UTF-8 SVG bytes.

    Clears Qt's native title/description before painting and injects
    single-escaped ``<title>``/``<desc>`` afterwards for Qt5/Qt6 parity.
    """
    qsize = _normalize_qsize(size)
    QtSvg = import_qt_submodule("QtSvg")
    buffer = QtCore.QBuffer()
    if not buffer.open(QtCore.QIODevice.WriteOnly):
        raise ValueError(error_message)
    painter = None
    try:
        device = QtSvg.QSvgGenerator()
        device.setOutputDevice(buffer)
        device.setSize(qsize)
        if view_box is None:
            device.setViewBox(QtCore.QRect(0, 0, qsize.width(), qsize.height()))
        else:
            device.setViewBox(view_box)
        device.setResolution(int(resolution))
        device.setTitle("")
        device.setDescription("")
        painter = QtGui.QPainter(device)
        if not painter.isActive():
            raise ValueError(error_message)
        paint_fn(painter)
        painter.end()
        painter = None
        del device
        raw_bytes = bytes(buffer.data())
    finally:
        if painter is not None and painter.isActive():
            painter.end()
        buffer.close()
    return apply_svg_metadata(raw_bytes, title=title, description=description)


def save_svg_atomic(
    path,
    size,
    paint_fn,
    *,
    title="",
    description="",
    resolution=96,
    view_box=None,
    error_prefix="无法保存 SVG",
    error_message="无法创建 SVG 图片。",
):
    """Render an XML-safe SVG via ``paint_fn`` and save it atomically to ``path``."""
    svg_bytes = render_svg_bytes(
        size,
        paint_fn,
        title=title,
        description=description,
        resolution=resolution,
        view_box=view_box,
        error_message=error_message,
    )
    return save_bytes_atomic(path, svg_bytes, error_prefix=error_prefix)


def render_pdf_bytes(
    size_mm,
    paint_fn,
    *,
    dpi=300,
    title="",
    creator="Interaction Inspector",
    error_message="无法创建 PDF 图片。",
):
    """Render vector graphics via ``QPdfWriter`` into PDF bytes.

    ``paint_fn`` receives ``(painter, page_rect)`` where ``page_rect`` is
    ``QRectF(0, 0, writer.width(), writer.height())``.
    """
    w_mm, h_mm = size_mm
    buffer = QtCore.QBuffer()
    if not buffer.open(QtCore.QIODevice.WriteOnly):
        raise ValueError(error_message)
    painter = None
    try:
        writer = QtGui.QPdfWriter(buffer)
        writer.setResolution(int(dpi))
        writer.setPageSize(
            QtGui.QPageSize(
                QtCore.QSizeF(max(10.0, float(w_mm)), max(10.0, float(h_mm))),
                QtGui.QPageSize.Millimeter,
            )
        )
        if hasattr(writer, "setPageMargins"):
            writer.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0), QtGui.QPageLayout.Millimeter)
        if title:
            writer.setTitle(str(title))
        if creator:
            writer.setCreator(str(creator))
        painter = QtGui.QPainter(writer)
        if not painter.isActive():
            raise ValueError(error_message)
        page_rect = QtCore.QRectF(0, 0, writer.width(), writer.height())
        paint_fn(painter, page_rect)
        painter.end()
        painter = None
        del writer
        raw_bytes = bytes(buffer.data())
    finally:
        if painter is not None and painter.isActive():
            painter.end()
        buffer.close()
    if not raw_bytes:
        raise ValueError(error_message)
    return raw_bytes


def save_pdf_atomic(
    path,
    size_mm,
    paint_fn,
    *,
    dpi=300,
    title="",
    creator="Interaction Inspector",
    error_prefix="无法保存 PDF",
    error_message="无法创建 PDF 图片。",
):
    """Render a PDF via ``paint_fn`` and save it atomically to ``path``."""
    pdf_bytes = render_pdf_bytes(
        size_mm,
        paint_fn,
        dpi=dpi,
        title=title,
        creator=creator,
        error_message=error_message,
    )
    return save_bytes_atomic(path, pdf_bytes, error_prefix=error_prefix)


def copy_pixmap_to_clipboard(image_or_pixmap):
    """Copy a ``QPixmap`` or ``QImage`` to the OS clipboard; return True on success."""
    if image_or_pixmap is None or image_or_pixmap.isNull():
        return False
    clipboard = QtWidgets.QApplication.clipboard()
    if clipboard is None:
        return False
    if isinstance(image_or_pixmap, QtGui.QPixmap):
        clipboard.setPixmap(image_or_pixmap)
    elif isinstance(image_or_pixmap, QtGui.QImage):
        clipboard.setPixmap(QtGui.QPixmap.fromImage(image_or_pixmap))
    else:
        return False
    return True


copy_image_to_clipboard = copy_pixmap_to_clipboard
