"""Camera-facing filled text without persistent atoms or texture objects.

The GUI path caches native Qt glyph coverage, then draws non-overlapping CGO
pixel runs. The glyph and its outline share one surface, so depth testing
cannot turn solid letters into hollow strokes. A true command-line runtime
without a QGuiApplication uses the bundled vector font instead.
"""

from copy import deepcopy
from functools import lru_cache
from math import ceil, floor, sqrt

from pymol import cgo
from pymol.vfont import plain

try:
    import numpy as _np
except ImportError:
    _np = None


_VECTOR = deepcopy(plain)
_VECTOR[":"] = [.35, [0, .08, .27, 1, .13, .27, 0, .08, .78, 1, .13, .78]]
_VECTOR["_"] = [.7, [0, 0., -.1, 1, .5, -.1]]
_VECTOR["?"] = [.7, [0, 0., .82, 1, .12, 1., 1, .38, 1., 1, .50, .82,
                         1, .50, .65, 1, .25, .45, 1, .25, .28, 0, .23, 0., 1, .28, 0.]]
_VECTOR["Å"] = [_VECTOR["A"][0], list(_VECTOR["A"][1]) + [
    0, .27, 1.12, 1, .23, 1.18, 1, .27, 1.24, 1, .34, 1.24,
    1, .38, 1.18, 1, .34, 1.12, 1, .27, 1.12]]
_QUANTUM = 15


def _qt_context():
    try:
        from .qt_compat import QtGui, QtCore
        app = QtGui.QGuiApplication.instance()
        if app is not None:
            return QtGui, QtCore
    except (ImportError, AttributeError):
        pass
    return None


def text_backend():
    """Expose the selected renderer for native integration validation."""
    return "qt_filled" if _qt_context() else "vector"


def _size(cap_px):
    # Camera-fitting can produce slightly different floating point sizes on
    # every refresh. Quarter-pixel keys keep the cache useful and bounded.
    return max(.25, round(float(cap_px) * 4) / 4)


def _font(QtGui, cap_px):
    font = QtGui.QFont("Segoe UI")
    font.setWeight(QtGui.QFont.DemiBold)
    font.setStyleStrategy(QtGui.QFont.PreferAntialias)
    # PixelSize measures an em; the public API measures uppercase cap height.
    initial = max(1, round(cap_px * 1.4))
    choices = []
    for size in range(max(1, initial - 3), initial + 4):
        font.setPixelSize(size)
        height = max(1., QtGui.QFontMetricsF(font).capHeight())
        choices.append((abs(height-cap_px), size))
    font.setPixelSize(min(choices)[1])
    return font


def _alpha(image, x, y):
    # qAlpha(QImage.pixel()) avoids assumptions about platform byte order or
    # the alignment/format of a native QImage backing buffer.
    return (int(image.pixel(x, y)) >> 24) & 255


@lru_cache(maxsize=384)
def _raster(text, cap_px):
    context = _qt_context()
    if context is None:
        return None
    QtGui, QtCore = context
    font = _font(QtGui, cap_px)
    metrics = QtGui.QFontMetricsF(font)
    path = QtGui.QPainterPath()
    path.addText(0., 0., font, text)
    bounds = path.boundingRect()
    outline = max(.8, cap_px / 18.)
    pad = int(ceil(outline + 1))
    left = floor(min(0., bounds.left())) - pad
    top = floor(min(-metrics.ascent(), bounds.top())) - pad
    right = ceil(max(metrics.horizontalAdvance(text), bounds.right())) + pad
    bottom = ceil(max(metrics.descent(), bounds.bottom())) + pad
    width, height = max(1, right-left), max(1, bottom-top)
    translated = QtGui.QTransform.fromTranslate(-left, -top).map(path)

    def paint(with_outline):
        image = QtGui.QImage(width, height, QtGui.QImage.Format_ARGB32_Premultiplied)
        image.fill(0)
        painter = QtGui.QPainter(image)
        painter.setRenderHint(QtGui.QPainter.Antialiasing, True)
        painter.setBrush(QtCore.Qt.white)
        if with_outline:
            pen = QtGui.QPen(QtCore.Qt.white, outline*2)
            pen.setJoinStyle(QtCore.Qt.RoundJoin)
            pen.setCapStyle(QtCore.Qt.RoundCap)
            painter.setPen(pen)
        else:
            painter.setPen(QtCore.Qt.NoPen)
        painter.drawPath(translated)
        painter.end()
        return image

    glyph, halo = paint(False), paint(True)
    runs = []
    for y in range(height):
        start, previous = 0, (0, 0)
        for x in range(width + 1):
            values = ((round(_alpha(glyph, x, y)*_QUANTUM/255),
                       round(_alpha(halo, x, y)*_QUANTUM/255)) if x < width else (0, 0))
            if values != previous:
                if previous[1]:
                    runs.append((start, x, y, *previous))
                start, previous = x, values
    # Coverage runs contain no Qt objects; cache entries are safe to retain
    # through ordinary widget teardown and contain no native app references.
    return width, height, tuple(runs)


def _vector_text(text):
    return "".join(character if character in _VECTOR else
                   character.encode("ascii", "backslashreplace").decode("ascii")
                   for character in text)


def measure(text, cap_px):
    """Return a pixel box including the outline for the supplied cap height."""
    text, cap_px = str(text), _size(cap_px)
    raster = _raster(text, cap_px) if _qt_context() else None
    if raster is not None:
        return raster[:2]
    text = _vector_text(text)
    return (ceil(sum(_VECTOR.get(c, _VECTOR["?"])[0] for c in text)*cap_px+4),
            ceil(cap_px*1.65+4))


def _fallback(graphics, text, projection, x, y, cap_px, color):
    text = _vector_text(text)
    width, height = measure(text, cap_px)
    baseline = y + height - cap_px*.25 - 2
    origin = projection.unproject(x+2, baseline)
    right = tuple((a-b)*cap_px for a, b in zip(projection.unproject(x+3, baseline), origin))
    up = tuple((a-b)*cap_px for a, b in zip(projection.unproject(x+2, baseline-1), origin))
    unit = sqrt(sum((a-b)**2 for a, b in zip(projection.unproject(x+3, baseline), origin)))
    cgo.cyl_text(graphics, _VECTOR, list(origin), text, radius=unit*cap_px/12,
                 color=(.04, .04, .04), axes=[right, up, (0, 0, 0)])
    ink = projection.unproject(x+2, baseline, projection.front_z+3.5*unit*cap_px/12)
    cgo.cyl_text(graphics, _VECTOR, list(ink), text, radius=.65*unit*cap_px/12,
                 color=color, axes=[right, up, (0, 0, 0)])


@lru_cache(maxsize=96)
def _template(text, cap_px, color):
    """Cache glyph RGBA/opcodes and pixel vertices, independent of the view."""
    raster = _raster(text, cap_px)
    if raster is None or not raster[2]:
        return None
    data, pixels, slots = [cgo.BEGIN, cgo.TRIANGLES], [], []
    outline = (.035, .035, .035)
    for start, end, row, glyph_level, halo_level in raster[2]:
        glyph, halo = glyph_level/_QUANTUM, halo_level/_QUANTUM
        alpha = glyph + halo*(1-glyph)
        ink = tuple((channel*glyph+edge*halo*(1-glyph))/alpha
                    for channel, edge in zip(color, outline))
        data.extend((cgo.ALPHA, alpha, cgo.COLOR, *ink))
        for pixel in ((start,row),(end,row),(end,row+1),
                      (start,row),(end,row+1),(start,row+1)):
            offset = len(data)+1
            slots.append((offset,offset+1,offset+2))
            pixels.append(pixel)
            data.extend((cgo.VERTEX,0.,0.,0.))
    data.extend((cgo.END,cgo.ALPHA,1.))
    arrays = (_np.asarray(data,dtype=_np.float64),
              _np.asarray(pixels,dtype=_np.float64),
              _np.asarray(slots,dtype=_np.intp))
    for array in arrays:
        array.setflags(write=False)
    return arrays


def append_text(graphics, text, projection, x, y, cap_px, color):
    """Append text at the top-left of ``measure``'s pixel box.

    ``projection.unproject`` maps physical screen pixels to the caller's
    contact-depth plane. This module never moves that plane or changes camera
    bounds. The caller owns the eventual CGO and its lighting settings.
    """
    text, cap_px = str(text), _size(cap_px)
    raster = _raster(text, cap_px) if _qt_context() else None
    if raster is None:
        _fallback(graphics, text, projection, float(x), float(y), cap_px, color)
        return
    if _np is not None:
        template = _template(text, cap_px, tuple(color))
        if template is not None:
            data, pixels, slots = template
            # At one fixed contact-depth plane, unprojection is affine. Three
            # samples replace thousands of repeated per-pixel matrix products.
            origin = _np.asarray(projection.unproject(float(x),float(y)))
            right = _np.asarray(projection.unproject(float(x)+1.,float(y)))-origin
            down = _np.asarray(projection.unproject(float(x),float(y)+1.))-origin
            coordinates = origin+pixels[:,0,None]*right+pixels[:,1,None]*down
            drawing = data.copy()
            drawing[slots] = coordinates
            graphics.extend(drawing.tolist())
        return
    _width, _height, runs = raster
    if not runs:
        return
    outline = (.035, .035, .035)
    graphics.extend((cgo.BEGIN, cgo.TRIANGLES))
    for start, end, row, glyph_level, halo_level in runs:
        glyph, halo = glyph_level/_QUANTUM, halo_level/_QUANTUM
        alpha = glyph + halo*(1-glyph)
        ink = tuple((channel*glyph+edge*halo*(1-glyph))/alpha
                    for channel, edge in zip(color, outline))
        graphics.extend((cgo.ALPHA, alpha, cgo.COLOR, *ink))
        a = projection.unproject(x+start, y+row)
        b = projection.unproject(x+end, y+row)
        c = projection.unproject(x+end, y+row+1)
        d = projection.unproject(x+start, y+row+1)
        for point in (a, b, c, a, c, d):
            graphics.extend((cgo.VERTEX, *point))
    graphics.extend((cgo.END, cgo.ALPHA, 1.))


def cache_info():
    return _raster.cache_info()
