"""Safe XML metadata injection and validation for SVG exports across Qt5 and Qt6.

Qt5's ``QSvgGenerator.setTitle()`` / ``setDescription()`` write raw text into
``<title>`` and ``<desc>`` without XML escaping, corrupting SVG whenever titles
or descriptions contain ``&``, ``<``, or ``>``. Qt6 escapes them internally, so
pre-escaping before ``setTitle()`` would double-escape into ``&amp;amp;``.

Clearing Qt's metadata prior to painting and applying XML-escaped ``<title>``
and ``<desc>`` afterwards yields identical, single-escaped, ElementTree-valid
SVG on both Qt5 and Qt6.
"""

import re
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape as _xml_escape

_INVALID_XML_CHARS = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]")
_SVG_OPEN_RE = re.compile(r"<svg\b[^>]*>", re.DOTALL)
_HEADER_META_RE = re.compile(
    r"^\s*(?:(?:<!--.*?-->\s*)*(?:<(?:title|desc)\b[^>]*/>|<(?:title|desc)\b[^>]*>.*?</(?:title|desc)>)\s*)+",
    re.DOTALL | re.IGNORECASE,
)


def _clean_xml_text(text):
    return _INVALID_XML_CHARS.sub("", str(text or ""))


def apply_svg_metadata(raw_svg, *, title="", description=""):
    """Inject single-escaped ``<title>``/``<desc>`` and verify XML well-formedness.

    Accepts ``str``, ``bytes``, ``bytearray``, ``memoryview``, or ``QByteArray``.
    Returns ``str`` when given ``str``, otherwise UTF-8 ``bytes``.
    """
    is_text = isinstance(raw_svg, str)
    if is_text:
        text = raw_svg
    elif hasattr(raw_svg, "data") and callable(raw_svg.data):
        text = bytes(raw_svg.data()).decode("utf-8")
    else:
        text = bytes(raw_svg).decode("utf-8")
    match = _SVG_OPEN_RE.search(text)
    if match is None:
        raise ValueError("导出的 SVG 缺少 <svg> 根节点。")
    head = text[:match.end()]
    tail = _HEADER_META_RE.sub("\n", text[match.end():], count=1)
    meta_lines = []
    clean_title = _clean_xml_text(title)
    clean_desc = _clean_xml_text(description)
    if clean_title:
        meta_lines.append("<title>{}</title>".format(_xml_escape(clean_title)))
    if clean_desc:
        meta_lines.append("<desc>{}</desc>".format(_xml_escape(clean_desc)))
    if meta_lines:
        inserted = "\n" + "\n".join(meta_lines)
        if not tail.startswith(("\n", "\r")):
            inserted += "\n"
        result = head + inserted + tail
    else:
        result = head + tail
    try:
        ET.fromstring(result)
    except ET.ParseError as error:
        raise ValueError("生成的 SVG XML 格式无效：{}".format(error)) from error
    return result if is_text else result.encode("utf-8")
