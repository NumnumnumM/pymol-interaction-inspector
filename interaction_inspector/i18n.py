"""Internationalization (i18n) core and live Qt widget retranslator.

Default language is Simplified Chinese (``zh_CN``) so every existing API,
snapshot, and test retains zero-overhead identity pass-through unless the user
switches to another locale (e.g. ``en_US``). Additional locales can be added
simply by placing a ``<code_name>.json`` catalog under ``locales/``.

Qt bindings are imported lazily only when Qt widget helpers are invoked, keeping
headless pure-Python imports completely free of PyQt5/PyQt6 overhead.
"""

from functools import lru_cache
import json
import os
from pathlib import Path
import re
import sys
import weakref

try:
    import re._parser as _sre_parse
    import re._constants as _sre_const
except ImportError:
    import sre_parse as _sre_parse
    import sre_constants as _sre_const


QtCore = None
QtGui = None
QtWidgets = None
_QT_ATTEMPTED = False
_LIVE_BINDER_CLS = None
_app_filter = None

_ITEM_TEXT_ROLE_OFFSET = 41
_ITEM_TIP_ROLE_OFFSET = 43

DEFAULT_LANGUAGE = "zh_CN"
_LOCALES_DIR = Path(__file__).resolve().parent / "locales"
_ZH_RE = re.compile(r"[\u4e00-\u9fff]")
_HTML_TAG_RE = re.compile(r"(<[^>]+>)")
_FMT_PLACEHOLDER_RE = re.compile(r"\{[^{}]*\}")
_PUNCT_WS_RE = re.compile(r"\s+([,.;:!?\)])")
_OPEN_PAREN_WS_RE = re.compile(r"\(\s+")
_MULTI_WS_RE = re.compile(r" {3,}")
_JSON_KV_RE = re.compile(r'^(\s*"[^"]+"\s*:\s*")(.+?)("?,?)$')
_TRAIL_UNIT_RE = re.compile(r"^(.+?)\s+([0-9.]+(?:\s*(?:Å|Å²|°|%|px|mm|ns|s)))$")
_REF_RE = re.compile(r"\\(\d+)")
_SENT_CHECK_RE = re.compile(r"。(?:；|\s*[^\s])")
_SENT_SPLIT_RE = re.compile(r"(?<=。)(?:；\s*|\s*)")
_SEP_RES = tuple(
    re.compile(p) for p in (r"(\s*·\s*)", r"(\s+/\s+)", r"(；\s*)", r"(\s*↔\s*)")
)
_CHAIN_RE = re.compile(r"([A-Za-z0-9_-]+)\s*链")

_ENV_LANG = os.environ.get("II_LANGUAGE", "").strip()
_current_lang = _ENV_LANG or None
_catalogs = {}
_bus = None
_live_retranslate_depth = 0


def _qt_already_loaded():
    """Return True only if Qt bindings are already present in ``sys.modules``."""
    if QtCore is not None:
        return True
    return any(
        mod in sys.modules
        for mod in ("PyQt5", "PyQt6", "PySide2", "PySide6", "pymol.Qt")
    )


def _ensure_qt():
    """Lazily import Qt bindings on first UI call without penalizing headless imports."""
    global _QT_ATTEMPTED, QtCore, QtGui, QtWidgets
    if not _QT_ATTEMPTED:
        _QT_ATTEMPTED = True
        try:
            from .qt_compat import QtCore as _c, QtGui as _g, QtWidgets as _w
            QtCore, QtGui, QtWidgets = _c, _g, _w
        except ImportError:
            QtCore = QtGui = QtWidgets = None
    return QtCore is not None and QtWidgets is not None


class _WeakSignal:
    """Pure-Python Qt-safe signal that auto-prunes dead weakrefs without destroyed-slot cycles."""

    def __init__(self):
        self._entries = []

    def connect(self, callback, owner=None):
        target_owner = owner if owner is not None else getattr(callback, "__self__", None)
        owner_ref = None
        if target_owner is not None:
            try:
                owner_ref = weakref.ref(target_owner)
            except TypeError:
                owner_ref = None
        if getattr(callback, "__self__", None) is not None and hasattr(callback, "__func__"):
            ref = weakref.WeakMethod(callback)
            is_weak = True
        else:
            ref = callback
            is_weak = False
        self._entries.append((ref, is_weak, owner_ref))

    def disconnect(self, callback):
        kept = []
        for entry in self._entries:
            ref, is_weak, _owner_ref = entry
            cb = ref() if is_weak else ref
            if cb is not None and cb != callback:
                kept.append(entry)
        self._entries = kept

    def emit(self, *args):
        alive = []
        for entry in list(self._entries):
            ref, is_weak, owner_ref = entry
            if owner_ref is not None and owner_ref() is None:
                continue
            cb = ref() if is_weak else ref
            if cb is None:
                continue
            try:
                cb(*args)
                alive.append(entry)
            except RuntimeError:
                # Underlying C++ Qt object was deleted; prune silently.
                pass
            except Exception:
                alive.append(entry)
        self._entries = alive


class _LanguageBus:
    def __init__(self):
        self.changed = _WeakSignal()


def language_bus():
    """Return the process-wide signal emitter for live language switching."""
    global _bus
    if _bus is None:
        _bus = _LanguageBus()
    return _bus


def _persistence_enabled():
    return (
        not os.environ.get("II_DISABLE_SETTINGS_PERSISTENCE")
        and os.environ.get("QT_QPA_PLATFORM", "").lower() != "offscreen"
    )


def available_languages():
    """Return installed languages as ``[(code, display_name), ...]``."""
    langs = [(DEFAULT_LANGUAGE, "简体中文")]
    if _LOCALES_DIR.is_dir():
        for path in sorted(_LOCALES_DIR.glob("*.json")):
            code = path.stem
            if code == DEFAULT_LANGUAGE:
                continue
            name = code
            try:
                meta = json.loads(path.read_text(encoding="utf-8")).get("_meta") or {}
                name = str(meta.get("native_name") or meta.get("name") or code)
            except Exception:
                pass
            langs.append((code, name))
    return langs


def _extract_anchors_from_seq(seq):
    """Return tuple of required anchor options (any-of) from a parsed regex AST, or () if unconstrained."""
    best = ()
    run = []

    def _flush():
        nonlocal best, run
        if run:
            s = "".join(run)
            run = []
            if _ZH_RE.search(s):
                if not best or (len(best) == 1 and len(s) > len(best[0])) or len(best) > 1:
                    best = (s,)
            elif not best and len(s.strip()) >= 2:
                best = (s.strip(),)

    for op, av in seq:
        if op == _sre_const.LITERAL:
            run.append(chr(av))
        else:
            _flush()
            if op == _sre_const.SUBPATTERN:
                sub = _extract_anchors_from_seq(av[-1])
                if len(sub) == 1 and (
                    not best
                    or (_ZH_RE.search(sub[0]) and (not _ZH_RE.search(best[0]) or len(sub[0]) > len(best[0])))
                ):
                    best = sub
                elif sub and not best:
                    best = sub
            elif op in (_sre_const.MAX_REPEAT, _sre_const.MIN_REPEAT) and av[0] >= 1:
                sub = _extract_anchors_from_seq(av[2])
                if sub and not best:
                    best = sub
            elif op == _sre_const.BRANCH:
                branch_opts = []
                ok = True
                for b in av[1]:
                    sub = _extract_anchors_from_seq(b)
                    if not sub:
                        ok = False
                        break
                    branch_opts.extend(sub)
                if ok and branch_opts and not best:
                    best = tuple(dict.fromkeys(branch_opts))
    _flush()
    return best


def _extract_pattern_anchors(pat):
    try:
        parsed = _sre_parse.parse(pat)
        return _extract_anchors_from_seq(parsed)
    except Exception:
        return ()


def _fast_bucket_anchor(pat):
    """Extract a guaranteed top-level literal CJK substring without running sre_parse/re.compile."""
    n = len(pat)
    in_class = False
    depth = 0
    runs = []
    cur = []
    i = 0
    while i < n:
        ch = pat[i]
        if ch == "\\":
            if cur:
                runs.append("".join(cur))
                cur = []
            i += 2
            continue
        if in_class:
            if ch == "]":
                in_class = False
            i += 1
            continue
        if ch == "[":
            if cur:
                runs.append("".join(cur))
                cur = []
            in_class = True
            i += 1
            continue
        if ch == "(":
            if cur:
                runs.append("".join(cur))
                cur = []
            depth += 1
            i += 1
            continue
        if ch == ")":
            if cur:
                runs.append("".join(cur))
                cur = []
            depth = max(0, depth - 1)
            i += 1
            continue
        if depth == 0:
            if ch == "|":
                return ""
            if "\u4e00" <= ch <= "\u9fff":
                nxt = pat[i + 1] if i + 1 < n else ""
                if nxt in ("?", "*") or pat[i + 1:i + 3] in ("{0", "{,"):
                    if cur:
                        runs.append("".join(cur))
                        cur = []
                else:
                    cur.append(ch)
            else:
                if cur:
                    runs.append("".join(cur))
                    cur = []
        i += 1
    if cur:
        runs.append("".join(cur))
    if not runs:
        return ""
    return max(runs, key=len)


class _LazyPatternList:
    """Sequence view over catalog patterns that compiles regexes and AST anchors lazily."""

    __slots__ = ("_raw", "_compiled", "_anchors")

    def __init__(self, raw_patterns):
        self._raw = tuple(raw_patterns)
        self._compiled = [None] * len(self._raw)
        self._anchors = [None] * len(self._raw)

    def __len__(self):
        return len(self._raw)

    def compile_at(self, idx):
        rx = self._compiled[idx]
        if rx is None:
            pat = self._raw[idx][0]
            try:
                rx = re.compile(pat)
            except re.error:
                rx = False
            self._compiled[idx] = rx
        return rx if rx is not False else None

    def entry_at(self, idx):
        rx = self.compile_at(idx)
        if rx is None:
            return None
        anc = self._anchors[idx]
        if anc is None:
            anc = _extract_pattern_anchors(self._raw[idx][0])
            self._anchors[idx] = anc
        return (rx, self._raw[idx][1], anc)

    def __getitem__(self, idx):
        if isinstance(idx, slice):
            return [e for e in (self.entry_at(i) for i in range(*idx.indices(len(self._raw)))) if e is not None]
        entry = self.entry_at(idx)
        if entry is None:
            raise ValueError("Invalid regex pattern at index {}".format(idx))
        return entry

    def __iter__(self):
        for i in range(len(self._raw)):
            entry = self.entry_at(i)
            if entry is not None:
                yield entry


def _load_catalog(code):
    if code in _catalogs:
        return _catalogs[code]
    path = _LOCALES_DIR / (code + ".json")
    if not path.is_file():
        empty = {
            "exact": {},
            "patterns": _LazyPatternList(()),
            "pattern_buckets": {},
            "wildcard_patterns": (),
            "phrases": [],
        }
        _catalogs[code] = empty
        return empty
    raw = json.loads(path.read_text(encoding="utf-8"))
    exact = dict(raw.get("exact") or {})
    raw_patterns = [(str(pat), str(repl)) for pat, repl in (raw.get("patterns") or ())]
    lazy_patterns = _LazyPatternList(raw_patterns)
    buckets = {}
    wildcards = []
    for idx, (pat, repl) in enumerate(raw_patterns):
        anc = _fast_bucket_anchor(pat)
        if anc:
            buckets.setdefault(anc[0], []).append((idx, anc, repl))
        else:
            wildcards.append((idx, "", repl))
    phrases = sorted(
        [(str(k), str(v)) for k, v in (raw.get("phrases") or ()) if k],
        key=lambda item: -len(item[0]),
    )
    compiled = {
        "exact": exact,
        "patterns": lazy_patterns,
        "pattern_buckets": buckets,
        "wildcard_patterns": tuple(wildcards),
        "phrases": phrases,
    }
    _catalogs[code] = compiled
    return compiled


def get_language():
    """Return the active language code (``zh_CN`` by default)."""
    global _current_lang
    if _current_lang is None:
        lang = DEFAULT_LANGUAGE
        if _qt_already_loaded() and _persistence_enabled() and _ensure_qt():
            try:
                saved = QtCore.QSettings("PyMOL", "Interaction Inspector").value("language")
                if saved and str(saved) in {c for c, _ in available_languages()}:
                    lang = str(saved)
            except Exception:
                pass
        _current_lang = lang
    return _current_lang


def is_default_language():
    return get_language() == DEFAULT_LANGUAGE


def is_english():
    return get_language().lower().startswith("en")


def set_language(code, *, persist=True):
    """Switch active language, optionally persist to QSettings, and notify live views."""
    global _current_lang
    valid = {c for c, _ in available_languages()}
    target = str(code or DEFAULT_LANGUAGE)
    if target not in valid:
        target = DEFAULT_LANGUAGE
    changed = (target != get_language())
    _current_lang = target
    if persist and _qt_already_loaded() and _persistence_enabled() and _ensure_qt():
        try:
            QtCore.QSettings("PyMOL", "Interaction Inspector").setValue("language", target)
        except Exception:
            pass
    if changed:
        try:
            language_bus().changed.emit(target)
        except Exception:
            pass
    return target


def _normalize_en_punctuation(text):
    replacements = (
        ("：", ": "),
        ("，", ", "),
        ("；", "; "),
        ("。", "."),
        ("、", ", "),
        ("（", " ("),
        ("）", ")"),
        ("“", "'"),
        ("”", "'"),
        ("「", "'"),
        ("」", "'"),
        ("＋", "+"),
        ("／", "/"),
        ("\u3000", "  "),
    )
    for src, dst in replacements:
        if src in text:
            text = text.replace(src, dst)
    text = _PUNCT_WS_RE.sub(r"\1", text)
    text = _OPEN_PAREN_WS_RE.sub("(", text)
    text = _MULTI_WS_RE.sub("  ", text)
    return text.strip()


def _candidate_patterns(core, catalog):
    buckets = catalog.get("pattern_buckets")
    if buckets is None:
        # Fallback for any synthetic catalog dict without buckets
        return None
    candidates = []
    seen_chars = set()
    for ch in core:
        if "\u4e00" <= ch <= "\u9fff" and ch not in seen_chars:
            seen_chars.add(ch)
            bucket = buckets.get(ch)
            if bucket:
                for entry in bucket:
                    if entry[1] in core:
                        candidates.append(entry)
    wildcards = catalog.get("wildcard_patterns")
    if wildcards:
        candidates.extend(wildcards)
    if len(candidates) > 1:
        candidates.sort(key=lambda item: item[0])
    return candidates


def _translate_segment(segment, catalog, _depth=0):
    if not segment or not _ZH_RE.search(segment):
        return segment
    # Preserve leading/trailing whitespace
    lead_len = len(segment) - len(segment.lstrip())
    trail_len = len(segment) - len(segment.rstrip())
    lead = segment[:lead_len]
    trail = segment[len(segment) - trail_len:] if trail_len else ""
    core = segment.strip()

    hit = catalog["exact"].get(core)
    if hit is not None:
        return lead + hit + trail

    if _depth < 4:
        # Handle JSON key-value lines in diagnostic tooltips (e.g. '  "notes": "中文..."')
        jm = _JSON_KV_RE.match(core)
        if jm and _ZH_RE.search(jm.group(2)):
            inner = _translate_segment(jm.group(2), catalog, _depth + 1)
            return lead + jm.group(1) + inner + jm.group(3) + trail

        # Handle trailing numeric measurement unit (e.g. '供体–受体距离 1.85 Å')
        um = _TRAIL_UNIT_RE.match(core)
        if um and _ZH_RE.search(um.group(1)):
            head_tr = _translate_segment(um.group(1), catalog, _depth + 1)
            if not _ZH_RE.search(head_tr):
                return lead + head_tr + " " + um.group(2) + trail

        patterns_obj = catalog["patterns"]
        candidates = _candidate_patterns(core, catalog)
        if candidates is not None:
            for idx, _anc, repl in candidates:
                rx = patterns_obj.compile_at(idx)
                if rx is None:
                    continue
                m = rx.match(core)
                if m:
                    def _sub(match, r=repl):
                        groups = [
                            _translate_segment(g, catalog, _depth + 1) if (g and _ZH_RE.search(g)) else (g or "")
                            for g in match.groups()
                        ]
                        def _rep_ref(ref_m):
                            gidx = int(ref_m.group(1))
                            return groups[gidx - 1] if 1 <= gidx <= len(groups) else ref_m.group(0)
                        return _REF_RE.sub(_rep_ref, r)
                    out = rx.sub(_sub, core, count=1)
                    if _ZH_RE.search(out):
                        out = _translate_segment(out, catalog, _depth + 1)
                    return lead + out + trail
        else:
            for rx, repl, anchors in patterns_obj:
                if anchors:
                    if len(anchors) == 1:
                        if anchors[0] not in core:
                            continue
                    elif not any(a in core for a in anchors):
                        continue
                m = rx.match(core)
                if m:
                    def _sub(match, r=repl):
                        groups = [
                            _translate_segment(g, catalog, _depth + 1) if (g and _ZH_RE.search(g)) else (g or "")
                            for g in match.groups()
                        ]
                        def _rep_ref(ref_m):
                            gidx = int(ref_m.group(1))
                            return groups[gidx - 1] if 1 <= gidx <= len(groups) else ref_m.group(0)
                        return _REF_RE.sub(_rep_ref, r)
                    out = rx.sub(_sub, core, count=1)
                    if _ZH_RE.search(out):
                        out = _translate_segment(out, catalog, _depth + 1)
                    return lead + out + trail

        # Split multi-sentence Chinese blocks on '。' (with or without following '；'/space)
        if _SENT_CHECK_RE.search(core):
            sents = [s.strip() for s in _SENT_SPLIT_RE.split(core) if s.strip()]
            if len(sents) > 1:
                joined = " ".join(_translate_segment(s, catalog, _depth + 1) for s in sents)
                if not _ZH_RE.search(joined):
                    return lead + joined + trail
                core = joined

        # Split composed strings on ' · ', ' / ', '；', or ' ↔ ' when parts translate cleanly
        for sep_re in _SEP_RES:
            if sep_re.search(core):
                raw_parts = sep_re.split(core)
                if len(raw_parts) > 1:
                    out_parts = []
                    for idx, p in enumerate(raw_parts):
                        if idx % 2 == 1:
                            out_parts.append("; " if "；" in p else p)
                        else:
                            out_parts.append(_translate_segment(p, catalog, _depth + 1))
                    joined = "".join(out_parts)
                    if not _ZH_RE.search(joined):
                        return lead + joined + trail
                    core = joined

        # Handle parenthesized chain suffix like 'prot (A 链)' or 'prot · A 链'
        if "链" in core:
            cand = _CHAIN_RE.sub(r"Chain \1", core)
            if cand != core and not _ZH_RE.search(cand):
                return lead + _normalize_en_punctuation(cand) + trail

        # Try translating 'Prefix：Suffix' when Prefix is a known exact key
        if "：" in core:
            head, tail = core.split("：", 1)
            if head and (head in catalog["exact"] or (head + "：") in catalog["exact"]):
                t_head = catalog["exact"].get(head + "：")
                if t_head is None:
                    t_head = catalog["exact"][head] + ": "
                t_tail = _translate_segment(tail, catalog, _depth + 1) if tail else ""
                joined = t_head + t_tail.lstrip()
                if not _ZH_RE.search(joined):
                    return lead + joined + trail
                core = joined

    return lead + _apply_phrases(core, catalog) + trail


def _apply_phrases(text, catalog):
    out = text
    for src, dst in catalog["phrases"]:
        if src in out:
            out = out.replace(src, dst)
    return _normalize_en_punctuation(out)


def _translate_plain(text, catalog):
    hit = catalog["exact"].get(text)
    if hit is not None:
        return hit
    if "\n" in text:
        return "\n".join(_translate_segment(line, catalog) for line in text.split("\n"))
    return _translate_segment(text, catalog)


@lru_cache(maxsize=32768)
def _translate_cached(lang, text):
    if lang == DEFAULT_LANGUAGE or not text or not _ZH_RE.search(text):
        return text
    catalog = _load_catalog(lang)
    hit = catalog["exact"].get(text)
    if hit is not None:
        return hit
    if "<" in text and ">" in text:
        tokens = _HTML_TAG_RE.split(text)
        out = []
        for idx, tok in enumerate(tokens):
            if idx % 2 == 1:
                out.append(tok)
            else:
                out.append(_translate_plain(tok, catalog) if _ZH_RE.search(tok) else tok)
        return "".join(out)
    return _translate_plain(text, catalog)


@lru_cache(maxsize=4096)
def _translate_template_cached(lang, template):
    if lang == DEFAULT_LANGUAGE or not template or not _ZH_RE.search(template):
        return template
    catalog = _load_catalog(lang)
    hit = catalog["exact"].get(template)
    if hit is not None:
        return hit
    placeholders = []

    def _stash(match):
        token = f"__IIFMT{len(placeholders)}__"
        placeholders.append(match.group(0))
        return token

    protected = _FMT_PLACEHOLDER_RE.sub(_stash, template)
    translated = _translate_cached(lang, protected)
    for idx, orig in enumerate(placeholders):
        translated = translated.replace(f"__IIFMT{idx}__", orig)
    return translated


def tr(text):
    """Translate ``text`` into the active language (zero-cost identity in ``zh_CN``)."""
    if not isinstance(text, str) or not text:
        return text
    lang = get_language()
    if lang == DEFAULT_LANGUAGE or not _ZH_RE.search(text):
        return text
    return _translate_cached(lang, text)


def trf(zh_template, *args, **kwargs):
    """O(1) parameterized translation helper: translates static template, then formats."""
    lang = get_language()
    tmpl = zh_template if (lang == DEFAULT_LANGUAGE or not _ZH_RE.search(zh_template)) else _translate_template_cached(lang, zh_template)
    if args or kwargs:
        return tmpl.format(*args, **kwargs)
    return tmpl


def is_live_retranslating():
    """Return True while a top-level live language switch is actively walking a widget tree."""
    return _live_retranslate_depth > 0


# ---------------------------------------------------------------------------
# Live Lossless Qt Widget-Tree Retranslator (Top-Level Only, Zero Per-Widget Filters)
# ---------------------------------------------------------------------------
def _sync_prop(obj, key, getter, setter):
    """Store canonical source string in Qt dynamic properties and apply ``tr()``."""
    try:
        current = getter()
    except Exception:
        return
    if not isinstance(current, str) or not current:
        return
    src_key = "_ii_src_" + key
    last_key = "_ii_last_" + key
    saved_src = obj.property(src_key)
    last_applied = obj.property(last_key)
    # Refresh canonical source whenever app code updates the widget to a genuinely
    # new string (whether Chinese or ASCII/numeric), avoiding clobbering ASCII updates.
    if saved_src is None or (current != last_applied and current != saved_src):
        saved_src = current
        obj.setProperty(src_key, saved_src)
    rendered = tr(str(saved_src))
    obj.setProperty(last_key, rendered)
    if rendered != current:
        try:
            setter(rendered)
        except Exception:
            pass


def _retranslate_action(action, visited_menus):
    if action is None or action.property("_ii_skip_i18n"):
        return
    _sync_prop(action, "text", action.text, action.setText)
    _sync_prop(action, "tip", action.toolTip, action.setToolTip)
    if isinstance(action, QtWidgets.QWidgetAction):
        dw = action.defaultWidget()
        if dw is not None:
            retranslate_widget_tree(dw, _visited_menus=visited_menus)
    sub = action.menu()
    if sub is not None and id(sub) not in visited_menus:
        _retranslate_menu(sub, visited_menus)


def _retranslate_menu(menu, visited_menus):
    if menu is None or id(menu) in visited_menus or menu.property("_ii_skip_i18n"):
        return
    visited_menus.add(id(menu))
    _sync_prop(menu, "title", menu.title, menu.setTitle)
    for act in menu.actions():
        _retranslate_action(act, visited_menus)


def _retranslate_item_text(item, col, getter, setter, *, role_offset=_ITEM_TEXT_ROLE_OFFSET):
    if item is None or not _ensure_qt():
        return
    role_src = int(QtCore.Qt.UserRole) + role_offset
    role_last = int(QtCore.Qt.UserRole) + role_offset + 1
    try:
        current = getter()
    except Exception:
        return
    if not isinstance(current, str) or not current:
        return
    saved_src = item.data(role_src) if col is None else item.data(col, role_src)
    last_val = item.data(role_last) if col is None else item.data(col, role_last)
    if saved_src is None or (current != last_val and current != saved_src):
        saved_src = current
        if col is None:
            item.setData(role_src, saved_src)
        else:
            item.setData(col, role_src, saved_src)
    rendered = tr(str(saved_src))
    if col is None:
        item.setData(role_last, rendered)
    else:
        item.setData(col, role_last, rendered)
    if rendered != current:
        try:
            setter(rendered)
        except Exception:
            pass


def _retranslate_item_tip(item, col, getter, setter):
    _retranslate_item_text(item, col, getter, setter, role_offset=_ITEM_TIP_ROLE_OFFSET)


def retranslate_widget_tree(root, *, _visited_menus=None):
    """Idempotently translate a Qt widget subtree (and attached menus) into active language."""
    if root is None or not _ensure_qt():
        return
    visited_menus = set() if _visited_menus is None else _visited_menus
    widgets = [root] + list(root.findChildren(QtWidgets.QWidget))
    for w in widgets:
        if w.property("_ii_skip_i18n"):
            continue
        _sync_prop(w, "tip", w.toolTip, w.setToolTip)
        _sync_prop(w, "acc", w.accessibleName, w.setAccessibleName)
        if w.windowTitle():
            _sync_prop(w, "wtitle", w.windowTitle, w.setWindowTitle)
        if isinstance(w, QtWidgets.QGroupBox):
            _sync_prop(w, "gtitle", w.title, w.setTitle)
        elif isinstance(w, QtWidgets.QLabel):
            if hasattr(w, "full_text") and hasattr(w, "_fit") and isinstance(w.full_text, str):
                def _set_full(txt, lbl=w):
                    lbl.full_text = txt
                    lbl._fit()
                _sync_prop(w, "fulltext", lambda lbl=w: lbl.full_text, _set_full)
            else:
                _sync_prop(w, "text", w.text, w.setText)
        elif isinstance(w, QtWidgets.QAbstractButton):
            getter = w.fullText if hasattr(w, "fullText") else w.text
            _sync_prop(w, "text", getter, w.setText)
            if hasattr(w, "menu") and w.menu() is not None:
                _retranslate_menu(w.menu(), visited_menus)
        elif isinstance(w, QtWidgets.QLineEdit):
            _sync_prop(w, "ph", w.placeholderText, w.setPlaceholderText)
            if w.text() in ("已保留的高级选区", "Saved advanced selection") or w.property("_ii_src_sentinel") is not None:
                _sync_prop(w, "sentinel", w.text, w.setText)
        elif isinstance(w, QtWidgets.QPlainTextEdit):
            if _ZH_RE.search(w.toPlainText()) or w.property("_ii_src_plain") is not None:
                _sync_prop(w, "plain", w.toPlainText, w.setPlainText)
        elif isinstance(w, QtWidgets.QTextBrowser):
            if _ZH_RE.search(w.toPlainText()) or w.property("_ii_src_html") is not None:
                _sync_prop(w, "html", w.toHtml, w.setHtml)
        elif isinstance(w, QtWidgets.QTabWidget):
            for idx in range(w.count()):
                _sync_prop(w, f"tab_{idx}", lambda i=idx, tw=w: tw.tabText(i),
                           lambda txt, i=idx, tw=w: tw.setTabText(i, txt))
                _sync_prop(w, f"tabtip_{idx}", lambda i=idx, tw=w: tw.tabToolTip(i),
                           lambda txt, i=idx, tw=w: tw.setTabToolTip(i, txt))
        elif isinstance(w, QtWidgets.QComboBox):
            if w.lineEdit() is not None:
                _sync_prop(w.lineEdit(), "ph", w.lineEdit().placeholderText, w.lineEdit().setPlaceholderText)
            has_dict_items = hasattr(w, "_expression_index") or (
                w.count() > 0 and isinstance(w.itemData(0), dict)
            )
            if not w.isEditable() or has_dict_items:
                prev = w.blockSignals(True)
                try:
                    cur_idx = w.currentIndex()
                    old_cur_text = w.itemText(cur_idx) if cur_idx >= 0 else None
                    for idx in range(w.count()):
                        _sync_prop(w, f"cb_{idx}", lambda i=idx, cb=w: cb.itemText(i),
                                   lambda txt, i=idx, cb=w: cb.setItemText(i, txt))
                        tip = w.itemData(idx, QtCore.Qt.ToolTipRole)
                        if isinstance(tip, str) and (_ZH_RE.search(tip) or w.property(f"_ii_src_cbtip_{idx}") is not None):
                            _sync_prop(w, f"cbtip_{idx}",
                                       lambda i=idx, cb=w: cb.itemData(i, QtCore.Qt.ToolTipRole) or "",
                                       lambda txt, i=idx, cb=w: cb.setItemData(i, txt, QtCore.Qt.ToolTipRole))
                    if has_dict_items and cur_idx >= 0 and w.lineEdit() is not None:
                        if w.lineEdit().text() == old_cur_text:
                            w.lineEdit().setText(w.itemText(cur_idx))
                finally:
                    w.blockSignals(prev)
        elif isinstance(w, QtWidgets.QListWidget):
            prev = w.blockSignals(True)
            try:
                for idx in range(w.count()):
                    item = w.item(idx)
                    if item is not None:
                        _retranslate_item_text(item, None, item.text, item.setText)
                        _retranslate_item_tip(item, None, item.toolTip, item.setToolTip)
            finally:
                w.blockSignals(prev)
        elif isinstance(w, QtWidgets.QTableWidget):
            prev = w.blockSignals(True)
            was_sorting = w.isSortingEnabled()
            if was_sorting:
                w.setSortingEnabled(False)
            try:
                for c in range(w.columnCount()):
                    hdr = w.horizontalHeaderItem(c)
                    if hdr is not None:
                        _retranslate_item_text(hdr, None, hdr.text, hdr.setText)
                        _retranslate_item_tip(hdr, None, hdr.toolTip, hdr.setToolTip)
                for r in range(w.rowCount()):
                    vhdr = w.verticalHeaderItem(r)
                    if vhdr is not None:
                        _retranslate_item_text(vhdr, None, vhdr.text, vhdr.setText)
                        _retranslate_item_tip(vhdr, None, vhdr.toolTip, vhdr.setToolTip)
                    for c in range(w.columnCount()):
                        cell = w.item(r, c)
                        if cell is not None:
                            _retranslate_item_text(cell, None, cell.text, cell.setText)
                            _retranslate_item_tip(cell, None, cell.toolTip, cell.setToolTip)
            finally:
                if was_sorting:
                    w.setSortingEnabled(True)
                w.blockSignals(prev)
        elif isinstance(w, QtWidgets.QTableView):
            model = w.model()
            if model is not None and hasattr(model, "refresh_i18n"):
                try:
                    model.refresh_i18n()
                except Exception:
                    pass
            try:
                w.viewport().update()
                hdr = w.horizontalHeader()
                if hdr is not None:
                    hdr.viewport().update()
            except Exception:
                pass
        elif isinstance(w, QtWidgets.QTreeWidget):
            prev = w.blockSignals(True)
            was_sorting = w.isSortingEnabled()
            if was_sorting:
                w.setSortingEnabled(False)
            try:
                hdr = w.headerItem()
                if hdr is not None:
                    for c in range(w.columnCount()):
                        _retranslate_item_text(hdr, c, lambda col=c, h=hdr: h.text(col),
                                               lambda txt, col=c, h=hdr: h.setText(col, txt))
                        _retranslate_item_tip(hdr, c, lambda col=c, h=hdr: h.toolTip(col),
                                              lambda txt, col=c, h=hdr: h.setToolTip(col, txt))
                stack = [w.topLevelItem(i) for i in range(w.topLevelItemCount())]
                while stack:
                    node = stack.pop()
                    if node is None:
                        continue
                    for c in range(w.columnCount()):
                        _retranslate_item_text(node, c, lambda col=c, n=node: n.text(col),
                                               lambda txt, col=c, n=node: n.setText(col, txt))
                        _retranslate_item_tip(node, c, lambda col=c, n=node: n.toolTip(col),
                                              lambda txt, col=c, n=node: n.setToolTip(col, txt))
                    for k in range(node.childCount()):
                        stack.append(node.child(k))
            finally:
                if was_sorting:
                    w.setSortingEnabled(True)
                w.blockSignals(prev)
        elif isinstance(w, QtWidgets.QMenu):
            _retranslate_menu(w, visited_menus)
        for act in QtWidgets.QWidget.actions(w):
            _retranslate_action(act, visited_menus)
    # Reflow widgets that cache fixed button widths from rendered text (e.g. CompactCards)
    for w in widgets:
        if hasattr(w, "_align_popup_columns") and hasattr(w, "_reflow"):
            try:
                w._align_popup_columns()
                w._reflow()
            except Exception:
                pass


def _get_live_binder_cls():
    global _LIVE_BINDER_CLS
    if _LIVE_BINDER_CLS is not None:
        return _LIVE_BINDER_CLS

    class _LiveI18nBinder(QtCore.QObject):
        """Top-level live language binder: 1 Show filter on root + language_bus signal only."""

        def __init__(self, widget, on_change=None):
            super().__init__(widget)
            self._widget_ref = weakref.ref(widget)
            self._on_change = on_change
            self._last_lang = DEFAULT_LANGUAGE
            self._retranslating = False
            widget.installEventFilter(self)
            language_bus().changed.connect(self._handle_change)

        def _handle_change(self, lang):
            global _live_retranslate_depth
            w = self._widget_ref()
            if w is None or self._retranslating:
                return
            self._retranslating = True
            self._last_lang = lang
            _live_retranslate_depth += 1
            try:
                if self._on_change is not None:
                    try:
                        self._on_change()
                    except Exception:
                        pass
                retranslate_widget_tree(w)
            finally:
                _live_retranslate_depth -= 1
                self._retranslating = False

        def eventFilter(self, watched, event):
            if event.type() == QtCore.QEvent.Show and watched is self._widget_ref():
                lang = get_language()
                if lang != self._last_lang:
                    self._handle_change(lang)
            return False

    _LIVE_BINDER_CLS = _LiveI18nBinder
    return _LIVE_BINDER_CLS


def install_live_i18n(widget, on_change=None):
    """Attach top-level live language switching to ``widget`` (zero per-widget child filters)."""
    if widget is None or not _ensure_qt():
        return
    existing = getattr(widget, "_ii_i18n_binder_ref", None)
    binder = existing() if existing is not None else None
    if binder is not None:
        if on_change is not None:
            binder._on_change = on_change
        if get_language() != DEFAULT_LANGUAGE:
            retranslate_widget_tree(widget)
        return
    binder_cls = _get_live_binder_cls()
    binder = binder_cls(widget, on_change=on_change)
    widget._ii_i18n_binder_ref = weakref.ref(binder)
    if get_language() != DEFAULT_LANGUAGE:
        retranslate_widget_tree(widget)
