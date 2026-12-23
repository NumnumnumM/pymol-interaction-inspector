"""Standalone, offline HTML reports with native SVG and source-index evidence."""
import hashlib
from html import escape
import json
from math import isfinite
import re
from xml.etree import ElementTree as ET

from .projects import ProjectError, atomic_text

SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
_URL_RE = re.compile(r"url\s*\((.*?)\)", re.I | re.S)
_SAFE_URL_RE = re.compile(r"#[A-Za-z_][A-Za-z0-9_.:-]*")
_VERIFIED_SVG_DIGESTS = set()


def _svg_digest(text):
    return hashlib.blake2b(text.encode("utf-8"), digest_size=16).digest()


def safe_svg(text, contacts=()):
    """Only locally painted SVG is expected; reject active/external content."""
    if len(text) > 32*1024*1024 or "<!ENTITY" in text.upper():
        raise ProjectError("结构图 SVG 过大或包含实体声明。")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as error:
        raise ProjectError("无法读取结构图 SVG。") from error
    if root.tag != "{"+SVG+"}svg":
        raise ProjectError("结构图不是 SVG。")
    for element in root.iter():
        tag = element.tag.rsplit("}", 1)[-1].lower()
        if tag in {"script", "style", "foreignobject", "image", "iframe", "audio", "video", "a"}:
            raise ProjectError("结构图包含外部或可执行内容。")
        for name, value in element.attrib.items():
            key = name.rsplit("}", 1)[-1].lower()
            if key.startswith("on") or key in {"href", "src"} and not value.startswith("#"):
                raise ProjectError("结构图包含外部链接或事件。")
            if "url" in value.lower():
                resources = _URL_RE.findall(value)
                if any(not _SAFE_URL_RE.fullmatch(resource.strip().strip("\"'"))
                       for resource in resources):
                    raise ProjectError("结构图包含外部资源。")
    if contacts:
        from .i18n import tr
        for contact in contacts:
            point = contact.get("label", ())
            if len(point) != 2 or not all(isfinite(float(v)) for v in point):
                continue
            radius = max(16., min(32., float(contact.get("radius", 14))+4.))
            ET.SubElement(root, "{"+SVG+"}circle", {
                "cx": str(point[0]), "cy": str(point[1]), "r": str(radius),
                "class": "contact-hit", "data-index": str(int(contact["index"])),
                "fill": "transparent", "stroke": "none", "tabindex": "0", "role": "button",
                "aria-label": tr("接触 " + str(contact.get("number", int(contact["index"])+1)))})
    output = ET.tostring(root, encoding="unicode")
    if len(_VERIFIED_SVG_DIGESTS) > 512:
        _VERIFIED_SVG_DIGESTS.clear()
    _VERIFIED_SVG_DIGESTS.add(_svg_digest(output))
    return output


def _residue(value):
    from .i18n import is_default_language, tr
    parts = str(value or "").split("/")
    if len(parts) < 2:
        return str(value or "")
    chain = parts[-2]
    if is_default_language():
        return parts[-1] + " · " + ((chain + "链") if chain != "-" else "空链")
    return parts[-1] + " · " + (tr("空链") if chain == "-" else ("Chain " + chain))


def report_page(result, title, svg, contacts, indices=None):
    shown = set(range(len(result["interactions"]))) if indices is None else set(indices)
    selected = [c for c in contacts if c["index"] in shown]
    numbers = {c["index"]: c["number"] for c in selected}
    rows = []
    for index in sorted(shown):
        row = result["interactions"][index]
        rows.append(dict(index=index, number=numbers.get(index, str(index+1).zfill(2)),
            a=_residue(row.get("a_residue")), b=_residue(row.get("b_residue")),
            kind=row["type"], status=row["status"], distance=row["distance"],
            angle=row.get("angle"), donor_side=row.get("donor_side"),
            notes=row.get("notes", ""), geometry=row.get("geometry", {})))
    clashes = [
        dict(a=c.get("a_residue", ""), a_atom=c.get("a_atom", ""),
             b=c.get("b_residue", ""), b_atom=c.get("b_atom", ""),
             distance=c.get("distance"))
        for c in (result.get("clashes") or ())
    ]
    from .i18n import get_language, is_default_language, tr
    if not is_default_language():
        rows = [dict(r, notes=tr(r["notes"])) for r in rows]
        warnings = [tr(w) for w in (result.get("warnings") or ())]
    else:
        warnings = result.get("warnings", [])
    return dict(title=tr(str(title)), svg=safe_svg(svg, selected), rows=rows,
                clashes=clashes,
                parameters=result.get("parameters", {}), warnings=warnings,
                total=len(result["interactions"]), state=result.get("state", 1),
                version=result.get("plugin_version", ""),
                rules_version=result.get("rules_version") or "unknown",
                snapshot_status=result.get("source_validation", {}).get("status", "unknown"))


_I18N_ZH = {
    "light_mode": "白底 / 浅色",
    "dark_mode": "深色模式",
    "print_pdf": "打印 / PDF",
    "github_home": "GitHub 主页",
    "subtitle": "离线交互报告 · 点击图中接触编号或右侧表格查看几何证据。图示表示输入结构与判据下的接触，不代表结合能；二维排布不代表三维距离。",
    "select_system": "选择体系",
    "kpi_total": "筛选接触总数",
    "kpi_matched": "符合判据",
    "kpi_matched_sub": "满足距离与角度条件",
    "kpi_candidate": "候选接触",
    "kpi_candidate_sub": "缺显式氢或需复核",
    "kpi_min": "最近接触距离",
    "fit_view": "查看全图",
    "zoom_out": "缩小",
    "zoom_in": "放大",
    "download_svg": "下载 SVG",
    "pan_zoom_hint": "拖动平移 · Ctrl＋滚轮缩放",
    "evidence_title": "接触证据",
    "evidence_empty": "选择一条接触查看详细几何参数。",
    "search_placeholder": "搜索残基、链或相互作用类型…",
    "search_aria": "搜索接触",
    "col_num": "编号",
    "col_pair": "A ↔ B",
    "col_type": "类型",
    "col_dist": "距离 / Å",
    "params_summary": "分析参数与结构提示",
    "footer": "无需安装 PyMOL 或联网即可阅读。保留候选证据状态、原始接触索引和参数；缺少显式氢的候选氢键不会因导出而变为已验证氢键。",
    "show_all": "全部显示",
    "count_suffix": " 条",
    "orig_total_prefix": "原分析共 ",
    "state_sep": " · 构象 ",
    "clash_present_prefix": "含 ",
    "clash_present_suffix": " 对空间冲突 (< 1.5 Å)",
    "clash_none": "无异常近距冲突 (< 1.5 Å)",
    "copy_citation": "复制引用",
    "copied": "已复制",
    "status_candidate": "候选",
    "status_matched": "符合判据",
    "candidate_prefix": "候选 ",
    "donor_center_prefix": "供体 / 中心：目标 ",
    "angle_pi_plane": "环面夹角",
    "geometry_details": "几何明细",
    "clash_block_title": "空间冲突 (< 1.5 Å):",
    "plugin_version_prefix": "插件版本：",
    "rules_version_prefix": "测量规则版本：",
    "names": {
        "hbond": "氢键",
        "hydrophobic": "疏水接触",
        "salt_bridge": "盐桥",
        "pi_stacking": "π–π 堆积",
        "cation_pi": "阳离子–π",
        "water_bridge": "水桥",
        "halogen_bond": "卤键",
        "metal_coordination": "金属配位",
    },
}

_I18N_EN = {
    "light_mode": "Light Mode",
    "dark_mode": "Dark Mode",
    "print_pdf": "Print / PDF",
    "github_home": "GitHub",
    "subtitle": "Offline interactive report · Click any contact on the diagram or table to inspect geometric evidence. 2D layout is not to 3D scale.",
    "select_system": "Select System",
    "kpi_total": "Filtered Contacts",
    "kpi_matched": "Matched",
    "kpi_matched_sub": "Distance & angle verified",
    "kpi_candidate": "Candidate Contacts",
    "kpi_candidate_sub": "Missing H or needs review",
    "kpi_min": "Min Distance",
    "fit_view": "Fit View",
    "zoom_out": "Zoom out",
    "zoom_in": "Zoom in",
    "download_svg": "Download SVG",
    "pan_zoom_hint": "Drag to pan · Ctrl+wheel to zoom",
    "evidence_title": "Contact Evidence",
    "evidence_empty": "Select a contact to inspect detailed geometry.",
    "search_placeholder": "Filter residues, chains, or interaction types…",
    "search_aria": "Filter contacts",
    "col_num": "#",
    "col_pair": "A ↔ B",
    "col_type": "Type",
    "col_dist": "Distance (Å)",
    "params_summary": "Parameters & Diagnostics",
    "footer": "Standalone offline report — no PyMOL or internet required. Preserves candidate status, source indices, and analysis parameters.",
    "show_all": "Show All",
    "count_suffix": "",
    "orig_total_prefix": "Original total: ",
    "state_sep": " · State ",
    "clash_present_prefix": "",
    "clash_present_suffix": " steric clash(es) (< 1.5 Å)",
    "clash_none": "No steric clashes (< 1.5 Å)",
    "copy_citation": "Copy Citation",
    "copied": "Copied",
    "status_candidate": "Candidate",
    "status_matched": "Matched",
    "candidate_prefix": "Candidate ",
    "donor_center_prefix": "Donor / Center: Target ",
    "angle_pi_plane": "Ring plane angle",
    "geometry_details": "Geometry Details",
    "clash_block_title": "Steric Clashes (< 1.5 Å):",
    "plugin_version_prefix": "Plugin Version: ",
    "rules_version_prefix": "Rules Version: ",
    "names": {
        "hbond": "H-Bond",
        "hydrophobic": "Hydrophobic",
        "salt_bridge": "Salt Bridge",
        "pi_stacking": "π–π Stacking",
        "cation_pi": "Cation–π",
        "water_bridge": "Water Bridge",
        "halogen_bond": "Halogen Bond",
        "metal_coordination": "Metal Coord.",
    },
}


def _safe_json(payload):
    """Serialize JSON safely for embedding inside an inline HTML <script> block."""
    data = json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    for token, replacement in (("&", "\\u0026"), ("<", "\\u003c"), (">", "\\u003e"),
                               ("\u2028", "\\u2028"), ("\u2029", "\\u2029")):
        data = data.replace(token, replacement)
    return data


def _report_i18n():
    from .i18n import is_default_language, is_english, tr
    if is_default_language():
        return _I18N_ZH
    if is_english():
        return _I18N_EN
    localized = {}
    for key, value in _I18N_ZH.items():
        if isinstance(value, dict):
            localized[key] = {k: tr(v) for k, v in value.items()}
        else:
            localized[key] = tr(value)
    return localized


def render_report(pages, title="Interaction Inspector · 相互作用分析报告"):
    from .i18n import get_language, tr
    if not pages:
        raise ProjectError(tr("没有可以导出的分析体系。"))
    for page in pages:
        svg = page.get("svg", "")
        if not isinstance(svg, str) or _svg_digest(svg) not in _VERIFIED_SVG_DIGESTS:
            safe_svg(svg)
    html_lang = get_language().replace("_", "-")
    i18n_data = _report_i18n()
    tokens = {
        "__REPORT_LANG__": escape(html_lang),
        "__REPORT_TITLE__": escape(tr(title)),
        "__REPORT_I18N__": _safe_json(i18n_data),
        "__REPORT_DATA__": _safe_json(pages),
    }
    return re.sub(r"__REPORT_(?:LANG|TITLE|I18N|DATA)__", lambda m: tokens[m.group(0)], _HTML)


def write_report(pages, path, title="Interaction Inspector · 相互作用分析报告"):
    return atomic_text(path, render_report(pages, title))


_HTML = r'''<!doctype html>
<html lang="__REPORT_LANG__"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; base-uri 'none'; object-src 'none'">
<title>__REPORT_TITLE__</title><style>
:root{
 --bg:#1f2228;--surface:#272b33;--raised:#303540;--border:#3e4552;--divider:#343a46;
 --text:#f1f4f9;--muted:#9aa4b2;--accent:#5eb8ff;--ok:#5eead4;--warn:#f3c16e;--danger:#f87171;
 --selected:#253d56;--radius:8px;color-scheme:dark;--hyd:#4ade80;
 font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
body.light{
 --bg:#f5f7fa;--surface:#ffffff;--raised:#eef2f7;--border:#d4dce6;--divider:#e5eaf0;
 --text:#1b1f23;--muted:#57606a;--accent:#0969da;--ok:#0f766e;--warn:#b45309;--danger:#cf222e;
 --selected:#dbeafe;color-scheme:light;--hyd:#15803d;
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--text);font-size:13px;line-height:1.55}
.wrap{max-width:1520px;margin:auto;padding:20px 24px 28px}
header{display:flex;align-items:center;justify-content:space-between;gap:14px;flex-wrap:wrap;margin-bottom:12px}
.brand{display:flex;align-items:center;gap:10px}
.dot{width:10px;height:10px;border-radius:5px;background:var(--accent);flex:none}
h1{font-size:19px;font-weight:700;margin:0}
.head-actions{display:flex;align-items:center;gap:8px;flex-wrap:wrap}
.subtitle{color:var(--muted);font-size:12px;margin:0 0 14px}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
button,select,input{font:inherit;background:var(--surface);color:var(--text);border:1px solid var(--border);border-radius:6px;padding:6px 11px}
button{cursor:pointer;font-size:12px;font-weight:500;transition:background .12s,border-color .12s}
button:hover{background:var(--raised);border-color:var(--accent)}
select{max-width:100%;min-width:260px}
nav{display:flex;align-items:center;gap:10px;margin-bottom:14px;flex-wrap:wrap}
.kpis{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:10px;margin-bottom:14px}
.kpi{background:var(--surface);border:1px solid var(--border);border-radius:var(--radius);padding:10px 14px}
.kpi-lbl{font-size:11px;color:var(--muted);margin-bottom:3px}
.kpi-val{font-size:20px;font-weight:700;font-variant-numeric:tabular-nums}
.kpi-sub{font-size:11px;color:var(--muted);margin-top:2px}
.chips{display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:12px}
.chip{border-radius:999px;padding:3px 10px;font-size:12px;font-weight:600;border:1px solid var(--border);background:var(--surface);color:var(--muted)}
.chip.active{color:var(--text)}
main{display:grid;grid-template-columns:minmax(0,1.55fr) minmax(350px,1fr);gap:16px}
.card{background:var(--surface);border:1px solid var(--border);border-radius:var(--radius);padding:14px}
.toolbar{display:flex;align-items:center;gap:8px;margin-bottom:10px;flex-wrap:wrap}
.diagram{background:var(--bg);border:1px solid var(--divider);border-radius:6px;min-height:480px;height:66vh;overflow:hidden;touch-action:none}
.diagram svg{width:100%;height:100%;display:block}
.contact-hit{cursor:pointer}
.contact-hit.selected{stroke:var(--accent);stroke-width:3;fill:#5eb8ff33}
.evidence{padding:14px;background:var(--raised);border:1px solid var(--border);border-left:3px solid var(--accent);border-radius:6px;margin-bottom:12px;min-height:112px}
.ev-head{display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap}
.evidence h2{font-size:15px;margin:0}
.pill{display:inline-block;padding:1px 7px;border-radius:999px;font-size:11px;font-weight:600;margin-right:6px}
.distance{font-size:24px;font-weight:700;font-variant-numeric:tabular-nums;margin:6px 0 4px}
.muted{color:var(--muted);font-size:12px}
.search{width:100%;margin-bottom:10px;background:var(--bg)}
.table-scroll{max-height:42vh;overflow:auto;border:1px solid var(--divider);border-radius:6px}
table{width:100%;border-collapse:collapse;font-size:12px}
th,td{padding:8px 9px;border-bottom:1px solid var(--divider);text-align:left}
th{position:sticky;top:0;background:var(--raised);font-weight:600;color:var(--muted);font-size:11px}
tr[data-index]{cursor:pointer}
tr[data-index]:hover{background:var(--raised)}
tr.selected{background:var(--selected)}
td:last-child{white-space:nowrap;text-align:right;font-variant-numeric:tabular-nums}
.type-dot{display:inline-block;width:8px;height:8px;border-radius:4px;margin-right:6px;vertical-align:middle}
details{margin-top:14px;border-top:1px solid var(--divider);padding-top:10px}
summary{cursor:pointer;font-weight:600;color:var(--muted);font-size:12px}
pre{white-space:pre-wrap;word-break:break-word;font-size:11px;color:var(--muted);background:var(--bg);padding:10px;border-radius:6px;border:1px solid var(--divider)}
footer{margin-top:18px;font-size:12px;color:var(--muted);border-top:1px solid var(--divider);padding-top:12px}
@media(max-width:920px){.wrap{padding:12px}.kpis{grid-template-columns:repeat(2,1fr)}main{grid-template-columns:1fr}.diagram{height:54vh;min-height:320px}}
@media print{body{background:#fff;color:#111}.head-actions,.toolbar,.chips,.search{display:none!important}.card,.kpi{box-shadow:none;break-inside:avoid}.table-scroll{max-height:none;overflow:visible}}
</style></head><body><div class="wrap">
<header><div class="brand"><span class="dot"></span><h1>__REPORT_TITLE__</h1></div>
<div class="head-actions"><button id="themeBtn" type="button" data-i18n="light_mode"></button><button id="printBtn" type="button" data-i18n="print_pdf"></button><a href="https://github.com/NumnumnumM/pymol-interaction-inspector" target="_blank" rel="noopener noreferrer" data-i18n="github_home"></a></div></header>
<p class="subtitle" data-i18n="subtitle"></p>
<nav><select id="systems" data-i18n-aria="select_system"></select><span id="scope" class="muted"></span></nav>
<section class="kpis" id="kpis">
 <div class="kpi"><div class="kpi-lbl" data-i18n="kpi_total"></div><div class="kpi-val" id="kpiTotal">—</div><div class="kpi-sub" id="kpiTotalSub"></div></div>
 <div class="kpi"><div class="kpi-lbl" data-i18n="kpi_matched"></div><div class="kpi-val" id="kpiMatched" style="color:var(--ok)">—</div><div class="kpi-sub" data-i18n="kpi_matched_sub"></div></div>
 <div class="kpi"><div class="kpi-lbl" data-i18n="kpi_candidate"></div><div class="kpi-val" id="kpiCandidate" style="color:var(--warn)">—</div><div class="kpi-sub" data-i18n="kpi_candidate_sub"></div></div>
 <div class="kpi"><div class="kpi-lbl" data-i18n="kpi_min"></div><div class="kpi-val" id="kpiMin" style="color:var(--accent)">—</div><div class="kpi-sub" id="kpiClashSub"></div></div>
</section>
<div class="chips" id="chips"></div>
<main>
 <section class="card"><div class="toolbar"><button id="fit" type="button" data-i18n="fit_view"></button><button id="out" type="button" data-i18n-aria="zoom_out">−</button><button id="in" type="button" data-i18n-aria="zoom_in">+</button><button id="dlSvg" type="button" data-i18n="download_svg"></button><span class="muted" data-i18n="pan_zoom_hint"></span></div><div id="diagram" class="diagram"></div></section>
 <section class="card"><div id="evidence" class="evidence"><h2 data-i18n="evidence_title"></h2><p class="muted" data-i18n="evidence_empty"></p></div><input id="query" class="search" data-i18n-placeholder="search_placeholder" data-i18n-aria="search_aria"><div class="table-scroll"><table><thead><tr><th data-i18n="col_num"></th><th data-i18n="col_pair"></th><th data-i18n="col_type"></th><th data-i18n="col_dist"></th></tr></thead><tbody id="rows"></tbody></table></div><details><summary data-i18n="params_summary"></summary><pre id="parameters"></pre></details></section>
</main>
<footer data-i18n="footer"></footer>
</div>
<script id="report-i18n" type="application/json">__REPORT_I18N__</script><script id="report-data" type="application/json">__REPORT_DATA__</script><script>
"use strict";
const I18N=JSON.parse(document.getElementById('report-i18n').textContent);
const pages=JSON.parse(document.getElementById('report-data').textContent), $=id=>document.getElementById(id);
const names=I18N.names||{};
const colors={hbond:'#4dc9db',hydrophobic:'var(--hyd)',salt_bridge:'#c596dc',pi_stacking:'#7aaef0',cation_pi:'#eb92ae',water_bridge:'#6cd4b8',halogen_bond:'#f27c5e',metal_coordination:'#a6d65c'};
document.querySelectorAll('[data-i18n]').forEach(n=>{const k=n.dataset.i18n;if(I18N[k]!=null)n.textContent=I18N[k]});
document.querySelectorAll('[data-i18n-placeholder]').forEach(n=>{const k=n.dataset.i18nPlaceholder;if(I18N[k]!=null)n.placeholder=I18N[k]});
document.querySelectorAll('[data-i18n-aria]').forEach(n=>{const k=n.dataset.i18nAria;if(I18N[k]!=null)n.setAttribute('aria-label',I18N[k])});
let page=null,selected=null,originalBox=null,drag=null,activeKinds=new Set(Object.keys(names));
const el=(tag,value,cls)=>{const node=document.createElement(tag);if(value!=null)node.textContent=value;if(cls)node.className=cls;return node};
pages.forEach((p,i)=>{const option=el('option',p.title);option.value=i;$('systems').appendChild(option)});
function buildChips(){
 const wrap=$('chips');wrap.replaceChildren();
 const present=new Set((page.rows||[]).map(r=>r.kind));
 Object.keys(names).forEach(k=>{
  if(!present.has(k))return;
  const cnt=page.rows.filter(r=>r.kind===k).length;
  const btn=el('button',names[k]+' '+cnt,'chip'+(activeKinds.has(k)?' active':''));
  btn.type='button';
  if(activeKinds.has(k)){btn.style.borderColor=colors[k];btn.style.color=colors[k]}
  btn.onclick=()=>{if(activeKinds.has(k))activeKinds.delete(k);else activeKinds.add(k);buildChips();table()};
  wrap.appendChild(btn);
 });
 if(present.size>1){
  const rst=el('button',I18N.show_all,'chip');rst.type='button';
  rst.onclick=()=>{activeKinds=new Set(Object.keys(names));buildChips();table()};
  wrap.appendChild(rst);
 }
}
function updateKpis(){
 const rows=page.rows||[];
 const matched=rows.filter(r=>r.status!=='candidate').length;
 const cand=rows.length-matched;
 const minD=rows.length?Math.min(...rows.map(r=>Number(r.distance))):null;
 $('kpiTotal').textContent=rows.length+I18N.count_suffix;
 $('kpiTotalSub').textContent=I18N.orig_total_prefix+page.total+I18N.state_sep+page.state;
 $('kpiMatched').textContent=matched+I18N.count_suffix;
 $('kpiCandidate').textContent=cand+I18N.count_suffix;
 $('kpiMin').textContent=minD!=null?minD.toFixed(2)+' Å':'—';
 const clashes=(page.clashes||[]).length;
 $('kpiClashSub').textContent=clashes?I18N.clash_present_prefix+clashes+I18N.clash_present_suffix:I18N.clash_none;
 if(clashes)$('kpiClashSub').style.color='var(--danger)';else $('kpiClashSub').style.color='';
}
function choose(index){
 selected=index;const row=page.rows.find(r=>r.index===index);if(!row)return;
 document.querySelectorAll('[data-index]').forEach(n=>n.classList.toggle('selected',Number(n.dataset.index)===index));
 const out=$('evidence');out.replaceChildren();
 const head=el('div',null,'ev-head');
 head.appendChild(el('h2',row.a+' ↔ '+row.b));
 const cp=el('button',I18N.copy_citation);cp.type='button';
 cp.onclick=()=>{const stTxt=row.status==='candidate'?I18N.status_candidate:I18N.status_matched;const txt=row.a+' ··· '+row.b+' | '+(names[row.kind]||row.kind)+' ('+stTxt+') | '+Number(row.distance).toFixed(2)+' Å'+(row.angle!=null?' | '+Number(row.angle).toFixed(1)+'°':'');if(navigator.clipboard)navigator.clipboard.writeText(txt);cp.textContent=I18N.copied;setTimeout(()=>cp.textContent=I18N.copy_citation,1400)};
 head.appendChild(cp);out.appendChild(head);
 const badges=el('div');badges.style.marginTop='6px';
 const tp=el('span',names[row.kind]||row.kind,'pill');tp.style.border='1px solid '+(colors[row.kind]||'var(--border)');tp.style.color=colors[row.kind]||'var(--text)';
 const st=el('span',row.status==='candidate'?I18N.status_candidate:I18N.status_matched,'pill');st.style.border='1px solid '+(row.status==='candidate'?'var(--warn)':'var(--ok)');st.style.color=row.status==='candidate'?'var(--warn)':'var(--ok)';
 badges.appendChild(tp);badges.appendChild(st);out.appendChild(badges);
 out.appendChild(el('div',Number(row.distance).toFixed(2)+' Å','distance'));
 if(row.angle!=null){const al=row.kind==='halogen_bond'?'∠C–X···Y ':row.kind==='water_bridge'?'∠A–Ow–B ':row.kind==='pi_stacking'?(I18N.angle_pi_plane||'∠')+' ':'∠D–H···A ';out.appendChild(el('p',al+Number(row.angle).toFixed(1)+'°','muted'))}
 if(row.donor_side)out.appendChild(el('p',I18N.donor_center_prefix+row.donor_side,'muted'));
 if(row.notes)out.appendChild(el('p',row.notes,'muted'));
 if(Object.keys(row.geometry||{}).length){const d=document.createElement('details');d.appendChild(el('summary',I18N.geometry_details));d.appendChild(el('pre',JSON.stringify(row.geometry,null,2)));out.appendChild(d)}
}
function table(){
 const q=$('query').value.trim().toLowerCase();$('rows').replaceChildren();
 page.rows.filter(r=>activeKinds.has(r.kind)&&(r.a+' '+r.b+' '+(names[r.kind]||r.kind)).toLowerCase().includes(q)).forEach(r=>{
  const tr=document.createElement('tr');tr.dataset.index=r.index;
  tr.appendChild(el('td',r.number));
  tr.appendChild(el('td',r.a+' ↔ '+r.b));
  const tdType=document.createElement('td');
  const dot=el('span',null,'type-dot');dot.style.background=colors[r.kind]||'var(--muted)';
  tdType.appendChild(dot);tdType.appendChild(document.createTextNode((r.status==='candidate'?I18N.candidate_prefix:'')+(names[r.kind]||r.kind)));
  tr.appendChild(tdType);
  tr.appendChild(el('td',Number(r.distance).toFixed(2)));
  tr.onclick=()=>choose(r.index);$('rows').appendChild(tr);
 });
 if(selected!=null)choose(selected);
}
function svg(){return $('diagram').querySelector('svg')}
function zoom(factor){const image=svg();if(!image)return;const b=image.viewBox.baseVal,w=b.width/factor,h=b.height/factor;image.setAttribute('viewBox',[b.x+(b.width-w)/2,b.y+(b.height-h)/2,w,h].join(' '))}
function show(index){
 page=pages[index];selected=null;activeKinds=new Set(Object.keys(names));$('query').value='';
 $('diagram').innerHTML=page.svg;const image=svg();originalBox=image?image.getAttribute('viewBox'):null;
 $('scope').textContent=page.rows.length+' / '+page.total+I18N.count_suffix+I18N.state_sep+page.state+' · v'+page.version;
 const clashText=(page.clashes||[]).length?'\n\n'+I18N.clash_block_title+'\n'+page.clashes.map(c=>c.a+'('+c.a_atom+') ↔ '+c.b+'('+c.b_atom+') : '+c.distance+' Å').join('\n'):'';
 $('parameters').textContent=I18N.plugin_version_prefix+(page.version||'unknown')+'\n'+I18N.rules_version_prefix+(page.rules_version||'unknown')+'\n\n'+JSON.stringify(page.parameters,null,2)+'\n\n'+page.warnings.join('\n\n')+clashText;
 $('evidence').replaceChildren(el('h2',I18N.evidence_title),el('p',I18N.evidence_empty,'muted'));
 if(image)image.querySelectorAll('.contact-hit').forEach(n=>{n.addEventListener('click',()=>choose(Number(n.dataset.index)));n.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();choose(Number(n.dataset.index))}})});
 updateKpis();buildChips();table();
}
$('themeBtn').onclick=()=>{const light=document.body.classList.toggle('light');$('themeBtn').textContent=light?I18N.dark_mode:I18N.light_mode};
$('printBtn').onclick=()=>window.print();
$('dlSvg').onclick=()=>{const image=svg();if(!image)return;const blob=new Blob([image.outerHTML],{type:'image/svg+xml;charset=utf-8'});const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=(page.title||'diagram').replace(/[^\w.-]+/g,'_')+'.svg';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500)};
$('systems').onchange=()=>show(Number($('systems').value));$('query').oninput=table;$('in').onclick=()=>zoom(1.25);$('out').onclick=()=>zoom(.8);$('fit').onclick=()=>{if(svg()&&originalBox)svg().setAttribute('viewBox',originalBox)};
$('diagram').addEventListener('wheel',e=>{if(e.ctrlKey){e.preventDefault();zoom(e.deltaY<0?1.12:1/1.12)}},{passive:false});
$('diagram').addEventListener('pointerdown',e=>{if(e.button!==0||e.target.closest('.contact-hit'))return;const image=svg();if(!image)return;const b=image.viewBox.baseVal;drag={x:e.clientX,y:e.clientY,box:[b.x,b.y,b.width,b.height]};$('diagram').setPointerCapture(e.pointerId)});
$('diagram').addEventListener('pointermove',e=>{if(!drag)return;const r=$('diagram').getBoundingClientRect(),b=drag.box;svg().setAttribute('viewBox',[b[0]-(e.clientX-drag.x)/r.width*b[2],b[1]-(e.clientY-drag.y)/r.height*b[3],b[2],b[3]].join(' '))});
['pointerup','pointercancel'].forEach(event=>$('diagram').addEventListener(event,()=>{drag=null}));
show(0);
</script></body></html>'''
