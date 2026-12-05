"""Standalone, offline HTML reports with native SVG and source-index evidence."""
from html import escape
import json
from math import isfinite
import re
from xml.etree import ElementTree as ET

from .projects import ProjectError, atomic_text

SVG = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")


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
            resources = re.findall(r"url\s*\((.*?)\)", value, flags=re.I | re.S)
            if any(not re.fullmatch(r"#[A-Za-z_][A-Za-z0-9_.:-]*", resource.strip().strip("\"'"))
                   for resource in resources):
                raise ProjectError("结构图包含外部资源。")
    for contact in contacts:
        point = contact.get("label", ())
        if len(point) != 2 or not all(isfinite(float(v)) for v in point):
            continue
        radius = max(16., min(32., float(contact.get("radius", 14))+4.))
        from .i18n import tr
        ET.SubElement(root, "{"+SVG+"}circle", {
            "cx": str(point[0]), "cy": str(point[1]), "r": str(radius),
            "class": "contact-hit", "data-index": str(int(contact["index"])),
            "fill": "transparent", "stroke": "none", "tabindex": "0", "role": "button",
            "aria-label": tr("接触 " + str(contact.get("number", int(contact["index"])+1)))})
    return ET.tostring(root, encoding="unicode")


def _residue(value):
    from .i18n import is_default_language, tr
    parts = str(value or "").split("/")
    if len(parts) < 2:
        return str(value or "")
    chain = parts[-2]
    if is_default_language():
        return parts[-1] + " · " + (chain if chain != "-" else "空链") + "链"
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


def render_report(pages, title="Interaction Inspector · 相互作用分析报告"):
    from .i18n import get_language, is_default_language, tr
    if not pages:
        raise ProjectError(tr("没有可以导出的分析体系。"))
    for page in pages:
        safe_svg(page.get("svg", ""))
    # Never embed raw user text as markup or an executable script boundary.
    data = json.dumps(pages, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    for token, replacement in (("&", "\\u0026"), ("<", "\\u003c"), (">", "\\u003e"),
                               ("\u2028", "\\u2028"), ("\u2029", "\\u2029")):
        data = data.replace(token, replacement)
    html_tpl = _HTML
    if not is_default_language():
        html_tpl = html_tpl.replace('<html lang="zh-CN">', f'<html lang="{get_language().replace("_", "-")}">')
        for zh_s, en_s in (
            ("离线交互报告 · 点击图中接触编号或右侧表格查看几何证据。图示表示输入结构与判据下的接触，不代表结合能；二维排布不代表三维距离。",
             "Offline interactive report · Click any contact on the diagram or table to inspect geometric evidence. 2D layout is not to 3D scale."),
            ("无需安装 PyMOL 或联网即可阅读。保留候选证据状态、原始接触索引和参数；缺少显式氢的候选氢键不会因导出而变为已验证氢键。",
             "Standalone offline report — no PyMOL or internet required. Preserves candidate status, source indices, and analysis parameters."),
            ("选择一条接触查看详细几何参数。", "Select a contact to inspect detailed geometry."),
            ("搜索残基、链或相互作用类型…", "Filter residues, chains, or interaction types…"),
            ("拖动平移 · Ctrl＋滚轮缩放", "Drag to pan · Ctrl+wheel to zoom"),
            ("分析参数与结构提示", "Parameters & Diagnostics"),
            ("满足距离与角度条件", "Distance & angle verified"),
            ("缺显式氢或需复核", "Missing H or needs review"),
            ("白底 / 浅色", "Light Mode"),
            ("深色模式", "Dark Mode"),
            ("打印 / PDF", "Print / PDF"),
            ("GitHub 主页", "GitHub"),
            ("选择体系", "Select System"),
            ("筛选接触总数", "Filtered Contacts"),
            ("符合判据", "Matched"),
            ("候选接触", "Candidate Contacts"),
            ("最近接触距离", "Min Distance"),
            ("查看全图", "Fit View"),
            ("下载 SVG", "Download SVG"),
            ("接触证据", "Contact Evidence"),
            ("搜索接触", "Filter contacts"),
            ("距离 / Å", "Distance (Å)"),
            ("编号", "#"),
            ("类型", "Type"),
            ("缩小", "Zoom out"),
            ("放大", "Zoom in"),
            ("氢键", "H-Bond"),
            ("疏水接触", "Hydrophobic"),
            ("盐桥", "Salt Bridge"),
            ("π–π 堆积", "π–π Stacking"),
            ("阳离子–π", "Cation–π"),
            ("水桥", "Water Bridge"),
            ("卤键", "Halogen Bond"),
            ("金属配位", "Metal Coord."),
            ("全部显示", "Show All"),
            ("原分析共 ", "Original total: "),
            (" 条 · 构象 ", " · State "),
            (" 条'", "'"),
            (" 对空间冲突 (< 1.5 Å)", " steric clash(es) (< 1.5 Å)"),
            ("无异常近距冲突 (< 1.5 Å)", "No steric clashes (< 1.5 Å)"),
            ("含 ", ""),
            ("复制引用", "Copy Citation"),
            ("已复制", "Copied"),
            ("供体 / 中心：目标 ", "Donor / Center: Target "),
            ("几何明细", "Geometry Details"),
            ("空间冲突 (< 1.5 Å):", "Steric Clashes (< 1.5 Å):"),
            ("插件版本：", "Plugin Version: "),
            ("测量规则版本：", "Rules Version: "),
            ("'候选 '", "'Candidate '"),
            ("'候选'", "'Candidate'"),
        ):
            html_tpl = html_tpl.replace(zh_s, en_s)
    return html_tpl.replace("__REPORT_TITLE__", escape(tr(title))).replace("__REPORT_DATA__", data)


def write_report(pages, path, title="Interaction Inspector · 相互作用分析报告"):
    return atomic_text(path, render_report(pages, title))


_HTML = r'''<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; base-uri 'none'; object-src 'none'">
<title>__REPORT_TITLE__</title><style>
:root{
 --bg:#1f2228;--surface:#272b33;--raised:#303540;--border:#3e4552;--divider:#343a46;
 --text:#f1f4f9;--muted:#9aa4b2;--accent:#5eb8ff;--ok:#5eead4;--warn:#f3c16e;--danger:#f87171;
 --selected:#253d56;--radius:8px;color-scheme:dark;
 font-family:"Segoe UI Variable","Segoe UI","Microsoft YaHei UI",sans-serif;
}
body.light{
 --bg:#f5f7fa;--surface:#ffffff;--raised:#eef2f7;--border:#d4dce6;--divider:#e5eaf0;
 --text:#1b1f23;--muted:#57606a;--accent:#0969da;--ok:#0f766e;--warn:#b45309;--danger:#cf222e;
 --selected:#dbeafe;color-scheme:light;
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--text);font-size:13.5px;line-height:1.55}
.wrap{max-width:1520px;margin:auto;padding:20px 24px 28px}
header{display:flex;align-items:center;justify-content:space-between;gap:14px;flex-wrap:wrap;margin-bottom:12px}
.brand{display:flex;align-items:center;gap:10px}
.dot{width:10px;height:10px;border-radius:5px;background:var(--accent);flex:none}
h1{font-size:19px;font-weight:700;margin:0}
.head-actions{display:flex;align-items:center;gap:8px;flex-wrap:wrap}
.subtitle{color:var(--muted);font-size:12.5px;margin:0 0 14px}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
button,select,input{font:inherit;background:var(--surface);color:var(--text);border:1px solid var(--border);border-radius:6px;padding:6px 11px}
button{cursor:pointer;font-size:12.5px;font-weight:500;transition:background .12s,border-color .12s}
button:hover{background:var(--raised);border-color:var(--accent)}
select{max-width:100%;min-width:260px}
nav{display:flex;align-items:center;gap:10px;margin-bottom:14px;flex-wrap:wrap}
.kpis{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:10px;margin-bottom:14px}
.kpi{background:var(--surface);border:1px solid var(--border);border-radius:var(--radius);padding:10px 14px}
.kpi-lbl{font-size:11.5px;color:var(--muted);margin-bottom:3px}
.kpi-val{font-size:20px;font-weight:700;font-variant-numeric:tabular-nums}
.kpi-sub{font-size:11.5px;color:var(--muted);margin-top:2px}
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
.evidence h2{font-size:15.5px;margin:0}
.pill{display:inline-block;padding:1px 7px;border-radius:999px;font-size:11px;font-weight:600;margin-right:6px}
.distance{font-size:24px;font-weight:700;font-variant-numeric:tabular-nums;margin:6px 0 4px}
.muted{color:var(--muted);font-size:12px}
.search{width:100%;margin-bottom:10px;background:var(--bg)}
.table-scroll{max-height:42vh;overflow:auto;border:1px solid var(--divider);border-radius:6px}
table{width:100%;border-collapse:collapse;font-size:12.5px}
th,td{padding:8px 9px;border-bottom:1px solid var(--divider);text-align:left}
th{position:sticky;top:0;background:var(--raised);font-weight:600;color:var(--muted);font-size:11.5px}
tr[data-index]{cursor:pointer}
tr[data-index]:hover{background:var(--raised)}
tr.selected{background:var(--selected)}
td:last-child{white-space:nowrap;text-align:right;font-variant-numeric:tabular-nums}
.type-dot{display:inline-block;width:8px;height:8px;border-radius:4px;margin-right:6px;vertical-align:middle}
details{margin-top:14px;border-top:1px solid var(--divider);padding-top:10px}
summary{cursor:pointer;font-weight:600;color:var(--muted);font-size:12.5px}
pre{white-space:pre-wrap;word-break:break-word;font-size:11.5px;color:var(--muted);background:var(--bg);padding:10px;border-radius:6px;border:1px solid var(--divider)}
footer{margin-top:18px;font-size:12px;color:var(--muted);border-top:1px solid var(--divider);padding-top:12px}
@media(max-width:920px){.wrap{padding:12px}.kpis{grid-template-columns:repeat(2,1fr)}main{grid-template-columns:1fr}.diagram{height:54vh;min-height:320px}}
@media print{body{background:#fff;color:#111}.head-actions,.toolbar,.chips,.search{display:none!important}.card,.kpi{box-shadow:none;break-inside:avoid}.table-scroll{max-height:none;overflow:visible}}
</style></head><body><div class="wrap">
<header><div class="brand"><span class="dot"></span><h1>__REPORT_TITLE__</h1></div>
<div class="head-actions"><button id="themeBtn" type="button">白底 / 浅色</button><button id="printBtn" type="button">打印 / PDF</button><a href="https://github.com/NumnumnumM/pymol-interaction-inspector" target="_blank" rel="noopener noreferrer">GitHub 主页</a></div></header>
<p class="subtitle">离线交互报告 · 点击图中接触编号或右侧表格查看几何证据。图示表示输入结构与判据下的接触，不代表结合能；二维排布不代表三维距离。</p>
<nav><select id="systems" aria-label="选择体系"></select><span id="scope" class="muted"></span></nav>
<section class="kpis" id="kpis">
 <div class="kpi"><div class="kpi-lbl">筛选接触总数</div><div class="kpi-val" id="kpiTotal">—</div><div class="kpi-sub" id="kpiTotalSub"></div></div>
 <div class="kpi"><div class="kpi-lbl">符合判据</div><div class="kpi-val" id="kpiMatched" style="color:var(--ok)">—</div><div class="kpi-sub">满足距离与角度条件</div></div>
 <div class="kpi"><div class="kpi-lbl">候选接触</div><div class="kpi-val" id="kpiCandidate" style="color:var(--warn)">—</div><div class="kpi-sub">缺显式氢或需复核</div></div>
 <div class="kpi"><div class="kpi-lbl">最近接触距离</div><div class="kpi-val" id="kpiMin" style="color:var(--accent)">—</div><div class="kpi-sub" id="kpiClashSub"></div></div>
</section>
<div class="chips" id="chips"></div>
<main>
 <section class="card"><div class="toolbar"><button id="fit" type="button">查看全图</button><button id="out" type="button" aria-label="缩小">−</button><button id="in" type="button" aria-label="放大">＋</button><button id="dlSvg" type="button">下载 SVG</button><span class="muted">拖动平移 · Ctrl＋滚轮缩放</span></div><div id="diagram" class="diagram"></div></section>
 <section class="card"><div id="evidence" class="evidence"><h2>接触证据</h2><p class="muted">选择一条接触查看详细几何参数。</p></div><input id="query" class="search" placeholder="搜索残基、链或相互作用类型…" aria-label="搜索接触"><div class="table-scroll"><table><thead><tr><th>编号</th><th>A ↔ B</th><th>类型</th><th>距离 / Å</th></tr></thead><tbody id="rows"></tbody></table></div><details><summary>分析参数与结构提示</summary><pre id="parameters"></pre></details></section>
</main>
<footer>无需安装 PyMOL 或联网即可阅读。保留候选证据状态、原始接触索引和参数；缺少显式氢的候选氢键不会因导出而变为已验证氢键。</footer>
</div>
<script id="report-data" type="application/json">__REPORT_DATA__</script><script>
"use strict";
const pages=JSON.parse(document.getElementById('report-data').textContent), $=id=>document.getElementById(id);
const names={hbond:'氢键',hydrophobic:'疏水接触',salt_bridge:'盐桥',pi_stacking:'π–π 堆积',cation_pi:'阳离子–π',water_bridge:'水桥',halogen_bond:'卤键',metal_coordination:'金属配位'};
const colors={hbond:'#4dc9db',hydrophobic:'#f0b14b',salt_bridge:'#c596dc',pi_stacking:'#7aaef0',cation_pi:'#eb92ae',water_bridge:'#6cd4b8',halogen_bond:'#f27c5e',metal_coordination:'#a6d65c'};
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
  const rst=el('button','全部显示','chip');rst.type='button';
  rst.onclick=()=>{activeKinds=new Set(Object.keys(names));buildChips();table()};
  wrap.appendChild(rst);
 }
}
function updateKpis(){
 const rows=page.rows||[];
 const matched=rows.filter(r=>r.status!=='candidate').length;
 const cand=rows.length-matched;
 const minD=rows.length?Math.min(...rows.map(r=>Number(r.distance))):null;
 $('kpiTotal').textContent=rows.length+' 条';
 $('kpiTotalSub').textContent='原分析共 '+page.total+' 条 · 构象 '+page.state;
 $('kpiMatched').textContent=matched+' 条';
 $('kpiCandidate').textContent=cand+' 条';
 $('kpiMin').textContent=minD!=null?minD.toFixed(2)+' Å':'—';
 const clashes=(page.clashes||[]).length;
 $('kpiClashSub').textContent=clashes?'含 '+clashes+' 对空间冲突 (< 1.5 Å)':'无异常近距冲突 (< 1.5 Å)';
 if(clashes)$('kpiClashSub').style.color='var(--danger)';else $('kpiClashSub').style.color='';
}
function choose(index){
 selected=index;const row=page.rows.find(r=>r.index===index);if(!row)return;
 document.querySelectorAll('[data-index]').forEach(n=>n.classList.toggle('selected',Number(n.dataset.index)===index));
 const out=$('evidence');out.replaceChildren();
 const head=el('div',null,'ev-head');
 head.appendChild(el('h2',row.a+' ↔ '+row.b));
 const cp=el('button','复制引用');cp.type='button';
 cp.onclick=()=>{const txt=row.a+' ··· '+row.b+' | '+(names[row.kind]||row.kind)+' ('+(row.status==='candidate'?'候选':'符合判据')+') | '+Number(row.distance).toFixed(2)+' Å'+(row.angle!=null?' | '+Number(row.angle).toFixed(1)+'°':'');if(navigator.clipboard)navigator.clipboard.writeText(txt);cp.textContent='已复制';setTimeout(()=>cp.textContent='复制引用',1400)};
 head.appendChild(cp);out.appendChild(head);
 const badges=el('div');badges.style.marginTop='6px';
 const tp=el('span',names[row.kind]||row.kind,'pill');tp.style.border='1px solid '+(colors[row.kind]||'var(--border)');tp.style.color=colors[row.kind]||'var(--text)';
 const st=el('span',row.status==='candidate'?'候选':'符合判据','pill');st.style.border='1px solid '+(row.status==='candidate'?'var(--warn)':'var(--ok)');st.style.color=row.status==='candidate'?'var(--warn)':'var(--ok)';
 badges.appendChild(tp);badges.appendChild(st);out.appendChild(badges);
 out.appendChild(el('div',Number(row.distance).toFixed(2)+' Å','distance'));
 if(row.angle!=null){const al=row.kind==='halogen_bond'?'∠C–X···Y ':'∠D–H···A ';out.appendChild(el('p',al+Number(row.angle).toFixed(1)+'°','muted'))}
 if(row.donor_side)out.appendChild(el('p','供体 / 中心：目标 '+row.donor_side,'muted'));
 if(row.notes)out.appendChild(el('p',row.notes,'muted'));
 if(Object.keys(row.geometry||{}).length){const d=document.createElement('details');d.appendChild(el('summary','几何明细'));d.appendChild(el('pre',JSON.stringify(row.geometry,null,2)));out.appendChild(d)}
}
function table(){
 const q=$('query').value.trim().toLowerCase();$('rows').replaceChildren();
 page.rows.filter(r=>activeKinds.has(r.kind)&&(r.a+' '+r.b+' '+(names[r.kind]||r.kind)).toLowerCase().includes(q)).forEach(r=>{
  const tr=document.createElement('tr');tr.dataset.index=r.index;
  tr.appendChild(el('td',r.number));
  tr.appendChild(el('td',r.a+' ↔ '+r.b));
  const tdType=document.createElement('td');
  const dot=el('span',null,'type-dot');dot.style.background=colors[r.kind]||'var(--muted)';
  tdType.appendChild(dot);tdType.appendChild(document.createTextNode((r.status==='candidate'?'候选 ':'')+(names[r.kind]||r.kind)));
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
 $('scope').textContent=page.rows.length+' / '+page.total+' 条 · 构象 '+page.state+' · v'+page.version;
 const clashText=(page.clashes||[]).length?'\n\n空间冲突 (< 1.5 Å):\n'+page.clashes.map(c=>c.a+'('+c.a_atom+') ↔ '+c.b+'('+c.b_atom+') : '+c.distance+' Å').join('\n'):'';
 $('parameters').textContent='插件版本：'+(page.version||'unknown')+'\n测量规则版本：'+(page.rules_version||'unknown')+'\n\n'+JSON.stringify(page.parameters,null,2)+'\n\n'+page.warnings.join('\n\n')+clashText;
 $('evidence').replaceChildren(el('h2','接触证据'),el('p','选择一条接触查看详细几何参数。','muted'));
 if(image)image.querySelectorAll('.contact-hit').forEach(n=>{n.addEventListener('click',()=>choose(Number(n.dataset.index)));n.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();choose(Number(n.dataset.index))}})});
 updateKpis();buildChips();table();
}
$('themeBtn').onclick=()=>{const light=document.body.classList.toggle('light');$('themeBtn').textContent=light?'深色模式':'白底 / 浅色'};
$('printBtn').onclick=()=>window.print();
$('dlSvg').onclick=()=>{const image=svg();if(!image)return;const blob=new Blob([image.outerHTML],{type:'image/svg+xml;charset=utf-8'});const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=(page.title||'diagram').replace(/[^\w.-]+/g,'_')+'.svg';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500)};
$('systems').onchange=()=>show(Number($('systems').value));$('query').oninput=table;$('in').onclick=()=>zoom(1.25);$('out').onclick=()=>zoom(.8);$('fit').onclick=()=>{if(svg()&&originalBox)svg().setAttribute('viewBox',originalBox)};
$('diagram').addEventListener('wheel',e=>{if(e.ctrlKey){e.preventDefault();zoom(e.deltaY<0?1.12:1/1.12)}},{passive:false});
$('diagram').addEventListener('pointerdown',e=>{if(e.button!==0||e.target.closest('.contact-hit'))return;const image=svg();if(!image)return;const b=image.viewBox.baseVal;drag={x:e.clientX,y:e.clientY,box:[b.x,b.y,b.width,b.height]};$('diagram').setPointerCapture(e.pointerId)});
$('diagram').addEventListener('pointermove',e=>{if(!drag)return;const r=$('diagram').getBoundingClientRect(),b=drag.box;svg().setAttribute('viewBox',[b[0]-(e.clientX-drag.x)/r.width*b[2],b[1]-(e.clientY-drag.y)/r.height*b[3],b[2],b[3]].join(' '))});
['pointerup','pointercancel'].forEach(event=>$('diagram').addEventListener(event,()=>{drag=null}));
show(0);
</script></body></html>'''
