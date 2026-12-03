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
        ET.SubElement(root, "{"+SVG+"}circle", {
            "cx": str(point[0]), "cy": str(point[1]), "r": str(radius),
            "class": "contact-hit", "data-index": str(int(contact["index"])),
            "fill": "transparent", "stroke": "none", "tabindex": "0", "role": "button",
            "aria-label": "接触 "+str(contact.get("number", int(contact["index"])+1))})
    return ET.tostring(root, encoding="unicode")


def _residue(value):
    parts = str(value or "").split("/")
    return (parts[-1]+" · "+(parts[-2] if parts[-2] != "-" else "空链")+"链") if len(parts) >= 2 else str(value or "")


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
    return dict(title=str(title), svg=safe_svg(svg, selected), rows=rows,
                parameters=result.get("parameters", {}), warnings=result.get("warnings", []),
                total=len(result["interactions"]), state=result.get("state", 1),
                version=result.get("plugin_version", ""),
                rules_version=result.get("rules_version") or "unknown",
                snapshot_status=result.get("source_validation", {}).get("status", "unknown"))


def render_report(pages, title="Interaction Inspector · 相互作用分析报告"):
    if not pages:
        raise ProjectError("没有可以导出的分析体系。")
    for page in pages:
        safe_svg(page.get("svg", ""))
    # Never embed raw user text as markup or an executable script boundary.
    data = json.dumps(pages, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    for token, replacement in (("&", "\\u0026"), ("<", "\\u003c"), (">", "\\u003e"),
                               ("\u2028", "\\u2028"), ("\u2029", "\\u2029")):
        data = data.replace(token, replacement)
    return _HTML.replace("__REPORT_TITLE__", escape(title)).replace("__REPORT_DATA__", data)


def write_report(pages, path, title="Interaction Inspector · 相互作用分析报告"):
    return atomic_text(path, render_report(pages, title))


_HTML = r'''<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; base-uri 'none'; object-src 'none'">
<title>__REPORT_TITLE__</title><style>
:root{color-scheme:dark;font-family:"Segoe UI","Microsoft YaHei",sans-serif;background:#333;color:#f1f1f1}
*{box-sizing:border-box}body{max-width:1500px;margin:auto;padding:24px}header{display:flex;align-items:center;justify-content:space-between;gap:20px}h1{font-size:22px;margin:0}p,.muted{color:#c5c5c5;font-size:13px;line-height:1.65}a{color:#8cc8f4}button,select,input{font:inherit;background:#414141;color:inherit;border:1px solid #666;border-radius:2px;padding:8px 12px}button{cursor:pointer}button:hover{background:#505050}select{max-width:100%;width:420px}nav{display:flex;align-items:center;gap:8px;margin:18px 0;flex-wrap:wrap}main{display:grid;grid-template-columns:minmax(0,1.6fr) minmax(310px,1fr);gap:20px}.diagram{background:#333;border:1px solid #555;min-height:500px;height:70vh;overflow:hidden;touch-action:none}.diagram svg{width:100%;height:100%;display:block}.contact-hit{cursor:pointer}.contact-hit.selected{stroke:#fff;stroke-width:3;fill:#ffffff22}.toolbar{display:flex;gap:8px;margin-bottom:10px}.evidence{padding:16px;background:#3d3d3d;border-left:3px solid #78bbed;margin-bottom:14px;min-height:120px}h2{font-size:17px;margin:0 0 10px}.distance{font-size:25px}.table-scroll{max-height:42vh;overflow:auto}table{width:100%;border-collapse:collapse;font-size:13px}th,td{padding:10px 8px;border-bottom:1px solid #555;text-align:left}th{position:sticky;top:0;background:#383838}tr[data-index]{cursor:pointer}tr.selected{background:#294a62}td:last-child{white-space:nowrap;text-align:right}details{margin-top:20px;border-top:1px solid #666;padding-top:12px}summary{cursor:pointer}pre{white-space:pre-wrap;word-break:break-word;font-size:12px;color:#cfcfcf}.search{width:100%;margin-bottom:10px}footer{margin-top:20px;font-size:12px;color:#bbb}@media(max-width:850px){body{padding:14px}main{grid-template-columns:1fr}.diagram{height:60vh;min-height:340px}header{align-items:start;flex-direction:column}.table-scroll{max-height:40vh}}
</style></head><body><header><h1>__REPORT_TITLE__</h1><a href="https://github.com/NumnumnumM/pymol-interaction-inspector" target="_blank" rel="noopener noreferrer">GitHub 主页</a></header>
<p>离线报告 · 点击图中接触编号或表格查看证据。图示表示输入结构与判据下的接触，不代表结合能。二维排布不代表三维距离。</p>
<nav><select id="systems" aria-label="选择体系"></select><span id="scope" class="muted"></span></nav><main><section><div class="toolbar"><button id="fit">查看全图</button><button id="out" aria-label="缩小">−</button><button id="in" aria-label="放大">＋</button><span class="muted">拖动平移 · Ctrl＋滚轮缩放</span></div><div id="diagram" class="diagram"></div></section><section><div id="evidence" class="evidence"><h2>接触证据</h2><p>选择一条接触。</p></div><input id="query" class="search" placeholder="搜索残基或相互作用类型" aria-label="搜索接触"><div class="table-scroll"><table><thead><tr><th>编号</th><th>A ↔ B</th><th>类型</th><th>距离 / Å</th></tr></thead><tbody id="rows"></tbody></table></div><details><summary>分析参数与结构提示</summary><pre id="parameters"></pre></details></section></main><footer>无需安装 PyMOL 或联网即可阅读。保留候选证据状态、原始接触索引和参数；缺少显式氢的候选氢键不会因导出而变为已验证氢键。</footer>
<script id="report-data" type="application/json">__REPORT_DATA__</script><script>
"use strict";
const pages=JSON.parse(document.getElementById('report-data').textContent), $=id=>document.getElementById(id);
const names={hbond:'氢键',hydrophobic:'疏水接触',salt_bridge:'盐桥',pi_stacking:'π–π 堆积',cation_pi:'阳离子–π',water_bridge:'水桥'};
let page=null,selected=null,originalBox=null,drag=null;
const text=(tag,value)=>{const node=document.createElement(tag);node.textContent=value;return node};
pages.forEach((p,i)=>{const option=text('option',p.title);option.value=i;$('systems').appendChild(option)});
function choose(index){selected=index;const row=page.rows.find(r=>r.index===index);if(!row)return;
 document.querySelectorAll('[data-index]').forEach(n=>n.classList.toggle('selected',Number(n.dataset.index)===index));
 const out=$('evidence');out.replaceChildren(text('h2',row.a+' ↔ '+row.b),text('p',(row.status==='candidate'?'候选':'满足规则')+' · '+(names[row.kind]||row.kind)),text('div',row.distance.toFixed(2)+' Å'));
 out.lastChild.className='distance';if(row.angle!=null)out.appendChild(text('p','D–H···A '+Number(row.angle).toFixed(1)+'°'));
 if(row.donor_side)out.appendChild(text('p','供体：目标 '+row.donor_side));if(row.notes)out.appendChild(text('p',row.notes));
 if(Object.keys(row.geometry||{}).length){const d=document.createElement('details');d.appendChild(text('summary','几何明细'));d.appendChild(text('pre',JSON.stringify(row.geometry,null,2)));out.appendChild(d)}
}
function table(){const q=$('query').value.trim().toLowerCase();$('rows').replaceChildren();page.rows.filter(r=>(r.a+' '+r.b+' '+(names[r.kind]||r.kind)).toLowerCase().includes(q)).forEach(r=>{const tr=document.createElement('tr');tr.dataset.index=r.index;[r.number,r.a+' ↔ '+r.b,(r.status==='candidate'?'候选':'')+(names[r.kind]||r.kind),r.distance.toFixed(2)].forEach(v=>tr.appendChild(text('td',v)));tr.onclick=()=>choose(r.index);$('rows').appendChild(tr)});if(selected!=null)choose(selected)}
function svg(){return $('diagram').querySelector('svg')}
function zoom(factor){const image=svg();if(!image)return;const b=image.viewBox.baseVal, w=b.width/factor,h=b.height/factor;image.setAttribute('viewBox',[b.x+(b.width-w)/2,b.y+(b.height-h)/2,w,h].join(' '))}
function show(index){page=pages[index];selected=null;$('query').value='';$('diagram').innerHTML=page.svg;const image=svg();originalBox=image.getAttribute('viewBox');
 $('scope').textContent=page.rows.length+' / '+page.total+' 条 · 构象 '+page.state+' · v'+page.version;
 $('parameters').textContent='插件版本：'+(page.version||'unknown')+'\n测量规则版本：'+(page.rules_version||'unknown')+'\n\n'+JSON.stringify(page.parameters,null,2)+'\n\n'+page.warnings.join('\n\n');
 $('evidence').replaceChildren(text('h2','接触证据'),text('p','选择一条接触。'));
 image.querySelectorAll('.contact-hit').forEach(n=>{n.addEventListener('click',()=>choose(Number(n.dataset.index)));n.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();choose(Number(n.dataset.index))}})});table();}
$('systems').onchange=()=>show(Number($('systems').value));$('query').oninput=table;$('in').onclick=()=>zoom(1.25);$('out').onclick=()=>zoom(.8);$('fit').onclick=()=>{if(svg())svg().setAttribute('viewBox',originalBox)};
$('diagram').addEventListener('wheel',e=>{if(e.ctrlKey){e.preventDefault();zoom(e.deltaY<0?1.12:1/1.12)}},{passive:false});
$('diagram').addEventListener('pointerdown',e=>{if(e.button!==0||e.target.closest('.contact-hit'))return;const b=svg().viewBox.baseVal;drag={x:e.clientX,y:e.clientY,box:[b.x,b.y,b.width,b.height]};$('diagram').setPointerCapture(e.pointerId)});
$('diagram').addEventListener('pointermove',e=>{if(!drag)return;const r=$('diagram').getBoundingClientRect(),b=drag.box;svg().setAttribute('viewBox',[b[0]-(e.clientX-drag.x)/r.width*b[2],b[1]-(e.clientY-drag.y)/r.height*b[3],b[2],b[3]].join(' '))});
['pointerup','pointercancel'].forEach(event=>$('diagram').addEventListener(event,()=>{drag=null}));show(0);
</script></body></html>'''
