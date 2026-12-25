# Interaction Inspector

在 PyMOL 中分析蛋白–小分子、多肽或蛋白之间的非共价相互作用，提供原子级二维化学结构图、多构象接触统计工作台、多配体接触对比与中英文双语界面。

**v2.21.0** · [GitHub Release](https://github.com/NumnumnumM/pymol-interaction-inspector/releases/tag/v2.21.0) · [下载安装包 (ZIP)](https://github.com/NumnumnumM/pymol-interaction-inspector/releases/download/v2.21.0/interaction_inspector-2.21.0.zip) · [更新记录](CHANGELOG.md) · [完整使用指南](docs/usage.md) · [MIT License](LICENSE)

<p align="center">
  <a href="docs/images/diagram-b1-2.17.0.png"><img src="docs/images/diagram-b1-2.17.0.png" alt="v2.17.0 原子级二维配体相互作用图（1IEP / Imatinib）" width="860"></a>
</p>

<p align="center">
  <sub>公开结构 <a href="https://www.rcsb.org/structure/1IEP">1IEP</a>（Abl 激酶 / Imatinib <code>STI</code>）在 v2.17.0 原子级二维相互作用图中的实际渲染效果 · 另见<a href="docs/images/diagram-export-2.17.0.png">白底出版级导出图</a></sub>
</p>

## 核心功能

| 模块 | 说明 |
| --- | --- |
| **8 种相互作用与空间冲突** | 检测氢键、疏水接触、盐桥、π–π 堆积、阳离子–π、水桥、**卤键**与**金属配位**，并提示近距空间冲突；严格区分「符合判据」与「候选」证据状态，所有距离与角度阈值均可在设置中调整。 |
| **原子级二维配体／多肽图（界面条带 + 统一排布）** | 小分子采用 Tarjan 环系分解 + 应力主化坐标生成与双层自适应排布（全面支持桥环／笼状／大环与高密大配体）；多肽与抗体采用平面化界面条带 + 诚实 `3D Cα 原始投影` 联动小窗（0 受体克隆、0 穿主脊、实连疏水睫毛）；内置 `总览 L0 / 官能团 L1 / 全化学 L2` 细节切换、图层过滤药丸、悬停聚光降噪、点击残基联动三维，支持自由编辑拖拽与所见即所得 PNG／SVG／PDF 矢量导出。 |
| **多构象接触统计工作台** | 面向多 state／轨迹体系，集成**汇报画板**（接触数量变化、高频排行、出现分布与单接触距离演变）、支持万帧级流畅滚动的**冻结首列虚拟热图**、构象状态筛选表，以及一键将残基出现率（0–100%）投影着色的**三维热点热力图**（自动临时隐藏原受体消除重影，一键复原）。 |
| **统一配体接触对比** | 支持批量载入多配体并与同一受体比对，在 8 类型矩阵总览与双体系差异明细间切换，直接查看原子对距离并在 PyMOL 中三维定位。 |
| **原生侧栏、多结构加速与三维舞台** | 稳定停靠于 PyMOL 侧栏，窄屏紧凑去噪、宽屏自动切换水平主从分栏，全部弹窗自动适配当前屏幕可用区域防底部截断；多结构（10–30+ 复合物）场景下支持 `O(M)` 单遍目标发现、同结构优先／智能范围切换胶囊与全链路原生 Undo 隔离；内置非模态设置面板、可自定义透明度的半透明结合口袋、单条接触三维聚焦、界面埋藏面积（SASA）着色与高清场景导出。 |
| **中英文双语实时切换** | 在顶部 **··· → 语言 / Language** 或设置面板中一键切换 **简体中文 / English** 并自动记忆，同步覆盖主侧栏、全部 13 个子窗口、多构象虚拟表、二维图、SVG 与离线 HTML 报告。 |
| **多体系项目与离线报告** | `.iiproj` 保存多体系结构快照、筛选条件与二维布局；导出单文件离线 HTML 报告，无需 PyMOL 或联网即可缩放、检索并复核每条接触的几何证据。 |

> 接触条数、出现率与界面埋藏面积均依据输入结构与几何判据计算，不等同于结合自由能或亲和力；缺少显式氢时的「候选氢键」在导出与统计中始终保持候选标记。

## 界面实景预览

### 主侧栏与中英文实时切换

<p align="center">
  <a href="docs/images/sidebar-bilingual-2.17.0.png"><img src="docs/images/sidebar-bilingual-2.17.0.png" alt="v2.17.0 主侧栏简体中文与 English 双语实时切换对比（1IEP / Imatinib）" width="840"></a>
</p>

<p align="center">
  <sub>同一分析结果（<code>1IEP</code> / <code>STI</code>）在 PyMOL 侧栏中实时切换 <strong>简体中文</strong>（左）与 <strong>English</strong>（右）的界面对比。</sub>
</p>

### 多构象接触统计与冻结首列虚拟热图

<table>
  <tr>
    <th width="50%">汇报画板与单接触距离演变</th>
    <th width="50%">残基 × 构象虚拟热图（首列冻结）</th>
  </tr>
  <tr>
    <td align="center"><a href="docs/images/ensemble-workbench-2.17.0.png"><img src="docs/images/ensemble-workbench-2.17.0.png" alt="v2.17.0 多构象汇报画板与单接触距离演变面板" width="460"></a></td>
    <td align="center"><a href="docs/images/ensemble-heatmap-2.17.0.png"><img src="docs/images/ensemble-heatmap-2.17.0.png" alt="v2.17.0 残基 × 构象冻结首列虚拟热图" width="460"></a></td>
  </tr>
  <tr>
    <td>集成 KPI 概览、8 类型筛选、数量变化曲线、出现分布、距离演变折线及三维热力图入口，支持 SVG／PDF／300 dpi PNG 导出与一键复制剪贴板。</td>
    <td>按需虚拟渲染海量构象，首列固定显示残基对与类型色条；实色块为符合判据、空心框为候选、斜纹为 NA 构象，支持构象跳转与格宽切换。</td>
  </tr>
</table>

<p><sub>注：上图使用公开 <a href="https://www.rcsb.org/structure/3PTB">3PTB</a>（Trypsin / <code>BEN</code>）生成的 12 个扰动验证位姿展示多构象工作台，并非真实 MD 轨迹。</sub></p>

### 统一配体接触对比与出版级二维出图

<table>
  <tr>
    <th width="50%">配体接触对比（8 类型矩阵 + 详情）</th>
    <th width="50%">二维结构图白底出版级导出</th>
  </tr>
  <tr>
    <td align="center"><a href="docs/images/comparison-2.17.0.png"><img src="docs/images/comparison-2.17.0.png" alt="v2.17.0 配体接触对比窗口（8 类型矩阵与差异统计）" width="460"></a></td>
    <td align="center"><a href="docs/images/diagram-export-2.17.0.png"><img src="docs/images/diagram-export-2.17.0.png" alt="v2.17.0 二维配体相互作用图白底出版级导出（1IEP / Imatinib）" width="460"></a></td>
  </tr>
  <tr>
    <td>对比 <code>3PTB / BEN</code> 晶体位姿与扰动位姿：顶部统计共同与独有位点，左侧 8 类型矩阵清晰区分符合判据与候选接触，右侧直达原子对距离与三维定位。</td>
    <td>由 <code>1IEP / STI</code> 实时导出的白底高清结构图：自动整理无重叠标签、保留化学键拓扑、接触索引表与完整类型图例，可直接用于论文与汇报。</td>
  </tr>
</table>

更多历史与专项图例：[多肽总览](docs/images/peptide-overview.png) · [界面埋藏面积](docs/images/interface-area-2.11.0.png) · [同链区域分析](docs/images/same-chain-region.png) · [配体图进度提示](docs/images/diagram-progress-2.16.2.png)

## 安装

1. 前往 [GitHub Release v2.21.0](https://github.com/NumnumnumM/pymol-interaction-inspector/releases/tag/v2.21.0) 下载 [`interaction_inspector-2.21.0.zip`](https://github.com/NumnumnumM/pymol-interaction-inspector/releases/download/v2.21.0/interaction_inspector-2.21.0.zip)（无需解压）。
2. 在 PyMOL 中打开 `Plugin → Plugin Manager → Install New Plugin`，选择该 ZIP 文件完成安装。
3. 重启 PyMOL，从 `Plugin` 菜单打开 **Interaction Inspector（相互作用分析）**。

> 升级旧版本前建议先返回总览或清除本次临时舞台再保存会话；升级安装完成后重启 PyMOL 即可生效。

## 快速上手

1. **选择目标并分析**：在 PyMOL 载入复合物后，搜索并选择 **受体 A** 与 **配体／第二蛋白 B**，点击 **分析**（同链残基／区域可先在 PyMOL 中选取并点击刷新，默认自动排除自身重叠）。
2. **筛选与三维定位**：通过 8 类型胶囊按钮、残基搜索与证据筛选快速定位关键接触，单击查看几何证据并同步三维聚焦。
3. **二维结构图与导出**：切换至 **配体图** 或点击独立窗口放大浏览／编辑，使用 **出图预览** 导出白底／透明／深色 PNG 或 SVG；底部 **导出** 支持 CSV／JSON 与离线 HTML 报告。
4. **高级分析与语言切换**：底部快捷栏与顶部 **···** 菜单可打开 **配体接触对比**、**多构象接触统计**（含三维热力图）、**界面埋藏面积**、**项目管理** 与 **语言 / Language** 实时切换；**设置** 中可自定义全部几何阈值与半透明结合口袋透明度。

## 文档与开发

[完整使用指南](docs/usage.md) · [更新记录](CHANGELOG.md) · [验证记录](docs/validation.md) · [Releases](https://github.com/NumnumnumM/pymol-interaction-inspector/releases) · [反馈问题](https://github.com/NumnumnumM/pymol-interaction-inspector/issues)

已在 Windows、PyMOL 3.1.8、Qt 5.15.15 及纯标准库 Python 环境下完成全部 997 项自动化单元测试验证（覆盖可选 NumPy 与纯标准库等价对拍、多结构 `UndoMode.Enable` 零卡顿隔离、同结构智能筛选与跨结构对接兼容、12 类复杂化学骨架／实景界面门禁、中英文零截断布局及小屏自动适配校验）。图形界面需要桌面版 PyMOL，二维化学布局、离线报告与多语言切换均无需额外安装 RDKit 或第三方依赖。

```console
python -m unittest discover -s tests
python tools/build_plugin.py
```
