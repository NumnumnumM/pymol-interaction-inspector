# Interaction Inspector

在 PyMOL 中分析蛋白–小分子、多肽或蛋白之间的相互作用，结合二维化学结构与三维定位查看接触细节。

**v2.17.0** · [下载安装包](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.17.0.zip) · [完整使用指南](docs/usage.md) · [MIT License](LICENSE)

## 界面预览

<p align="center">
  <a href="docs/images/ensemble-report-2.16.0.png"><img src="docs/images/ensemble-report-2.16.0.png" alt="多构象汇报画板：接触数量变化、出现率排行和接触分布" width="820"></a>
</p>

选择受体 A 和配体／第二蛋白 B，即可分析氢键、疏水接触、盐桥、π–π 堆积、阳离子–π、水桥、卤键与金属配位（含空间冲突提示）。支持同链区域自动排除、接触筛选、单条详情、三维定位及中英文界面实时切换。

图示为公开 3PTB 生成的 4 个验证位姿，并非 MD 轨迹。二维出图另见[化学结构导出预览](docs/images/diagram-export-2.12.0.png)。

配体图生成时显示进度条、当前阶段和已用时间，主界面与独立窗口同步；[进度提示示例](docs/images/diagram-progress-2.16.2.png) · [验证记录](docs/validation-2.16.2.md)。

## 主要功能

| 功能 | 用法与结果 |
| --- | --- |
| 二维出图预览 | 独立设置白底／透明／当前背景、尺寸、DPI、字号与线宽，预览后保存 PNG／SVG，侧栏主题保持不变。 |
| 浏览与编辑模式 | 配体图中直接切换模式；编辑时显示局部整理、撤销／重做与锁定工具。Ctrl＋点击多选残基，只整理所选未锁定结构。 |
| 配体接触对比 | 共用体系选择与受体对应，在六类型矩阵和双体系差异明细之间切换；保留原始证据、条数、距离及 CSV／JSON。 |
| 稳定筛选与后台排布 | 筛选时保持完整总览的位置，淡化未命中结构；需要时按当前筛选紧凑重排。 |
| 项目与离线报告 | `.iiproj` 保存多体系、结构快照、筛选和布局；HTML 可离线缩放、搜索并查看接触证据。 |
| 多构象汇报画板 | 在同一体系的已载入轨迹中统计接触出现比例，绘制数量变化、出现率排行和接触分布；可设置时间轴，导出 SVG／PDF／300 dpi PNG，保留完整数据与按需热图。 |
| 界面埋藏面积 | 计算重原子 SASA 与每残基埋藏面积，并在独立结构副本上着色。 |
| 中英文双语界面 | 顶部 **··· → 语言 / Language** 或设置面板支持简体中文与 English 实时切换，覆盖全部窗口、多构象表、二维图与离线报告。 |
| 结合口袋与三维热点 | 支持半透明结合口袋透明度自定义，以及多构象接触出现率三维热点热力图一键投影与复原。 |

项目操作与配体接触对比、多构象接触统计、界面面积工具位于顶部 **···** 菜单；详细步骤见[使用指南](docs/usage.md)。接触数、出现率和埋藏面积均不等同于结合能或亲和力。

## 结构图示

<table>
  <tr>
    <th width="50%">编辑与局部整理</th>
    <th width="50%">配体接触对比</th>
  </tr>
  <tr>
    <td align="center"><a href="docs/images/editing-2.12.0.png"><img src="docs/images/editing-2.12.0.png" alt="浏览／编辑切换、多个残基选择与局部整理工具" width="450"></a></td>
    <td align="center"><a href="docs/images/fingerprint-2.12.4.png"><img src="docs/images/fingerprint-2.12.4.png" alt="同受体多个体系的接触类型、候选证据与原始记录" width="450"></a></td>
  </tr>
  <tr>
    <td>公开 3PTB／BEN，v2.12.0 实际窗口。</td>
    <td>公开 3PTB／BEN 的两个生成位姿，v2.12.4 统一对比窗口；并非两种实验配体。</td>
  </tr>
</table>

**图例**：橙色标题为受体 A，蓝色标题为配体／选取区域 B；接触线按类型着色，长虚线表示符合判据，点线表示候选；编号对应类型与距离索引。点击图片可查看原图。

示例结构：[3PTB](https://www.rcsb.org/structure/3PTB)、[1EVE](https://www.rcsb.org/structure/1EVE)、[4HHB](https://www.rcsb.org/structure/4HHB)。更多图例：[多肽总览](docs/images/peptide-overview.png) · [界面面积](docs/images/interface-area-2.11.0.png) · [小分子](docs/images/small-molecule.png) · [单条详情](docs/images/contact-detail.png) · [同链区域](docs/images/same-chain-region.png)（历史版本实图，版本见文件名与说明）。

## 安装

1. 下载 [interaction_inspector-2.17.0.zip](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.17.0.zip)，无需解压。
2. 在 PyMOL 中选择 `Plugin → Plugin Manager → Install New Plugin`，安装该 ZIP。
3. 重启 PyMOL，从插件菜单打开 **Interaction Inspector（相互作用分析）**。

升级前先返回总览或清除本次分析，再保存会话；升级后重启并重新分析。

## 快速使用

1. 载入复合物，在下拉框搜索并选择 **受体 A** 与 **配体／第二蛋白 B**，确认两侧就绪后点击 **分析**。
2. 在接触列表中筛选和定位；切换 **配体图**，点击编号查看单条结构详情；点击 **返回全部接触** 回到总览。
3. 点击 **独立窗口** 放大阅读，通过 **导出** 保存结果与图片；顶部 **体系** 下拉框切换复合物，**··· → 项目** 保存项目或离线报告。

同链残基／区域可先在 PyMOL 标记，点击 **刷新选区** 后在 B 的下拉框选择；默认开启自动排除。需要整对象、整链或手动表达式时，打开 **高级选择**。结果依赖输入结构与阈值；“候选氢键”表示证据尚不完整，接触数不代表结合亲和力。

## 文档与开发

[完整使用指南](docs/usage.md) · [更新记录](CHANGELOG.md) · [验证记录](docs/validation.md) · [反馈问题](https://github.com/NumnumnumM/pymol-interaction-inspector/issues)

已在 Windows、PyMOL 3.1.8、Qt 5.15.15 环境验证。图形界面需要带 Qt 的桌面版 PyMOL，二维布局无需额外安装 RDKit。

```console
python -m unittest discover -s tests
python tools/build_plugin.py
```
