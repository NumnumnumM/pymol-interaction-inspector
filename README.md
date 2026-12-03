# Interaction Inspector

在 PyMOL 中分析蛋白–小分子、多肽或蛋白之间的相互作用，结合二维化学结构与三维定位查看接触细节。

**v2.11.3** · [下载安装包](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.11.3.zip) · [完整使用指南](docs/usage.md) · [MIT License](LICENSE)

## 界面预览

<p align="center">
  <a href="docs/images/free-edit-2.11.2.png"><img src="docs/images/free-edit-2.11.2.png" alt="v2.11.2 实际配体图编辑：可见画布边界、自由摆放与重叠提示" width="520"></a>
</p>

选择受体 A 和配体／第二蛋白 B，即可分析氢键、疏水接触、盐桥、π–π 堆积、阳离子–π 和水桥。支持同链区域自动排除、接触筛选、单条详情与三维定位。

## 主要功能

| 功能 | 用法与结果 |
| --- | --- |
| 手动编辑二维图 | **布局 → 编辑残基位置**，自由拖动结构与名称，连线与编号实时跟随；重叠仅提示，编辑时显示画布边界；支持锁定、撤销／重做、恢复自动排布。 |
| 稳定筛选与后台排布 | 筛选时保持完整总览的位置，淡化未命中结构；需要时按当前筛选紧凑重排。 |
| 跨复合物对比 | 比较同受体的不同配体，支持分别载入的复合物；核对残基对应后查看共有、新增、丢失与不可比较接触。 |
| 项目与离线报告 | `.iiproj` 保存多体系、结构快照、筛选和布局；HTML 可离线缩放、搜索并查看接触证据。 |
| 多构象出现率 | 统计已载入 PyMOL states 的接触出现率、距离统计及残基 × 构象热图。 |
| 界面埋藏面积 | 计算重原子 SASA 与每残基埋藏面积，并在独立结构副本上着色。 |

项目操作与同受体配体对比、多构象、界面面积工具位于顶部 **···** 菜单；详细步骤见[使用指南](docs/usage.md)。接触数、出现率和埋藏面积均不等同于结合能或亲和力。

## 结构图示

<table>
  <tr>
    <th width="50%">多肽／蛋白配体总览</th>
    <th width="50%">界面埋藏面积</th>
  </tr>
  <tr>
    <td align="center"><a href="docs/images/peptide-overview.png"><img src="docs/images/peptide-overview.png" alt="多肽或蛋白配体的主链轮廓周围展示残基结构与接触" width="450"></a></td>
    <td align="center"><a href="docs/images/interface-area-2.11.0.png"><img src="docs/images/interface-area-2.11.0.png" alt="v2.11.0：3PTB 与 BEN 的每残基 SASA 和界面埋藏面积" width="450"></a></td>
  </tr>
  <tr>
    <td>公开 4HHB 的非水桥接触，v2.10.1 实际图。</td>
    <td>公开 3PTB／BEN，v2.11.0 实际界面。</td>
  </tr>
</table>

**图例**：橙色标题为受体 A，蓝色标题为配体／选取区域 B；接触线按类型着色，长虚线表示符合判据，点线表示候选；编号对应类型与距离索引。点击图片可查看原图。

示例结构：[3PTB](https://www.rcsb.org/structure/3PTB)、[1EVE](https://www.rcsb.org/structure/1EVE)、[4HHB](https://www.rcsb.org/structure/4HHB)。更多图例：[小分子](docs/images/small-molecule.png) · [单条详情](docs/images/contact-detail.png) · [同链区域](docs/images/same-chain-region.png)（均为 v2.10.1 实际图）。

## 安装

1. 下载 [interaction_inspector-2.11.3.zip](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.11.3.zip)，无需解压。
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
