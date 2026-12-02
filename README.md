# Interaction Inspector

在 PyMOL 中分析蛋白–小分子、多肽或蛋白之间的相互作用，结合二维化学结构与三维定位查看接触细节。

**v2.10.1** · [下载安装包](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.10.1.zip) · [完整使用指南](docs/usage.md) · [MIT License](LICENSE)

## 界面预览

<p align="center">
  <a href="docs/images/interface.png"><img src="docs/images/interface.png" alt="v2.10.1 实际界面：同链区域自动排除与接触分析" width="520"></a>
</p>

选择受体 A 和配体／第二蛋白 B，即可分析；下拉框支持搜索并合并相同目标，默认只显示清晰的结构候选。

## 核心功能

- **六类相互作用**：氢键、疏水接触、盐桥、π–π 堆积、阳离子–π、水桥；支持类型筛选与残基搜索。
- **二维与三维联动**：小分子、接触残基均显示化学结构；多肽／蛋白配体沿主链轮廓展开当前筛选的接触，支持单条详情及独立窗口缩放；内圈名称朝内、外围名称朝外，接触线优先直连，编号沿线避让。
- **同链区域分析**：受体选整条蛋白链，B 选已标记的残基／区域，自动排除受体中对应的完整残基，无需手选剩余部分；所有配体图用橙／蓝色标题区分受体 A 与配体／选取区域 B。
- **多体系与导出**：切换复合物并保留各自视角、筛选和选中接触；导出 CSV／JSON、二维 PNG／SVG 和三维 PNG。

## 结构图示

<table>
  <tr>
    <th width="50%">小分子配体与受体残基</th>
    <th width="50%">多肽／蛋白配体总览</th>
  </tr>
  <tr>
    <td align="center"><a href="docs/images/small-molecule.png"><img src="docs/images/small-molecule.png" alt="小分子及周围受体残基的二维化学结构与相互作用" width="450"></a></td>
    <td align="center"><a href="docs/images/peptide-overview.png"><img src="docs/images/peptide-overview.png" alt="多肽或蛋白配体的主链轮廓周围展示残基结构与接触" width="450"></a></td>
  </tr>
  <tr>
    <td>完整配体居中，周围展示接触残基结构。</td>
    <td>围绕主链轮廓排布结构；此例显示非水桥接触。</td>
  </tr>
</table>

**图例**：颜色区分相互作用类型；长虚线表示符合判据，点线表示候选；编号对应类型与距离索引。点击图片可查看原图。

示例结构：[3PTB](https://www.rcsb.org/structure/3PTB)、[1EVE](https://www.rcsb.org/structure/1EVE)、[4HHB](https://www.rcsb.org/structure/4HHB)，图片均由 v2.10.1 实际生成；主界面展示 3PTB 的 ASP 189 同链区域分析。

## 安装

1. 下载 [interaction_inspector-2.10.1.zip](https://github.com/NumnumnumM/pymol-interaction-inspector/raw/refs/heads/main/dist/interaction_inspector-2.10.1.zip)，无需解压。
2. 在 PyMOL 中选择 `Plugin → Plugin Manager → Install New Plugin`，安装该 ZIP。
3. 重启 PyMOL，从插件菜单打开 **Interaction Inspector（相互作用分析）**。

升级前先返回总览或清除本次分析，再保存会话；升级后重启并重新分析。

## 快速使用

1. 载入复合物，在下拉框搜索并选择 **受体 A** 与 **配体／第二蛋白 B**，确认两侧就绪后点击 **分析**。
2. 在接触列表中筛选和定位；切换 **配体图**，点击编号查看单条结构详情；点击 **返回全部接触** 回到总览。
3. 点击 **独立窗口** 放大阅读，或通过 **导出** 保存结果与图片；切换复合物使用顶部的 **体系** 下拉框。

同链残基／区域可先在 PyMOL 标记，点击 **刷新选区** 后在 B 的下拉框选择；默认开启自动排除。需要整对象、整链或手动表达式时，打开 **高级选择**。结果依赖输入结构与阈值；“候选氢键”表示证据尚不完整，接触数不代表结合亲和力。

## 文档与开发

[完整使用指南](docs/usage.md) · [更新记录](CHANGELOG.md) · [v2.10.1 验证记录](docs/validation-2.10.1.md) · [反馈问题](https://github.com/NumnumnumM/pymol-interaction-inspector/issues)

已在 Windows、PyMOL 3.1.8、Qt 5.15.15 环境验证。图形界面需要带 Qt 的桌面版 PyMOL，二维布局无需额外安装 RDKit。

```console
python -m unittest discover -s tests
python tools/build_plugin.py
```
