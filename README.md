# Interaction Inspector

用于 PyMOL 的双目标非共价相互作用分析插件，提供中文界面、残基对列表、几何证据、交互式三维定位与 CSV / JSON 导出。适用于蛋白–配体及蛋白–蛋白接触检查。

当前版本：**2.5.2**。本仓库沿用 **v2.5.0 分支**，包含 v2.5.1 的接触详情简化和 v2.5.2 的标注同步更新；不包含后续分支的口袋表面功能。

## 安装与升级

1. 下载 [interaction_inspector-2.5.2.zip](dist/interaction_inspector-2.5.2.zip)，无需解压。
2. 在 PyMOL 中打开 `Plugin → Plugin Manager → Install New Plugin`，选择该 ZIP。
3. 重启 PyMOL，从插件菜单打开 `Interaction Inspector（相互作用分析）`。

升级前请先在插件中**返回总览或清除本次分析 → 保存会话 → 重启 PyMOL → 重新分析**。这样会先恢复详情视图临时修改的显示样式，再保存会话。

已在 Windows、PyMOL 3.1.8 和 Qt 5.15.15 环境验证。图形界面需要带 Qt 的桌面版 PyMOL；使用 PyMOL 自带的 Python 环境即可，无需另外安装网络服务或分析后端。

安装包 SHA-256：

```text
30e4ffc6683eb24a966a47baa776e77b59cc0b4c8c66f3c2276019a1cd0c2320
```

## 使用

1. 在 PyMOL 中载入结构，打开插件。
2. 为目标 A、B 选择对象、链或输入 PyMOL 选区表达式。两侧应为互不重叠的选区，例如 `model complex and chain A` 与 `model complex and resn UNL`。
3. 点击“分析”。在设置中可调整距离、角度、占有率策略及标注方式。
4. 按类型筛选或搜索残基，展开残基对查看具体接触、原子和几何证据。
5. 点击残基对或单条接触定位三维视图；再次点击同一项或使用“返回总览”可恢复原视角。
6. 通过“导出”选择全部结果或当前筛选结果。导出文件默认以输入对象名称命名。

### 相互作用类型

| 类型 | 主要判断依据 | 默认阈值 |
| --- | --- | --- |
| 氢键 | 供受体类型、供受体距离；有显式氢时检查 D–H···A 角度 | 距离 ≤ 3.5 Å，角度 ≥ 130° |
| 疏水接触 | 非极性原子之间的最近接触 | 距离 ≤ 4.0 Å |
| 盐桥 | 带电基团中心间距离，同时保留最近原子距离 | 中心间距 ≤ 5.5 Å |
| π–π 堆积 | 芳香环中心、平面夹角与横向偏移 | 中心间距 ≤ 5.5 Å；另检查取向与偏移 |
| 阳离子–π | 阳离子中心与芳香环的位置关系 | 距离 ≤ 6.0 Å，横向偏移 ≤ 2.0 Å |
| 水桥 | 连接两目标的单个桥水及两段氢键几何 | 每段 ≤ 3.5 Å，桥水夹角 75°–140° |

界面提供每条结果的测量值和证据状态；完整参数以导出 JSON 或详细 CSV 为准。

### 三维展示

- 总览使用类型配色的虚线显示接触，可调整线半径与标注密度。
- 接触详情只添加当前相互作用两端的完整残基或完整配体 sticks，不添加周围灰色邻居 sticks。用户自行开启的原生表示仍由用户控制。
- 原子名称贴近原子，距离显示在相互作用虚线附近；拥挤时减少次要文字。水桥保留必要的桥水与两段连线。
- v2.5.2 缓存字形，并在 PyMOL 视角更新后的绘制阶段同步标注，改善旋转、平移、缩放时文字延迟跟随的问题。返回总览或关闭详情会释放同步回调。

### 导出

- **简洁 CSV（默认）**：残基写作 `ALA 96`、`UNL 1`，原子写作 `CB`、`C24`；链单独列出。按实际存在的相互作用类型增加所需几何列，避免在每个单元格重复对象路径。
- **详细 CSV**：保留完整身份、参数及分析细节，适合追溯。
- **JSON**：保留完整结果、原子身份、几何、参数、证据状态与来源校验信息。
- 水桥导出包含桥水身份、两段距离及证据，不会简化掉解释水桥所需的信息。

### 命令行

插件加载后，也可在 PyMOL 命令行中使用：

```pml
inter_analyze (model complex and chain A), (model complex and resn UNL), name=ia_result
inter_export contacts.csv, name=ia_result
inter_export contacts.json, name=ia_result
inter_export contacts_detailed.csv, name=ia_result, csv_mode=detailed
```

`inter_analyze` 可指定 `state`、距离和角度阈值、`occupancy_policy`、`water_selection`、`line_width`、`label_mode` 等。`line_width` 表示虚线半径，单位 Å；`label_mode` 可选 `auto`、`all` 或 `focus`。

## 输入与结果解释

**占有率和替代构象。** 占有率描述某原子位置在结构模型中的占据程度；它不是原子的置信度评分。插件按同一原子身份处理替代构象，避免重复计数。`auto` 为默认策略：在整个来源范围均为零占有率时，允许将其视为未填写并给出提示；混合存在正常占有率时仍过滤零值。`strict` 始终排除零占有率，负值和不可用构象也被排除。请根据结构来源选择策略，无需直接改写原始结构中的占有率。

**化学信息。** 非标准残基和配体的氢键识别依赖输入原子类型、键连接和氢原子；盐桥依赖标准残基规则或显式形式电荷。未读取到非零形式电荷并不代表配体在溶液中电中性。请核对配体质子化状态、键级和结构质量。

**证据边界。** 插件提供基于当前构象和阈值的几何分析。缺少氢原子或必要化学信息时，结果可能标记为“候选”；距离接近不等于已确认的氢键、结合贡献或实验事实。插件不会自动完成加氢、质子化、键级修复或能量计算。水桥需有输入水分子，多构象分析以所选 state 为准。

## 开发与验证

仓库只包含插件源码、安装包和维护所需文档、测试，不附带用户结构或会话数据。

```text
interaction_inspector/   27 个插件 Python 模块
dist/                    可直接安装的 ZIP
tools/build_plugin.py    使用标准库构建安装包
tests/                   合成数据回归测试
docs/validation.md       验证范围与限制
```

从仓库根目录执行（`python` 使用可用的 Python 3）：

```console
python -m unittest discover -s tests
python tools/build_plugin.py
```

构建脚本从 `interaction_inspector/__init__.py` 的 `__version__` 读取版本，生成 `dist/interaction_inspector-<版本>.zip`；只打包插件顶层 Python 模块，不会加入缓存、输入结构或测试文件。可用 `--output-dir` 指定其他输出目录。

变更见 [CHANGELOG.md](CHANGELOG.md)，验证说明见 [docs/validation.md](docs/validation.md)。
