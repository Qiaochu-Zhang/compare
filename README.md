# SEM 样品分析与 before/after 对比

当前版本 [V42](SEM_0830_0831_compare_V42_bundle/README_V42.txt) 支持**按单张图的平均值筛选指定指标，默认关闭，只筛一次**。保留 V41 的 slit 长度规则和两种运行模式。

下载 [V42 完整压缩包](SEM_0830_0831_compare_V42_bundle.zip)。解压进入同名目录，安装依赖：

```bash
python -m pip install -r requirements.txt
```

## V42 按图筛选指定指标

要舍弃与本图平均间距相差超过 20% 的 tip-to-tip 测量值，可运行

```bash
python sem_before_after_compare_0831_V42.py --input "D:/SEM/samples" --output "D:/SEM/gap_V42" --image-mean-filter tip_to_tip_y_nm=20%
```

不传 `--image-mean-filter` 就关闭。只写 `--image-mean-filter tip_to_tip_y_nm` 时阈值为 20%。可写百分数（0% 到 100%）或比例（0 到 1），例如 `0.20`。多个指标分别设置，例如 `--image-mean-filter tip_to_tip_y_nm=0.20 --image-mean-filter slot_y_length_nm=0.15`。同一指标只指定一次。

| 结构 | 宽度 | 间距、长度或高度 |
| --- | --- | --- |
| trench | `trench_width_nm` | `tip_to_tip_y_nm` |
| slit 最下排 | `slot_x_width_nm` | `slot_y_length_nm` |
| via | `via_x_width_nm` | `via_y_height_nm` |

- 每张图、每个指定指标各算一次初始算术均值，包含待判断值本身。before、after 分开算。**严格超过才舍弃，等于阈值保留**。
- 例如间距为 80、80、110、130 nm，初始均值 100 nm。阈值为 20% 时仅舍弃 130 nm。新的均值 90 nm 用于汇总和作图，110 nm 继续保留。
- 仅剔除该指标，其他有效值照常统计。同一对象的宽度和间距可以有不同的有效样本数。被剔除的读数及对应差值在结果表中留空，`rejected_objects.csv` 记录原值、图内原始均值、偏差和阈值。
- 该筛选在测量、补检和自动选型完成后执行。仅有一个有效值时保留。若一项全部被剔除，该项不出统计值。

## 沿用 V41 的 slit 长度规则

- 四排按原图从上到下编号，实际 Y 长度须满足 **L1 < L2 < L3 < L4**；**仅最下排 L4 ≥100 nm**，上三排可以短于 100 nm。
- 长度来自原图轮廓，按每张图自己的 PixelSize 换算为 nm；100 nm 不是 100 像素。尺寸提示、长度容差和所有补检均不能放宽该规则。
- 违规整列不贡献阵列支撑、不参与统计；其他正确列可以保留。部分列只比较实际可见行，缺失行不补造，缺最下排不提升第三排。
- 继续用 V40 的亮圈内沿识别弱对比 slit；已确认孔内不足 100 nm 时，不把外面的亮边条带当成另一条较长 slit。
- 默认自动执行，无新增命令参数或依赖。结果、settings 和剔除记录保存长度审核及原因；统计仍只使用最下排。

例如四排实测长度为 42/62/86/110 nm 时符合规则；从上到下变短、相等或最下排只有 98 nm 时拒测。实现和限制见 [V42 算法说明](SEM_0830_0831_compare_V42_bundle/ALGORITHM_V42.md)。via / trench 的算法沿用 V40。

## 单文件夹模式

只提供样品根目录，其下每个纯数字子目录代表一个样品：

```text
samples/
  001/
    image_1.tif + image_1.txt   # Region 2 trench
    image_2.tif + image_2.txt   # Region 2 slot/slit
    image_3.tif + image_3.txt   # Region 2 via
    image_4.tif + image_4.txt   # Region 3 trench，继续同样顺序
  002/
    image_1.tif + image_1.txt
    image_2.tif + image_2.txt
    image_3.tif + image_3.txt
```

```bash
python sem_before_after_compare_0831_V42.py --input "D:/SEM/samples" --output "D:/SEM/single_V42"
```

`--input` 自动选择单文件夹模式，也可显式加 `--mode single`。各样品图片数可以不同；编号保留前导零，按数值排序。

图片仍按文件名自然排序，每三张依次分配 **trench、slot、via**，Region 从 2 开始；类型由排序位置决定。尾部可以不满三张，中间缺图会导致后续类型错位。支持 TIF/TIFF/PNG/JPG/JPEG，每张图片须有同名 TXT，包含 `PixelSize=正数`，单位 nm/pixel。只扫描直接数字子目录内的图片。

统计作图继续使用六项尺寸指标、nm 单位、均值柱和样本标准差误差棒；slot 只统计边缘有效的完整列最下排，或满足阵列支持要求的部分列最下排。生成单样品各区域图、全部样品区域总览图、合并区域后的样品汇总图。汇总按有效对象计算，n=1 的标准差为空，无有效值不填 0。

主要结果：`SEM_0830_0831_single_V42_results.xlsx`、`sample_metric_summary.csv`、单图统计与对象明细、`annotated/`、`plots/`。单文件夹模式不输出前后配对和差值文件。

## before/after 对比（保留）

```bash
python sem_before_after_compare_0831_V42.py --before "D:/SEM/before" --after "D:/SEM/after" --output "D:/SEM/compare_V42"
```

可显式加 `--mode compare`。从 after 发现数字目录，与 before 完全同名目录匹配；对应目录图片数量须相等，按自然排序配对，文件名和格式可以不同。输出 `SEM_0830_0831_before_after_V42_results.xlsx`，保留图片级、总体及逐对象配对结果与差值图。

两种模式的参数不能混用。输出目录必须是新的或空的，重跑请换一个目录名，避免混入旧结果。未指定输出时，single 默认使用输入根目录同级的 `SEM_0830_0831_single_V42`，compare 使用 after 同级的 `SEM_0830_0831_compare_V42`。

## 共同参数

| 参数 | 含义 | 默认值 |
| --- | --- | --- |
| `--image-mean-filter` | 按同图算术均值单次筛选指定指标，可重复指定不同指标 | 关闭 |
| `--via-pattern` | `via60` / `via40` / `auto`，实际尺寸来自原图 | `via60` |
| `--via-min-circularity` | 可选圆形度下限；显式提高可能排除椭圆 | `0`（关闭） |
| `--via-max-size-deviation` | 可选同图等效直径偏差；非零时至少 3 个孔才执行 | `0`（关闭） |
| `--slit-min-column-rows` | 每个测量列的实际支持行数，须包含最下排；可选 2–4 | `2` |
| `--via-diameter-nm` | 预计 via 直径 | 不指定 |
| `--slit-width-nm` | 预计 slit 宽度，别名 `--slot-width-nm` | 不指定 |
| `--slit-length-nm` | 预计最下排 slit 长度，别名 `--slot-length-nm` | 不指定 |
| `--trench-width-nm` | 预计 trench 宽度 | 不指定 |
| `--trench-gap-nm` | 预计上下 trench 端点间隙 | 不指定 |
| `--width-tolerance` | via 直径及 slit/trench 宽度相对容差 | `0.50`（±50%） |
| `--length-tolerance` | slit 长度及 trench 间隙容差，别名 `--gap-tolerance` | `1.00`（±100%） |
| `--size-tolerance` | 旧版统一容差，独立宽度/长度参数优先 | 不指定 |
| `--image-timeout-seconds` | 单图硬时限，含补检及 auto 模型尝试 | `300` 秒，范围 `(0,300]` |

只填写已知尺寸，单位 nm，必须为有限正数。尺寸提示的相对容差范围为 `(0,1]`。只有 `--via-max-size-deviation` 的等效直径中位数筛选需要至少 3 个有效孔。所有参数统一应用于本次样品/阶段，并保存到 `settings.json`；剔除原因保存到 `rejected_objects.csv`。auto 在 single 中每张 via 图独立选模型，在 compare 中由 before 选择并用于对应 after。

尺寸提示参与搜索与最终范围检查，测量仍须通过原图边缘验证。每张图按自己的 PixelSize 换算；超时或处理失败会记录并继续，缺失测量不补零。

## 使用说明、验证与历史

安装、目录示例、参数、统计含义和故障处理见 [V42 完整使用说明](SEM_0830_0831_compare_V42_bundle/README_V42.txt)。筛选顺序及审核字段见 [ALGORITHM_V42.md](SEM_0830_0831_compare_V42_bundle/ALGORITHM_V42.md)。修改、回归及 ZIP 校验见 [V42 修改记录](md/2026-12-30_V42_image-mean-filter.md)。

仓库内 396 项回归测试全部通过，其中 V42 专项 27 项，覆盖六项独立筛选、非递归判定、阈值边界、空结果、合成图真实 CLI 测量和两种运行模式。本批真实 SEM 输入及 Windows/macOS 原生运行尚未验证。

```bash
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```

历史 [V41 使用说明](SEM_0830_0831_compare_V41_bundle/README_V41.txt)和 [V41 ZIP](SEM_0830_0831_compare_V41_bundle.zip)、[V40 使用说明](SEM_0830_0831_compare_V40_bundle/README_V40.txt)和 [V40 ZIP](SEM_0830_0831_compare_V40_bundle.zip)、[V39 使用说明](SEM_0830_0831_compare_V39_bundle/README_V39.txt)和 [V39 ZIP](SEM_0830_0831_compare_V39_bundle.zip)、[V38 使用说明](SEM_0830_0831_compare_V38_bundle/README_V38.txt)和 [V38 ZIP](SEM_0830_0831_compare_V38_bundle.zip)、[V37 使用说明](SEM_0830_0831_compare_V37_bundle/README_V37.txt)和 [V37 ZIP](SEM_0830_0831_compare_V37_bundle.zip)、[V36 使用说明](SEM_0830_0831_compare_V36_bundle/README_V36.txt)和 [V36 ZIP](SEM_0830_0831_compare_V36_bundle.zip)、[V35 使用说明](SEM_0830_0831_compare_V35_bundle/README_V35.txt)和 [V35 ZIP](SEM_0830_0831_compare_V35_bundle.zip)、[V34 使用说明](SEM_0830_0831_compare_V34_bundle/README_V34.txt)和 [V34 ZIP](SEM_0830_0831_compare_V34_bundle.zip)，以及更早版本目录、ZIP 和上传的 V27/Yakun 包均保留。

仓库工作规则见 [AGENTS.md](AGENTS.md)，所有修改记录见 [md/](md/README.md)。
