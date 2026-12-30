# V42 按单张图的算术均值筛选指定尺寸

新增可选的 `--image-mean-filter` 参数。省略参数时关闭。只给指标名时使用 20%，也可显式指定 `--image-mean-filter tip_to_tip_y_nm=0.20` 或 `--image-mean-filter tip_to_tip_y_nm=20%`。不同指标可重复传参。无新增依赖。

## 筛选位置与范围

`main_v42` 在创建输出前通过 `_v42_mean_filters` 验证指标名和阈值。指标名取自现有统计口径 `V32_METRIC_SPECS`。重复指标、非有限数、比例超出 [0,1] 时退出并提示。显式的 0 表示允许偏差为零。

| 图案 | 公开指标名 | 对象明细的源列 |
| --- | --- | --- |
| trench | `trench_width_nm` | `x_width_nm` |
| trench | `tip_to_tip_y_nm` | `tip_gap_y_nm` |
| slot 最下排 | `slot_x_width_nm` | `x_width_nm` |
| slot 最下排 | `slot_y_length_nm` | `y_height_nm` |
| via | `via_x_width_nm` | `x_width_nm` |
| via | `via_y_height_nm` | `y_height_nm` |

每次单图测量返回后，主流程才调用 `_v42_filter_image_metrics`。原有几何检查、尺寸提示、via 等效直径中位数筛选、补检和自动选型先完成。新筛选不调整轮廓、测量轴、模型评分或补检条件。不同样品、Region 和 before/after 各自计算，不跨图合并。全图测量本身的 300 秒硬时限保持，出表前的均值筛选在测量子进程外完成。

## 一次判定

1. 取单张图该指标的所有有限实测值，包含待判定值本身。以 `M = fsum(values) / n` 计算一次算术均值。有效尺寸为正，空集合或基准非正时跳过。只有一个值时偏差为零。
2. 若 `abs(x - M) / M > t`，将该指标的源列置空。恰好等于阈值时保留。仅在比例比较时留出 `4 × ulp(1.0)` 的浮点舍入余量。该图案的两项指标来自不同的源列，互不影响。
3. 各项全部判断结束后，单图、样品和对比统计重新计算保留值的均值、样本标准差等。新均值只作输出。每个指标独立计数，空集合不产生统计行。图表、CSV、Excel 共享筛后结果。

例如原始间距为 80、80、110、130 nm，原始均值 100 nm。设为 20% 时只剔除 130 nm，最终均值 90 nm。110 nm 始终保留，即使它偏离新均值超过 20%。同一对象的 trench 宽度继续有效。

## 输出与审核

- 原始对象编号和位置保留，确保逐对象空间配对不因某个读数为空而移动。缺失的一侧不计算差值和变化率。两项都被舍弃时 `used_for_statistics=False`，不计入有效对象数。
- `rejected_objects.csv` 的 `image_mean_deviation_exceeded` 每个舍弃值一行，保存对象编号、源列、原值、基准均值、原始个数、偏差比例及阈值。主标注图保留原始读数，在对象中心标出被舍弃的维度，顶部用保留值统计。
- `settings.json` 的 `image_mean_filter` 记录启用状态、实际阈值、筛选轮数和舍弃值总数。单图状态记录原始均值和筛前、筛后计数。具体列名见 `README_V42.txt`。
- 均值对极端测量敏感。少量观测或偏差很大时，可能所有值都被舍弃。不会自动放宽阈值或用零填补。

## 沿用 V41 的 slit 长度规则

V41 的规则继续默认执行。普通内部对比与亮圈定位、正常测量和所有补检路径均适用。

## 四排的实际顺序

行号仍按原图位置自上而下为 1、2、3、4；不按长度重排行号，也不倒置图像来满足先验。Y 长度沿既有测量 Y 轴，由原图轮廓投影跨度乘每张图的 PixelSize 得到，单位 nm。

完整列要求：`L1 < L2 < L3 < L4` 且 `L4 >= 100 nm`。

部分列比较按实际行号排序的可见对象，例如只有第 2、4 排时要求 `L2 < L4` 且 `L4 >= 100 nm`。缺失行没有插值长度；缺最下排不能提升第 3 排来测量。无最下排的辅助列没有 100 nm 检查，也不产生最下排结果。

四排全图实际长度中位数也须从上到下递增，避免不同部分列拼出与四排趋势冲突的图案。只对已经实际观测到的四排行级执行此检查，不补造不存在的中位数。

## 审核位置与处理

- `_v41_slot_length_audit` 检查每列原图细化后的轮廓。所有可见长度必须有限且为正；较低行的实测长度严格大于较高行，同时实际中心必须符合图像上下顺序。最下排单独执行 100 nm 下限。
- 比较只使用 `1e-7 nm` 的浮点运算量级误差，不加入额外尺寸容差、固定增长比例或尺寸补偿。
- `_v41_filter_slot_length_columns` 在计算最终阵列支持前剔除违规整列，记录具体对象与原因；其他正确列可保留。剔除后重新拟合测量轴，并继续审核剩余列直到稳定，保证尺寸与最终轴一致。
- 充分观测的四排行级中位数不递增时，拒绝这组列。完整列/部分列支持门槛随后照常执行；因长度失败被剔除的列不贡献阵列支撑。
- 仅保留完整列的回退发生后，再按实际保留列重新拟合轴并审核长度；不会通过丢弃部分列而绕过新下限。
- 最下排最终 nm 长度同时接受显式 `--slit-length-nm` 和 `--length-tolerance` 检查。宽容差与已知长度提示不能放宽向下递增和 100 nm 固定下限。
- `_v41_exclude_slit_rim_bands` 在已观测到可靠亮圈时，剔除属于同一亮圈的普通候选并重新送入实际内沿。避免最下排孔内长度不足 100 nm 后，相反极性补检把较长的亮边材料条带当作另一个 slit。关联扩展距为 `clip(2×内沿到亮峰距离+3,3,16) px`；内沿仍接受原图和长度审核。
- 输出保持原图实测值，不重排行号、不伸长边缘、不填零、不将预计值或 100 nm 直接作为结果。

## 保留的定位与测量

V40 的亮圈内孔定位、原图法线“内侧上升—亮峰—外侧回落”和内侧 50% 交点继续工作；有效边缘支持至少 85%、连续缺边不超过 8%。传统暗槽/弱槽仍走 V35/V37/V38 融合定位与原图复核。

slit 继续要求四个实际行级。完整四排一列可保留；部分列仍须全图四排实际观测、至少两列且三排有重复支持，每个测量列包含最下排及用户要求的实际行数。只统计最下排，辅助轮廓不等于统计对象。

via 继续使用普通径向、整体轮廓与亮边内沿互补、原图形貌、实际二维阵列及格位去重；trench 继续按原图条体与端点测量。两者不执行 slit 的 100 nm 或向下增长规则。

正常及 L1/L2 无结果时，继承的 V39 L3 原极性多尺度和 L4 相反极性流程仍运行；这些流程调用同一最终 slit 测量入口，因此不绕过 V41 规则。所有尝试及 auto 两模型仍共享单图最多 300 秒硬时限。

## 版本标识和继承字段

- 入口：`sem_before_after_compare_0831_V42.py`、`main_v42`、`V42DetectionOptions`；目录与工作簿名称带 V42。
- `script_version=2026-12-30-V42-IMAGE-MEAN-FILTER`，`source_algorithm=V42_image_mean_filter_on_V41_slit_length_order`。
- settings：`v41_slit_length_rule` 记录下限 100 nm、`minimum_scope=bottom_row_only`、图像行顺序、严格递增和缺失行规则。
- 对象：`v41_slit_length_rule_passed`、`v41_slit_bottom_min_y_length_nm`、`v41_slit_y_lengths_nm_by_row`、`v41_slit_y_length_order`、`v41_slit_minimum_scope`；长度 JSON 仅含实际观测行，绝不为缺失行补值。
- image_status：`measure_v41_slit_length_rule_enabled`、`measure_v41_slit_length_rejected_columns`、`measure_v41_slit_length_floor_rejected_columns`、`measure_v41_slit_length_order_rejected_columns`、`measure_v41_slit_global_length_order_rejected_columns`、`measure_v41_slit_row_median_y_lengths_nm`。
- `measure_v41_slit_rim_band_rejected_count` 记录被可靠内沿替代的亮边材料候选数，原因码为 `slit_candidate_is_bright_rim_band`。
- 剔除原因：`slit_bottom_y_length_below_100nm`、`slit_y_length_invalid`、`slit_y_length_not_increasing`、`slit_column_length_rule_failed`、`slit_row_y_lengths_not_increasing`。
- `slot_column_id_v41` 是长度审核时的候选列编号；最终 `slot_column_id_v23` / object_id 继续表示实际保留阵列的列号。
- 原 `v40_*` 亮边与 `v39_*` 零结果审计字段保留实际来源。亮边测量继续带 `BRIGHT_RIM_REVIEW`。

single / compare、数字样品目录与自然排序、Region 从 2 开始、六项 nm 指标、对象加权统计和均值 ± 样本 SD 继续保留。缺失结果不填零，n=1 标准差为空。

## 验证与限制

专项测试见 `tests/test_v42_mean_filter.py` 和 `tests/test_v42_workflows.py`。前者含合成图真实 CLI 测量和筛选，后者在关闭新功能时验证两种模式、六项尺寸、自动选型和超时。已有 V41 测试保留。

验证结果见 `md/2026-12-30_V42_image-mean-filter.md`。合成数据不能证明真实样品的误检率、漏检率和阈值适用性。建议先复核原值和基准均值再决定阈值。
