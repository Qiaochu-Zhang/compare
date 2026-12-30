# 2026-12-30 V42 按同图均值单次筛选指定指标

- 状态为已完成，V42 专项、全量回归和 ZIP 校验均通过。
- 基于 V41（`6bf6644`）建立 [V42 源码目录](../SEM_0830_0831_compare_V42_bundle)。保留历史版本及 ZIP。
- 目的为按图、按指标计算一次原始算术平均值，剔除相对偏差严格超过设定值的读数。默认关闭。

## 具体改动

- `sem_before_after_compare_0831_V42.py` 新增 `--image-mean-filter METRIC[=LIMIT]`。单独指定指标时阈值为 20%，可写 `tip_to_tip_y_nm=20%` 或 `tip_to_tip_y_nm=0.20`。六个指标可分别指定，重复项和非法值在创建输出目录前报错。Python 入口为 `main_v42(..., image_mean_filters=['tip_to_tip_y_nm=0.20'])`。
- `_v42_filter_image_metrics` 在每张图的原图测量、补检和自动选型完成后执行。包含待判断值在内的所有有限测量共享该图该项的初始算术均值，严格超限才舍弃。比较只留浮点舍入余量。无递归、无额外最少对象数限制，before 和 after 独立处理。
- 只将被拒的指标源列置空。其他有效尺寸保留，原对象编号和坐标仍用于空间匹配。两维都被拒时标记 `used_for_statistics=False`。汇总、作图、CSV、Excel 和差值共享筛后数值，缺失时不填零。全部读数被筛掉的对比结果也保留空表表头。
- `rejected_objects.csv` 每个超限值记录一行 `image_mean_deviation_exceeded`，包含原值、均值、偏差、阈值及对象位置。单图状态保存初始均值、筛前筛后计数，`settings.json` 保存 `image_mean_filter`。有舍弃时更新主标注图的均值和样本数，橙色减号标出被舍弃的维度，原始测量读数可复核。
- 更新 V42 运行入口、选项类、版本标识、工作簿及默认输出路径，保留 V41 的 slit 审核函数和兼容字段。发布文件还包括 `README_V42.txt`、`ALGORITHM_V42.md` 和与 V41 逐字节一致的 `requirements.txt`。根目录 README 和 md 索引同步更新。
- `tests/test_v42_mean_filter.py` 直接加载 V42，13 项覆盖命令参数、六个指标、单次与边界、同对象不同维度、按图分组、空数据、两种导出、真实命令行与标注。`tests/test_v42_workflows.py` 直接加载 V42，在关闭筛选时回归 14 项原工作流程。

## 验证

- 开始时已执行 `git fetch origin`，main 与 origin/main 的提交差异为 `0 0`，最高源码目录和同系列 ZIP 均为 V41。已有未跟踪的 Yakun 目录及测试不纳入本次提交。
- 环境为 Linux / Python 3.12.3，按 V41 的 requirements 在 `/tmp/compare-v42-venv` 安装依赖。运行时使用 `PATH=/tmp/compare-v42-venv/bin:$PATH OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg MPLCONFIGDIR=/tmp/compare-v42-mpl`。
- `python3 -m unittest discover -s tests -p 'test_v42*.py' -v` 共 **27 项通过，63.114 秒**。日志位于 `/tmp/compare-v42-all-targeted.log`。其中真实 CLI 和 worker 测量的合成图有 8 个约 60 nm 和 1 个约 90 nm 的间距，设 20% 时保留 8 个间距和全部 9 个宽度。
- 单次判定用例的输入是 80、80、110、130 nm，原始算术均值为 100 nm。20% 阈值下仅剔除 130 nm，新均值 90 nm 不再作为筛选基准。另用固定随机种子 42 生成 3,000 组测量，在 `/tmp/compare-v42-oracle.py` 使用有理数独立复算，94,480 个值的判断全部一致。
- 补充运行 `python3 /tmp/compare-v42-cli/check.py`。6 张合成图覆盖 before 和 after 的 trench、slit、via，并使用 via auto。分别运行 V41、V42 默认关闭和 V42 同时开启六项阈值。前两轮的单图统计、图片配对、总体对比、逐对象配对 4 份 CSV 经 `cmp` 逐字节一致。开启时逐个复算应舍弃的值，并检查其余指标、对象位置编号和选型不变，全部一致。主标注图已目视复核。
- 已检查 `--help`、新文件 Python AST、行尾空白及依赖一致性。两份 README 的 13 条 V42 命令示例均通过解析和参数校验。
- `MPLBACKEND=Agg python3 -m unittest discover -s tests -v` 在本工作区共 **404 项全部通过，1500.573 秒，退出码 0**。其中 369 项为原仓库测试，27 项为 V42 测试，另有 8 项来自工作区原有的未跟踪 Yakun 测试。此次交付包含前两组共 396 项。日志位于 `/tmp/compare-v42-regression.log`。
- 提交前再次 `git fetch origin`，`git rev-list --left-right --count HEAD...@{upstream}` 为 `0 0`。工作区仅暂存本次任务文件。
- 未验证本批真实 SEM 原图、TXT 和 Windows/macOS 原生环境。合成图不能验证 20% 对所有样品是否合适。

## 交付

- [SEM_0830_0831_compare_V42_bundle.zip](../SEM_0830_0831_compare_V42_bundle.zip) 大小为 220848 字节。SHA-256 为 `42153cc93600a378259df629431d674d69d48473a785aa2cdb7b00cb588f7ab5`。
- 仅打包同名顶层目录下的主脚本、requirements、使用说明和算法文档。ZIP 文件清单与 CRC 检查通过。解压后四个文件逐字节一致，独立运行解压脚本的 `--help` 可见新参数。报告位于 `/tmp/compare-v42-package-check.json`。
- GitHub 同步目标为 `git@github.com:Qiaochu-Zhang/compare.git` 的 main 分支，实际提交号和远端核对结果见交付回复。
