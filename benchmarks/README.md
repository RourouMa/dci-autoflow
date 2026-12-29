# 八个案例的性能回归

从本分支根目录执行以下命令。每次运行都从八份原始图开始，使用独立临时目录，输出目录必须全新。请先按主说明配置 RatRacer。该脚本使用 Linux、GNU time 和 taskset。

```bash
git worktree add --detach ../dci-baseline stable-eight-v1
python3 benchmarks/run_suite.py --source ../dci-baseline --out runs/base --jobs 24 --ratracer "$RATRACER_ROOT"
python3 benchmarks/run_suite.py --source . --out runs/new --jobs 24 --ratracer "$RATRACER_ROOT"
python3 benchmarks/compare.py runs/base runs/new --out runs/comparison
```

换成 `stable-eight-v2` 可以仅比较增量版与优化版。对两次运行使用相同的 CPU 亲和性、案例顺序、工具链和 RatRacer 可执行文件。可重复传入 `--case`。对优化版可额外指定 `--whole-pool`，用全量重排对照解析阶段。脚本把总预算均分到两组互不重叠的逻辑 CPU。每组依次执行分到的案例，完成后再运行一次 `--verify-only`。当一个案例只需要两个数值进程时，其他核心可能空闲。

- `plan.json` 记录源码版本、图文件摘要、CPU 分组、数值点和 RatRacer 摘要。
- `summary.tsv` 包含每例墙钟时间、用户及系统 CPU 时间之和、单进程峰值常驻内存和分阶段指标。墙钟时间包含编译与写盘，不含第二次 `--verify-only`。同一案例的两个数值点并行，阶段耗时不宜直接相加。
- `regression.tsv` 中的加速比为基准时间除以候选时间，低于 1 的案例单独标记。汇总加速比按八例各自墙钟时间之和计算。它与两组并行时整批作业的历时不同。一次计时受系统负载影响，重复实验应换新的输出目录。

比较程序先复核所有阶段的文件摘要、输入、选基上限和严格为零的曲率分量数。对相同的选中行和基底，还要求解析矩阵和换基文件逐字节一致。面对不同基底，[独立检查器](compare.cpp) 用两次求解的生成序号重新生成原生关系和换基关系，投到公共自由列上。对两个点分别检查原始积分、两个方向的直接微分、输入独立性及全部微分行，包括换基系数的偏导。跨版本对照是数值检验，每版自身的解析验收另外执行。比较程序需要的文件全部来自本次运行，求解器不会读取对照版的主积分或 IBP。
