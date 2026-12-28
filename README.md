# DCI AutoFlow

本仓库从积分图开始生成有限 IBP。案例只提供圈数和原始输入幂。d、f 各有两个输入。程序不加载已选 IBP、主积分清单或历史矩阵。

使用 Linux、Python 3.10+ 和 C++20 编译器。三圈两个案例和四圈 a 已从图验证数值闭合。四圈其余案例仍在开发。失败的计算返回非零状态并保留日志。

```bash
python3 run.py --case 3ladder --case 3tennis --case 4a --jobs 6
python3 -m unittest discover -s tests
```

默认检查两个有限域点，输出包含低圈耦合的矩阵和曲率检验。这是数值验收。解析求解仍在开发中。
