# QAS3：EPFL 随附回归对照

本例将 EPFL TERPSICHORE 1.2 随附 `QAS3_fx_cur_bench_n1` 的输入和 `fort.18` 原样交给当前 TERPSICHORE-lyh1 执行，检查打包后的求解器是否保持官方回归结果。当前运行的主要标量与官方参考在输出精度上完全一致。

本页使用上游原名 QAS3，不将它擅自等同于 NCSX Li383，也不把该测试描述成现代VMEC NetCDF转换准确性的独立证明。NCSX官方教程的转换与历史差异另见 [NCSX案例](../EX-NCSX-official/index.html)。

## 来源与输入

- [EPFL TERPSICHORE源码](https://gitlab.epfl.ch/spc/public/terpsichore)，tag `1.2`；其中 `QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data`、`QAS3_fx_benchmark/fort.18` 与 `tests/QAS3_fx_cur_bench_n1/QAS3_fx_cur_bench_n1.out_reference`。
- 当前版本代码提交：`e29943ef6e713d5138c6962407d4c7bc6ee5b3cf`。
- 输入、平衡和参考文件逐字节保留；原输入已有当前读取器所需的尺寸记录，不需要适配。

| 设置 | 原输入与本次一致 |
| --- | --- |
| NI / IVAC / NVI | 64 / 16 / 80 |
| NJ / NK | 91 / 73 |
| MM / NMIN / NMAX | 14 / -10 / +10 |
| MMS / NSMIN / NSMAX / NSTA | 10 / -14 / 14 / 3 |
| LCURRF / LPRESS / LMESHP / LMESHV | 1 / 0 / 1 / 2 |
| MODELK / NOWALL / AWALL | 0 / +1 / 6.5 |
| PVAC / QONAX / GWALL | 1.6001 / 0.65 / 5.5 |
| DELTAJP / WCT / CURFAC | 0.04 / 0.66667 / 1 |
| NEV / NITMAX / AL0 / EPSPAM | 1 / 1500 / -6e-5 / 1e-4 |

## Input → Process → Output

既有官方 `fort.18` + 官方控制输入 → 当前GCC编译的 `tpr_ap.x` → 与随附参考日志进行标量、分量停止与诊断曲线对照。该流程直接验证求解器路径，不调用 wout2terps。

2026-12-09 实际运行，Linux x86-64 / GCC 11.4.0，程序退出码0。

完整原始工作目录保留在远程 `LYH-TERPSICHORE/website_benchmarks_20261209/QAS3-official/`，运行、提取与绘图脚本保留在其父目录；源码位于同一远程根内的 `validation_20261209_lyh1/TERPSICHORE-lyh1/`。原始输出和矩阵未删除，本页提供精选公开副本。

| 量 | 官方参考 | 当前 -lyh1 |
| --- | ---: | ---: |
| 等离子体体积 [m³] | 83.16997 | 83.16997 |
| Rayleigh quotient | -4.87062e-5 | -4.87062e-5 |
| Normalization eigenvalue | -4.87062e-5 | -4.87062e-5 |
| WP | -9.94991e-5 | -9.94991e-5 |
| WK | +2.04284 | +2.04284 |
| WP/WK | -4.87061836e-5 | -4.87061836e-5 |
| 原生带符号 growth | +8.31507674e-3 | +8.31507674e-3 |
| 迭代次数 / 上限 | 6 / 1500 | 6 / 1500 |
| 未收敛 X / Y 分量 | 0 / 0 | 0 / 0 |
| 原生总CPU时间 [s] | 24.18 | 14.81404 |

CPU时间不属于精度验收指标。有限输出小数完全一致，并不意味着内部浮点逐位相同；这里不声称整份日志除时间外逐字节相同。完整标量差值见 [comparison.csv](comparison.csv) 与 [comparison.json](comparison.json)。

在当前定义下 WP<0、WK>0，Rayleigh、normalization和WP/WK一致且分量停止检查通过，因此该回归本征解保持上游的不稳定符号。此结果限于该离散设置和本征分支，未进行连续谱、模谱截断、壁面位置或空间网格的独立收敛扫描。

## 诊断图如何阅读

径向q、Mercier来自原生表格，横轴使用 `s=(i-0.5)/NI` 的等离子体半网格；原生XI/ETA曲线分别来自全网格/半网格。各面板仅使用单一公共幅度因子，不逐条曲线归一化；这种显示保留同一变量内不同谐波的相对幅度。Fourier谐波是一个耦合本征向量的分量，不能把各谐波幅度解释为独立模的增长率。

## 复现与下载

检出完整网站仓库并进入本算例目录后：

```bash
python3 reproduce.py --source ../Source-Code/TERPSICHORE-lyh1 --output reproduction
```

脚本默认构建求解器，原样复制本页的两个输入文件，在新目录运行并重新提取对比结果；已存在的结果目录会被保留。数值提取仅依赖Python标准库，绘图另需NumPy/Matplotlib。

- [官方控制输入](terpsichore_input) · [官方fort.18](fort.18) · [官方参考输出](official_output_excerpt.txt) · [当前完整日志](solver.log)
- [运行哈希与环境记录](run_metadata.json) · [径向与谐波数组](diagnostics.json)
- [复现脚本](reproduce.py) · [数值提取脚本](analyze_benchmarks.py) · [绘图脚本](plot_benchmarks.py)

上游许可与引用见 [源码副本的LICENSE](../Source-Code/TERPSICHORE-lyh1/LICENSE) 和 [上游README](../Source-Code/TERPSICHORE-lyh1/README.upstream.md)。本次没有修改求解器物理源码。
