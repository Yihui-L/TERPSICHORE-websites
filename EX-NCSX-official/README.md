# NCSX：官方教程控制参数对照

本例用当前 TERPSICHORE-lyh1 执行 STELLOPT 公布的 NCSX `ncsx_c09r00_fixed`、N=1 教程控制输入，结果与教程日志不同。此次是**同控制参数的实际重算与差异审计**，没有调参追逐官网数值，也不将该案例称为 Li383。

## 来源与对比边界

- [STELLOPT 官方教程](https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX.html)；[官方 TERPSICHORE 页面](https://princetonuniversity.github.io/STELLOPT/TERPSICHORE.html)目前将该教程标为 old。
- 官方 `gh-pages` 提交：`86832521a47c230f638c3bf5b022886c398d16cd`。本次通过 Git 重新获取并核对教程与 `examples/wout_ncsx_c09r00_fixed.nc`，与已保存样本一致。
- 实际使用的 VMEC 文件为上述官方样本，不是重新求解的 VMEC 平衡。NFP=3、NS=49、MPOL=11、NTOR=6，普通与 Nyquist 模数均为137，`betatotal=0.040868618070940374`。
- 当前求解器、转换器代码对应源码提交 `e29943ef6e713d5138c6962407d4c7bc6ee5b3cf`。

教程没有提供产生原日志的 `fort.18` 或原始 `wout` 的哈希。因此可以核对控制输入与公开样本，却不能证明当前与原日志对应完全相同的平衡数据、矩阵或源码。版本不同、转换约定不同和原平衡数据不同不能仅靠这次对照唯一分离。

计算的完整原始工作目录保留在远程 `LYH-TERPSICHORE/website_benchmarks_20261209/NCSX-official/`；源码位于同一远程根内的 `validation_20261209_lyh1/TERPSICHORE-lyh1/`。运行、提取与绘图脚本也保留在远程，未清理原始诊断矩阵。本页是精选公开副本，不替代远程原始记录。

## Input → Process → Output

公开 `wout` → 当前 wout2terps → `fort.18` → 教程控制输入 → 当前 `tpr_ap.x` → 日志、能量与本征向量诊断。转换器同时生成的 `converter_template` 仅保留供检查；本次求解实际读取的是教程输入，**没有使用自动模板替代教程参数**。

| 设置 | 本次值与来源 |
| --- | --- |
| VMEC 平衡 | 官方固定边界样本；稳定性边界另由下列壁面/伪真空设置控制 |
| NI / IVAC / NJ / NK | 48 / 12 / 128 / 64，来自教程静态尺寸块 |
| Boozer 模数 / 扰动模数 | 1073 / 325 |
| MM / NMIN / NMAX | 32 / -16 / 16 |
| MMS / NSMIN / NSMAX / NSTA | 55 / -7 / 7 / 3；教程完整模表原样保留 |
| LCURRF / LPRESS / LMESHP / LMESHV | 1 / 2 / 1 / 3 |
| MODELK / NOWALL / AWALL | 1 / -2 / 1.5 |
| PVAC / QONAX / GWALL | 1.0001 / 2.8323 / 1.4960 |
| DELTAJP / WCT / CURFAC | 0.04 / 0.10578 / 1 |
| NEV / NITMAX / AL0 / EPSPAM | 1 / 1500 / -0.005 / 1e-4 |

为适配当前1.2输入读取器，仅在原第5行之后插入以下三个记录；删除这三行即可逐字节还原原输入。没有改动其他原始行。

```text
C        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF
        128    64    12  6288  2612    110     32
C
```

其中 LSSD=2612 来自教程 N=1 静态尺寸块，是分配容量，不是本次真实组合数871。原始与适配后的输入分别保存在 [terpsichore_input.official](terpsichore_input.official) 和 [terpsichore_input](terpsichore_input)。完整来源与SHA-256见 [input_provenance.json](input_provenance.json)。

## 实际结果

本次使用 Linux x86-64 / GCC 11.4.0、当前GCC编译的转换器与求解器；二者退出码均为0。

| 量 | 官网原日志 | 当前 -lyh1 |
| --- | ---: | ---: |
| 等离子体体积 [m³] | 3.024308 | 2.962813 |
| Rayleigh quotient | -2.39144e-1 | -3.65423e-7 |
| Normalization eigenvalue | -5.53740e-3 | -4.60437e-7 |
| WP | +7.41194e-5 | -7.09484e-7 |
| WK | -3.03093e-4 | +1.94154 |
| WP/WK | -2.44543359e-1 | -3.65422931e-7 |
| 原生带符号 growth | +2.78355982e-2 | +3.37010924e-5 |
| 迭代次数 / 上限 | 1500 / 1500 | 611 / 1500 |
| 未收敛 X / Y 分量 | 3682 / 1151 | 0 / 0 |
| 原生总CPU时间 [s] | 514.0674 | 248.1151 |

时间仅记录实际运行环境，不作为数值准确性指标。完整差值见 [comparison.csv](comparison.csv) 与 [comparison.json](comparison.json)。

当前转换器从公开样本读到 `volume_p=2.9628141556296685`，`fort.18` 的VP重建体积为2.96281333，相对误差2.7824e-7；体积合同、完整回读与原子安装均PASS。求解器重构体积2.962813与此相符。当前体积比官网日志小约2.03%，不能单靠本次数据确认它来自哪一种转换/源码/平衡差别。

## 如何解读本次差异

官网原日志本身达到迭代上限且有大量未收敛分量；同时其 WK<0，Rayleigh、normalization与能量比估计明显不一致。因此原日志可以说明历史程序流程，但其负能量比和正growth不能直接作为可信不稳定本征模的精确基准。这是数值记录本身的限制，不等于证明某个旧版理论或算法失效。

当前结果达到程序的分量停止条件，Rayleigh与WP/WK的相对差为1.89e-7；但normalization估计与WP/WK仍相差约26.0%。因此这里只报告**该离散向量的 WP<0、WK>0 负能量方向**及原生诊断，不能称已得到严格验证的收敛本征对，也不能宣称复现了官网增长率或完成整个N=1模族的谱收敛。后续应独立检查逆迭代残差、移位与离散谱收敛。

当前本征向量按 XIMAX 排序的主要分量为 (6,4)、(3,2)；它们是同一个耦合本征向量中的Fourier谐波，不是两条分别得到的本征模。

| (m,n) | XIMAX | ETAMAX |
| --- | ---: | ---: |
| (6,4) | 0.4224 | 0.4035 |
| (3,2) | 0.2152 | 0.4472 |
| (10,7) | 0.003675 | 0.001906 |
| (7,4) | 0.003186 | 0.001229 |

所有幅度具有任意本征向量归一化，不能按幅值大小比较不同运行的物理扰动强度。图中XI/ETA分别使用单一公共因子归一化，保留同一分量不同谐波之间的相对大小；未对每条曲线单独放大。径向横轴是原生均匀磁通网格的 s，仅显示等离子体内部；没有把 s 再开方成ρ。

## 可复现运行与下载

检出完整网站仓库并进入本算例目录后：

```bash
python3 reproduce.py --source ../Source-Code/TERPSICHORE-lyh1 --output reproduction
```

脚本保留已存在的结果目录，默认先构建源码，然后转换公开样本并运行教程输入。使用另一套GCC wrapper时可指定 `--fc mpif90`；NetCDF由源码Makefile通过当前 `nf-config` 查找。输出目录新增 `fort.18`、日志、对比CSV/JSON；绘图脚本需另有 NumPy/Matplotlib。原始完整矩阵和二进制不在下载集中。

- [公开VMEC样本](wout_ncsx_c09r00_fixed.nc) · [当前生成的fort.18](fort.18) · [实际求解器日志](solver.log) · [转换日志](conversion.log)
- [原官网日志摘录](official_output_excerpt.txt) · [运行元数据](run_metadata.json) · [径向与谐波数据](diagnostics.json)
- [复现脚本](reproduce.py) · [数值提取脚本](analyze_benchmarks.py) · [绘图脚本](plot_benchmarks.py)

STELLOPT来源文件的许可声明随附在 [LICENSE_STELLOPT.txt](LICENSE_STELLOPT.txt)；TERPSICHORE许可见 [源码副本的LICENSE](../Source-Code/TERPSICHORE-lyh1/LICENSE)。本次未修改物理源码。
