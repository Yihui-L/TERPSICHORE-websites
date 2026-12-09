# 输出文件与结果分析

先检查求解是否完成、是否得到可信本征对，再判断该本征分支的稳定性；最后才比较论文或另一程序。CPU时间、迭代次数或最大谐波名字都不能替代这个顺序。

## 文件与读取顺序

| 输出 | 内容和用途 | 解释边界 |
| --- | --- | --- |
| 标准输出/log.output | 阶段信息、尺寸、主要本征值、未收敛数与计时 | 需连同退出码与完整日志保存 |
| fort.16 | 更完整的平衡、矩阵和位移诊断 | 打印量受开关影响；可能比屏幕多很多内容 |
| fort.17 | VMEC/Boozer几何谐波数据，含不同LMAP段 | 同一文件的各段必须按header解释 |
| fort.19 | 伪真空/PVI/壁面几何相关数据 | 实际输出取决于IVAC和壁面分支 |
| fort.22 | NI、LMNS、ω²；压力、iota、δW径向贡献、模式表；各模位移 | 文本格式；不能按任意CSV列读取 |
| fort.23 | 平衡、位移、度规等完整数据块 | Fortran sequential unformatted；记录标记和实数精度依编译器，不能当无header裸数组 |
| tpr16_dat_pvi / tpr16_dat_wall | 某些壁面路径的几何诊断 | 并非每条路径都有；旧文件可能阻止status=new重建 |

[单元号](browse.html?file=srcs/tpr_modules_ap.f#L42)、[fort.17写出](browse.html?file=srcs/tprgl0_block_ap.f#L1158)、[fort.22/23写出顺序](browse.html?file=srcs/tprgl0_block_ap.f#L1940)。

## 本征值与增长率

| 日志量 | 意义 |
| --- | --- |
| EIGENVALUE SHIFT | 本次 AL0，不是最终答案 |
| RAYLEIGH QUOTIENT | 当前本征向量的Rayleigh估计 |
| EIGENVALUE FROM NORMALIZATION | 迭代归一化产生的另一估计 |
| EIGENVALUE FROM WP/WK | 独立能量回算的最终比值；与前两者核对 |
| NON CONVERGED X/Y COMPONENTS | 超过EPSPAM分量阈值的个数 |
| NEGATIVE EIGENVALUES / PIVOTS | 移位矩阵分解的惯性计数，须连同AL0理解 |

ENERGY 的实际公式是

\[
\omega^2=\frac{W_P}{W_K},\qquad
\texttt{growth}=-\operatorname{sign}(\omega^2)\sqrt{\frac{|\omega^2|}{W_{\rm Alf}}}.
\]

所以正的 `GROWTH RATE` 对应负ω²、不稳定；负值是程序对稳定支的带符号标记，不表示真实耗散阻尼。WALF 在此前已经从体积变量改写为 Alfvén 归一化因子；该输出不能不经密度和单位定义就称为 SI 秒⁻¹增长率。[WALF改写](browse.html?file=srcs/tprgl0_block_ap.f#L1332)、[增长率](browse.html?file=srcs/tprgl0_block_ap.f#L1770)。

## 本征函数与主导谐波

PARVEC 输出 `LC,MS,NS,XIMAX,ETAMAX`。XIMAX/ETAMAX 是各模在等离子体径向网格上的绝对峰值；幅值随本征向量归一化改变。最大者可以标识主导谐波，但不直接给该谐波独立的势能或增长率。[峰值统计](browse.html?file=srcs/tprgl0_block_ap.f#L1956)。

fort.22 中每模的三个径向量为：`AM=0.5*(XI_i+XI_{i−1})/s_half^QL`、`PVP=ETA`、`PVPI=RMU`。这里 AM/PVP/PVPI 是在 PARVEC 中复用的工作数组，不要按早期平衡阶段同名数组的含义解释。其前导模式数组给出真实MS/NS，径向横轴应区分s与ρ=√s。[赋值与写出](browse.html?file=srcs/tprgl0_block_ap.f#L1963)。

XPLO与LEFCPL只筛选显示的峰值/详细向量打印，fort.22仍按全部LMNS逐模写出。因此“日志未列出某模”未必表示该模未参加求解。

## 比较官方结果时应保存什么

1. 原始平衡来源与hash，转换工具版本及fort.18 hash。
2. 最终控制文件：两张表、NJ/NK、IVAC、NSTA、PARFAC、MODELK、压力/电流构造、壁模型/位置、AL0/EPSPAM。
3. 本征值三种估计、实际迭代与未收敛数、主导模及径向分布。
4. 参考版本、输入是否完整、是否仅增加当前格式必需尺寸行，以及未复现项。

仅看到数值相近不证明同分支；仅看到数值不同也不能断言官网结论失效。
