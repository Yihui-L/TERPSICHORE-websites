# 数值流程与迭代收敛

角向用 Fourier 表示，径向用有限混合元。首先把背景几何与有关平衡量转换到 Boozer 坐标并计算度规，再对各谐波耦合进行角向积分。离散后得到按径向分块的广义本征矩阵；程序利用块结构分解而非把每一步视作新的平衡计算。[主程序方法注释](browse.html?file=srcs/materp_ap.f#L20)、[矩阵组装](browse.html?file=srcs/tprgl0_block_ap.f#L1611)。

## 带移位的逆向量迭代

输入 AL0 是谱移位。程序处理

\[
(A-\texttt{AL0}\,B)x=(\lambda-\texttt{AL0})Bx.
\]

迭代可概括为：从当前向量构造 \(Bx_k\)，求解移位系统，再归一化得到下一向量。理想条件下逆算子的因子 \(1/(\lambda-\texttt{AL0})\) 放大靠近移位的分支；因此一次 `NEV=1` 不保证找到整个模族最负的本征值。[PAMERA 说明](browse.html?file=srcs/pamera_block_24.f#L178)、[实际循环](browse.html?file=srcs/pamera_block_24.f#L579)。

## 当前程序“收敛”的精确定义

STPFWD 先把 X/Y 合在一起作欧氏范数归一化，再分别检查每个分量的绝对幅值变化。源码形式为

\[
\bigl|\,|X_{k-1,j}|-|X_{k,j}|\,\bigr|\le\texttt{EPSPAM},
\]

Y 同理。超过阈值的分量数分别累计为 NXCOMP、NYCOMP；两者都为零时退出迭代。[归一化与分量判断](browse.html?file=srcs/pamera_block_24.f#L2281)、[退出条件](browse.html?file=srcs/pamera_block_24.f#L655)。

所以 EPSPAM 不是当前实现中严格的相对本征值残差阈值。它也不是网格收敛条件。即使未收敛分量都是零，也应比较 Rayleigh quotient、normalization eigenvalue、最终 WP/WK，收紧 EPSPAM，并在不同模谱/网格上跟踪同一分支。

## 三层检查

| 层次 | 改变或核对什么 | 通过后说明什么 |
| --- | --- | --- |
| 单次代数求解 | X/Y 未收敛数、三种本征值估计、有限数值、退出码 | 对当前有限维矩阵得到可信本征对 |
| 离散化 | NI、NJ/NK、Boozer 与位移谱、IVAC | 目标分支对这些分辨率变化不敏感 |
| 模型/物理 | 固定/自由边界、壁距、MODELK、DELTAJP、电流/压力构造 | 结果对模型选择的适用范围已明确 |

把第三层的变化当作“误差”并调到文献数值，会改变所求物理问题；应逐项记录。

## 移位惯性计数

负主元计数基于 Sylvester 惯性定理，计数对象是在给定 AL0 下分解的移位矩阵。因此 `NUMBER OF NEGATIVE EIGENVALUES=0` 并不总等于“原问题没有负本征值”。例如 AL0 比某个负本征值更负时，仍可能得到零个更低本征值。[移位定义](browse.html?file=srcs/pamera_block_24.f#L184)、[计数汇总](browse.html?file=srcs/pamera_block_24.f#L575)。

## 多分支搜索

推荐先固定物理与离散参数，用 `NEV=1` 做多个独立 AL0，再对得到的解比较主导 (m,n)、径向形状和归一化后重叠。`NEV>1` 的当前实现把下一次 AL0 更新成 `0.95*max(AL0,ALAM)`，且会 rewind 若干输出文件；它不是通用的完整谱枚举器。[后续移位](browse.html?file=srcs/mtasks_ap.f#L236)。

近零正负号若随着网格、容差或分支识别改变，必须保留“近临界、尚未收敛”的结论，不能仅凭一次运行宣布稳定。
