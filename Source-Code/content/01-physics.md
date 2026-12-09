# 物理模型与研究范围

TERPSICHORE 在给定三维磁流体平衡附近求线性理想 MHD 稳定性。它不重算 VMEC 平衡，也不是非线性时域演化程序。输入的几何、磁通、旋转变换与压力决定背景；扰动谱、奇偶性、壁面和能量模型决定允许搜索的本征问题。

在各向同性静态平衡的通常写法中，背景满足 \(\mathbf J\times\mathbf B=\nabla p\)、\(\nabla\cdot\mathbf B=0\)。线性化后可以用位移 \(\boldsymbol\xi\) 表示扰动，写成 \(-\rho\omega^2\boldsymbol\xi=\mathbf F[\boldsymbol\xi]\)。选择有限的 Fourier 与径向有限元空间后，变分问题成为

\[
A x=\lambda Bx,\qquad \lambda=\frac{x^T A x}{x^T B x}.
\]

这里 A 表示势能二次型，B 表示所选动能二次型；程序假定后者在所求空间正定。当前源码包含 Kruskal–Oberman 与非相互作用高能粒子模型，并分别提供约化/物理动能选项。不能把所有 MODELK 都等同于完全相同的各向同性惯性模型。[本征求解器的对称性与移位约定](browse.html?file=srcs/pamera_block_24.f#L174)、[MODELK 实际分支](browse.html?file=srcs/tprgl0_block_ap.f#L1423)。

## 稳定性的符号

当前输出最终令 \(\texttt{OMEGA2}=W_P/W_K\)。对已收敛、动能为正的本征解，\(W_P/W_K<0\) 表示指数增长的不稳定方向；大于零表示该本征方向稳定。一个稳定解不能证明整个模族稳定：同一模族有许多耦合谐波和不同径向结构的本征分支。[ENERGY](browse.html?file=srcs/tprgl0_block_ap.f#L1770)。

`MODELK=1` 是转换器模板的起点，即完全相互作用 K–O 流体模型配约化动能；本站 NCSX 教程重算采用1，而随附 QAS3 回归原输入采用0。MODELK=0/2 为非相互作用高能粒子模型，2/3 使用物理动能。更换模型可能改变驱动或本征值归一化，不能按纯数值误差处理。

## 固定边界与自由边界本征值问题

`IVAC=0` 且常规 `IGREEN=0` 时，程序对最外等离子体磁面施加固定边界矩阵处理；`IVAC>0` 时构造等离子体边界至理想导体壁的伪真空区域。后者使用无压、无剪切伪等离子体表示真空，并保持等离子体—真空界面几何连续。[模型注释](browse.html?file=srcs/materp_ap.f#L20)、[固定边界矩阵](browse.html?file=srcs/tprgl5_block_ap.f#L409)、[VACMET](browse.html?file=srcs/tprgl3_block_ap.f#L430)。

这不要求 `mgrid`。mgrid 用于线圈场驱动的自由边界平衡；此处的外区由界面几何/边界平衡量、伪真空构造及导体壁条件指定。这个近似并不等于重新获得任意线圈产生的真实外部磁场，不能用它替代自由边界平衡或真实线圈真空场验证。

消费侧的具体证据是：PLAVAC/VACMET用界面与壁面位置构造外区伪磁面、Jacobian和度规；VACMET把边缘两层的FTP/FPP线性外推到外区入口；FOURIN的真空分支随后直接对外区度规组合进行Fourier积分。[真空几何](browse.html?file=srcs/tprgl3_block_ap.f#L480)、[边界磁通导数外推](browse.html?file=srcs/tprgl3_block_ap.f#L541)、[真空积分](browse.html?file=srcs/tprgl5_block_ap.f#L519)。这说明程序使用的是规定外区模型及界面条件，而非从文件中读取三维线圈场。该近似与给定实验线圈真空域的等价程度，仍需要专门文献或外部场对照，不能只凭“不需要mgrid”推出。

## 模族与主导谐波

对 NFP 个场周期，平衡模式的内部环向数是 `NB=N*NPER`，稳定性表的内部数是 `NS=N*NPER/NSTA`，极向数是 `MS=M+MPINIT`。[平衡索引](browse.html?file=srcs/tprgl0_block_ap.f#L570)、[扰动索引](browse.html?file=srcs/tprgl0_block_ap.f#L1474)。

例如三周期位形的 N=1 模族可包含许多 \(n\equiv\pm1\pmod3\) 谐波。称某一解“(2,1) 模”，通常是说其最大位移谐波为 (2,1)，不是说它只有这一个 Fourier 分量，更不是说同族 (8,5)、(17,11) 拥有同一个稳定性结论。

## 依据

本站以公开版 1.2 源码快照和本仓库当前 `TERPSICHORE-lyh1` 的实际行为为准。[EPFL 上游](https://gitlab.epfl.ch/spc/public/terpsichore)、[STELLOPT 接口说明](https://princetonuniversity.github.io/STELLOPT/TERPSICHORE.html) 提供背景；网页接口示例与当前固定格式读取器的差别必须逐项核对，不能用名称相同代替版本匹配。
