# 物理模型与边界条件

TERPSICHORE-lyh2 回答的是：对已给定的三维平衡，是否存在满足边界条件、能降低系统势能的理想 MHD 位移？这里的边界条件约束**扰动**。同一份平衡可以分别做固定边界和自由边界稳定性计算，两者允许的位移不同。

## 从平衡到扰动能量

以无流、各向同性的静态平衡为例，背景满足 \(\mathbf{J}\times\mathbf{B}=\nabla p\)、\(\nabla\cdot\mathbf{B}=0\)。令位移随时间按 \(e^{-i\omega t}\) 变化，理想冻结条件给出

\[
\delta\mathbf{B}=\nabla\times(\boldsymbol{\xi}\times\mathbf{B}),\qquad
-\rho_m\omega^2\boldsymbol{\xi}=\mathbf{F}[\boldsymbol{\xi}].
\]

其中 \(\rho_m\) 是质量密度，\(\mathbf{F}\) 是线性化恢复力。内积 \(-\int\boldsymbol{\xi}^{*}\cdot\mathbf{F}\,dV/2\) 给出等离子体的势能变化；在可动边界问题中还要计入外区贡献。势能的负方向表示扰动能释放平衡中储存的能量。

这是理解能量原理的起点。程序实际计算的是**选定响应模型与惯性模型**下的离散二次型，不会据此重求平衡、追踪单粒子轨道或模拟饱和振幅。

### 平衡数据如何进入算符

1. **输入。** VMEC 的 `wout*.nc` 和 DESC 经 VMEC 表示导出的平衡使用同一套读取规则。当前要求仿星器对称。`R,Z` 用整网格；Jacobian、旋转变换和压强使用半网格，去掉轴占位后才是物理单元。由 NetCDF 读入时 `pres` 乘 \(\mu_0\)，`phips` 反号，`xn` 保留原符号。[平衡读取](browse.html?file=terpsichore/equilibrium.py#L74)
2. **重构。** 在 VMEC 角坐标求磁通势的周期修正，再做 Boozer 直磁力线坐标变换，计算度规、压强梯度和电流。`lpress` 和 `lcurrf` 会影响进入势能的剖面与电流。[磁通势线性系统](browse.html?file=terpsichore/reconstruct.py#L111) · [Boozer 投影](browse.html?file=terpsichore/boozer.py#L13) · [电流构造](browse.html?file=terpsichore/boozer.py#L194)
3. **装配。** 对给定扰动谱，积分磁场、几何、压强和电流组成的角向系数；每个径向单元只保留当前一组积分，随即组装势能矩阵 \(W\) 与惯性矩阵 \(K\)。[角积分](browse.html?file=terpsichore/fourier.py#L85) · [单元装配](browse.html?file=terpsichore/elements.py#L117)

### 响应与惯性是两项独立选择

| `physics.modelk` | 响应分支 | 惯性分支 |
| --- | --- | --- |
| 0 | 非相互作用模型 | 约化惯性 |
| 1 | Kruskal–Oberman 模型 | 约化惯性 |
| 2 | 非相互作用模型 | 物理动能形式，需另核查 |
| 3 | Kruskal–Oberman 模型 | 物理动能形式，需另核查 |

不能凭“物理动能”这个名称判断精度更高。`2/3` 分支对 `A10` 取正弦投影、对 `A11` 取余弦投影。在仿星器对称且相应场分别为偶、奇函数时，这些投影可接近舍入误差。此时等离子体内部的 \(Y\) 惯性也可能退化。应同时检查惯性块、所求向量的 \(z^T K z\) 和残差；单个向量动能为正不能证明整个惯性矩阵正定。[投影选择](browse.html?file=terpsichore/fourier.py#L111) · [惯性检查](browse.html?file=tests/test_variants.py#L54)

## 三维谐波为什么必须耦合求解

角向相位为 \(m\theta-n\zeta\)，这里 \(n\) 是有符号的全环向模数。设场周期数为 \(N_{\rm FP}\)，两张表中的行列号与实际模数关系如下。

| 表 | 列号 \(j\) 对应的 \(m\) | 行标 \(k\) 对应的 \(n\) |
| --- | --- | --- |
| `spectrum.boozer` | \(j\) | \(kN_{\rm FP}\) |
| `spectrum.displacement` | \(j+\mathrm{mpinit}\) | \(kN_{\rm FP}/\mathrm{nsta}\) |

`nsta` 必须整除场周期数。实正弦、余弦基相乘产生和频与差频；环向和或差不是场周期数的整数倍时，对各周期求和后该项为零。[基函数和选择规则](browse.html?file=terpsichore/fourier.py#L52)

例如三周期平衡的 \(N=1\) 模族可以同时含有 \(n=1,2,4,5,\ldots\) 的实谐波。一个本征向量以 \((2,1)\) 为主，不代表该谐波可以独立赋予增长率，也不说明同族其他径向分支都稳定或都不稳定。

## 径向混合有限元

用 \(s\) 表示等离子体内的归一化环向磁通，节点 \(s_i\) 上放正则化位移系数 \(X_i\)，单元中心放 \(Y_i\)。每个系数都是长度为 \(M\) 的谐波向量。离散未知量和本征方程为

\[
z=(X_0,Y_0,X_1,Y_1,\ldots,Y_{N-1},X_N)^T,\qquad
Wz=\lambda Kz,\qquad
\lambda=\frac{z^T Wz}{z^T Kz}.
\]

一个单元只连接 \(X_i,Y_i,X_{i+1}\)，相邻单元共享节点。程序把两侧对同一节点的贡献相加一次，保留块带状结构。由于所用坐标的 Jacobian 为负，装配时对势能作一次符号修正；分析输出时不应再次反号。[矩阵作用](browse.html?file=terpsichore/matrix.py#L44) · [边界装配](browse.html?file=terpsichore/elements.py#L150)

## 固定边界和自由边界

- **固定边界：** `grid.ivac = 0`。最外等离子体节点的法向扰动为零，\(X_{N_{\rm I}}=0\)。
- **自由边界：** `grid.ivac > 0`。\(s=1\) 是可动界面，外侧增加 `ivac` 个无压、无剪切的伪真空单元。最外层理想导体壁约束 \(X_N=0\)。真空区对 \(W\) 有贡献，对 \(K\) 无惯性贡献；界面节点仍保留来自等离子体一侧的惯性。
- **共同约束：** 轴上的正则化变量 \(X_0=0\)。`boundary.igreen` 取 `0`。不得把轴、壁的约束对角项解释为物理模，也不能以真空惯性为零为由删掉真空势能。

### 不提供 mgrid，外区信息从哪里来？

[界面重构](browse.html?file=terpsichore/vacuum.py#L21)给出边界位置、径向斜率及角向导数；[伪真空度规](browse.html?file=terpsichore/vacuum.py#L94)根据壁面与这些边界数据构造外区坐标。磁通导数用最后两个等离子体半网格值外推至界面，即 \(F'_{\rm edge}=1.5F'_{\rm last}-0.5F'_{\rm prev}\)。它们进入[真空单元势能](browse.html?file=terpsichore/elements.py#L89)。

| `boundary.nowall` | 外区几何的指定方式 |
| --- | --- |
| `-2` | 各环向截面沿界面曲线法向偏移，偏移量按该截面的半径尺度确定 |
| `-1` | 缩放 \(m>0\) 的谐波，保留 \(m=0\) 并施加螺旋轴修正 |
| `0` | 沿界面径向导数外推至计算域外端，仍有有限外边界 |
| `1` | 用指定的 13 项 Fourier 壁面构造 |

因此不需要线圈场网格 `mgrid`，也无法从这些条件唯一恢复真实外部线圈磁场。接近临界稳定时，应分别改变壁距、外区层数和面分布，核查解对外区模型的敏感性。即使单元中心的 Jacobian 合格，也要检查壁面本身不穿过大轴、几何不自交。[外区检查](browse.html?file=terpsichore/vacuum.py#L125)
