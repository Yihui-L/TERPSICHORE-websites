# 数值流程与迭代收敛

TERPSICHORE-lyh2 先从给定平衡重构磁场和 Boozer 度规，再把扰动能量离散为矩阵，最后求本征对。这三步分别受**平衡分辨率、扰动离散、代数求解精度**限制。求解器退出只回答第三步的问题。

## 1. 对齐平衡与两套径向网格

用 \(s\) 表示归一化环向磁通；径向位置不是 \(\rho=\sqrt{s}\)。`ns` 个全网格点包含磁轴和边界，对应 `ni = ns - 1` 个等离子体单元。半网格量位于单元中心。

- 读入 VMEC 时，[平衡适配器](browse.html?file=terpsichore/equilibrium.py#L79)按有符号 \((m,x_n)\) 查找模式，不能假定普通谱和 Nyquist 谱顺序、长度一致。几何的缺失高频系数置零，Jacobian 使用其自身的谱。
- \(R,Z\) 是全网格量；Jacobian 和半网格剖面保留首项占位。读入计算后清除占位，**不把整个平衡统一插值到全网格**。压力在转换中乘 \(\mu_0\)，环向磁通导数使用程序要求的符号。
- DESC 入口通过 [VMECIO 导出](browse.html?file=terpsichore/equilibrium.py#L263)再进入同一数据通道。必要时对极向角原点作 \(\pi\) 平移，不能再手工反转旋转变换或环向模号。导出分辨率是独立的误差来源。

快速量纲检查是比较磁面积分体积和输入平衡的总体积。对均匀 \(s\) 网格及 VMEC 的 `vp` 定义，

\[
V=\frac{4\pi^2}{N_i}\sum_{i=1}^{N_i} v'_i .
\]

这个检查能发现部分网格、符号和归一化问题；它只涉及角向平均，无法单独验证所有非零谐波。

## 2. 重构磁场与场线坐标

[几何重构](browse.html?file=terpsichore/reconstruct.py#L52)利用轴附近的规则性：对极向模数 \(m\)，先考虑除去 \(s^{m/2}\) 后的平滑系数，再把几何插值到半网格。磁轴不能直接除以零，首单元对 \(m=0\) 和 \(m>0\) 分别处理。

每个半磁面上，程序把周期修正写成正弦级数，去掉常数规范自由度。记 `ftp`、`fpp` 为程序内部带符号的两项磁通导数，则场线势及其导数采用

\[
\Psi=F_t'\theta-F_p'\zeta+\lambda,\qquad
\lambda=\sum_{m,n}\lambda_{mn}\sin(m\theta-n\zeta).
\]

[λ 方程](browse.html?file=terpsichore/reconstruct.py#L124)利用谐波乘积的和差关系，通过二维 FFT 收集度规矩，并对各半磁面的线性系统作 Cholesky 分解。重复或混叠的基函数会破坏可逆性；此时应先核对角向网格、模式和 Jacobian 定向，不应靠任意添加对角项掩盖问题。

2.2.0 起，[磁面并行](browse.html?file=terpsichore/reconstruct.py#L146)复用同一套上三角谱索引，各半磁面独立求解。工作线程数受用户线程预算、磁面数和矩阵规模限制；多个磁面同时计算时，每个 BLAS 调用只用一个线程。若正弦模在当前角网格上与自己的共轭落入同一频点，则所有采样都为零，[混叠检查](browse.html?file=terpsichore/reconstruct.py#L98)会拒绝该基函数。只有一个方向到达 Nyquist 频率不一定导致这种退化。

## 3. 从 VMEC 角到 Boozer 角

记 \(Q\) 为由磁场协变分量重建的周期修正，\(C_I,C_J\) 对应 `civ,cjv`，\(D=F_p'C_J-F_t'C_I\)。[映射公式](browse.html?file=terpsichore/boozer.py#L67)为

\[
\theta_B=\theta+\frac{F_p' Q-C_I\lambda}{D},
\qquad
\zeta_B=\zeta+\frac{F_t' Q-C_J\lambda}{D}.
\]

原始角点均匀，但映射后的 \((\theta_B,\zeta_B)\) 通常不均匀。因此这里用直接求积，不能把所有步骤替换成规则网格 FFT。例如，`fr` 对应的余弦投影使用权重 \(w=\sigma J_{\rm V} B^2/D\)：

\[
R^B_{mn}=c_{mn}\left\langle R\,w
\cos(m\theta_B-n\zeta_B)\right\rangle_{\theta,\zeta}.
\]

常数项 \(c_{00}=1\)，其余项 \(c_{mn}=2\)。\(Z\) 用正弦；Jacobian 与压力梯度等通道有各自的权重，不能把几何的 \(w\) 一律照搬。

### CPU 与 CUDA 的差别

[CPU 投影](browse.html?file=terpsichore/boozer.py#L15)按谱表密度选算法。稀疏表直接分块计算相位；当多个模共享 \(m\) 或 \(|n|\) 时，2.2.0 的密集路径复用单角三角函数，按和差公式及 \(n\) 的符号组合为矩阵乘法。两个角始终取自同一采样点，未将非均匀样本插值到规则网格。[直接求和对照](browse.html?file=tests/test_boozer.py#L42)覆盖两条路径。

选择 `runtime.device="cuda"` 时，[Warp 内核](browse.html?file=terpsichore/warp_mapping.py#L12)在每个磁面、每个谐波上归约九个余弦通道与一个正弦通道。双精度归约顺序不同，结果应比较物理量和误差界，不要求逐位一致。`warp-cpu` 用于核验内核，不代表 CPU 多线程加速。

### 度规和压力

[全网格重构](browse.html?file=terpsichore/boozer.py#L118)从半网格几何恢复节点值以计算径向导数。这是映射阶段的几何插值，与平衡文件转换不是同一操作。[磁 Jacobian](browse.html?file=terpsichore/boozer.py#L149)由 \(J_B=D/(\sigma B^2)\) 得到；另用几何导数求行列式，比较二者给出的微分体积。内部采用负 Jacobian 定向，不能对所有含 \(J_B\) 的式子自行取绝对值。

`physics.lpress=2` 使用压力剖面差分，其余路径按径向力平衡重构。`lcurrf=9` 由几何求 \(\sigma B_s\)；其他支持的电流路径采用[磁微分方程](browse.html?file=terpsichore/boozer.py#L236)。记 \(h=mF_p'-nF_t'\)，共振附近的因子为

\[
\frac{h}{h^2+\max(\mathrm{deltajp},10^{-16})(h+F_p')^2}.
\]

改变 `deltajp` 会改变共振附近的系数，不是单纯收紧迭代精度。局部 [Mercier 诊断](browse.html?file=terpsichore/boozer.py#L277)在零剪切等奇异条件下可能无定义；缺失值不能解释为零驱动或稳定。

2.2.1 用中心化的协方差与加权方差重写 Mercier 电流项。例如 \(J\) 为单面上的电流量、\(w\) 为对应权重时，\(\langle w\rangle\langle wJ^2\rangle-\langle wJ\rangle^2\) 改算为 \(\langle w\rangle\langle w(J-\bar J_w)^2\rangle\)，其中 \(\bar J_w=\langle wJ\rangle/\langle w\rangle\)。这避免了电流平均值远大于角向涨落时两个大数相减丢失有效数字。[解析回归](browse.html?file=tests/test_boozer.py#L162)核对常量偏置、非均匀权重与零方差。只改局域诊断，不改变全局本征问题。

## 4. 扰动离散与移位求解

位移使用独立的 Fourier 表。相乘后只有环向和或差为 \(N_\mathrm{FP}\) 整数倍的项能在平衡周期平均后保留。[投影器](browse.html?file=terpsichore/fourier.py#L78)在规则 Boozer 角网格上使用 FFT，随后[径向混合元](browse.html?file=terpsichore/elements.py#L121)逐单元组装势能矩阵 \(W\) 和动能矩阵 \(K\)。法向自由度位于节点，切向自由度位于单元中心。伪真空贡献势能但不增加惯性，因此不能直接假定 \(K\) 可逆。

设谱移位 \(\sigma_0=\texttt{iteration.al0}\)。对 \(Wx=\lambda Kx\)，Python 求解器利用

\[
(W-\sigma_0K)^{-1}Kx=\frac{x}{\lambda-\sigma_0}.
\]

先消去各单元中心变量，再分解剩余的分块三对角系统。对 \(A=W-\sigma K\) 尝试[分块 Cholesky](browse.html?file=terpsichore/solver.py#L24)。若正定分解成功，在 \(L^{-1}K L^{-T}\) 上用 Lanczos，最后以 \(z=L^{-T}y\) 恢复物理向量。若分解失败，回退到[块内带主元 LU](browse.html?file=terpsichore/solver.py#L83) 与一般 Arnoldi；对称的 \(W,K\) 并不保证 \(A^{-1}K\) 在欧氏内积下对称。

两条路径都复用因子，以 \(\lambda=\sigma+1/\mu\) 还原目标值，不显式求逆，也不向真空添加惯性。分解成功仅说明移位矩阵可用该路径，不能证明平衡稳定。迭代不更新 VMEC 或 DESC 平衡，不枚举全谱。

## 5. 怎样判断收敛

Python 路径从未移位的能量型重新计算 Rayleigh 商及相对残差：

\[
\lambda_R=\frac{x^T W x}{x^T K x},\qquad
\varepsilon=\frac{\|Wx-\lambda_R Kx\|_2}{\|Wx\|_2+|\lambda_R|\|Kx\|_2}.
\]

[验收逻辑](browse.html?file=terpsichore/solver.py#L135)要求能量有限、单元势能与矩阵二次型一致。只有动能为正、残差不超过输入阈值且 `modelk` 为 0 或 1 时才标为通过。对 2、3 路径的惯性投影仍需独立核对。接近零的本征值还应检查绝对残差，因为相对残差的分母也可能很小。

多本征对还检查[动能内积下的线性独立性](browse.html?file=terpsichore/solver.py#L318)。对正动能向量分别归一化后构成 Gram 矩阵。若最小特征值不超过最大值乘以双精度机器精度的平方根，整组不予验收。这个检验允许彼此独立的简并解，不按本征值间距删模。

| 检查层次 | 应查什么 | 不能据此推出什么 |
| --- | --- | --- |
| 平衡与坐标 | 体积、映射权重、磁与几何 Jacobian、力平衡差 | 体积相同不保证每个 Fourier 模式准确 |
| 代数本征对 | 原问题残差 \(Wx-\lambda Kx\)、正动能、Rayleigh 商、能量积分 | 参考求解的 `epspam` 分量停机条件不等价于残差达标 |
| 离散与分支 | 径向网格、`nj/nk`、两张谱表、`ivac` 加密，比较归一化本征函数的重叠 | 单次小残差不证明离散收敛或全谱稳定 |
| 物理模型 | 壁距、动力学模型、压力与电流重构、去谐参数 | 改变物理条件后数值变近不能称为同参数复现 |

接近边缘稳定时，先固定物理模型，扫描多个移位并跟踪同一分支。若本征值符号随网格或截断变化，结论应保留为“近临界，尚未确认”。
