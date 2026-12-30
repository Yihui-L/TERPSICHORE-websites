# 数值流程与迭代收敛

TERPSICHORE-lyh2 先从给定平衡重构磁场和 Boozer 度规，再把扰动能量离散为矩阵，最后求本征对。这三步分别受**平衡分辨率、扰动离散、代数求解精度**限制。求解器退出只回答第三步的问题。

## 1. 对齐平衡与两套径向网格

用 \(s\) 表示归一化环向磁通；径向位置不是 \(\rho=\sqrt{s}\)。`ns` 个全网格点包含磁轴和边界，对应 `ni = ns - 1` 个等离子体单元。半网格量位于单元中心。

- 读入 VMEC 时，[平衡适配器](browse.html?file=terpsichore/equilibrium.py#L74)按有符号 \((m,x_n)\) 查找模式，不能假定普通谱和 Nyquist 谱顺序、长度一致。几何的缺失高频系数置零，Jacobian 使用其自身的谱。
- \(R,Z\) 是全网格量；Jacobian 和半网格剖面保留首项占位。读入计算后清除占位，**不把整个平衡统一插值到全网格**。压力在转换中乘 \(\mu_0\)，环向磁通导数使用程序要求的符号。
- DESC 入口通过 [VMECIO 导出](browse.html?file=terpsichore/equilibrium.py#L251)再进入同一数据通道。必要时对极向角原点作 \(\pi\) 平移，不能再手工反转旋转变换或环向模号。导出分辨率是独立的误差来源。

快速量纲检查是比较磁面积分体积和输入平衡的总体积。对均匀 \(s\) 网格及 VMEC 的 `vp` 定义，

\[
V=\frac{4\pi^2}{N_i}\sum_{i=1}^{N_i} v'_i .
\]

这个检查能发现部分网格、符号和归一化问题；它只涉及角向平均，无法单独验证所有非零谐波。

## 2. 重构磁场与场线坐标

[几何重构](browse.html?file=terpsichore/reconstruct.py#L50)利用轴附近的规则性：对极向模数 \(m\)，先考虑除去 \(s^{m/2}\) 后的平滑系数，再把几何插值到半网格。磁轴不能直接除以零，首单元对 \(m=0\) 和 \(m>0\) 分别处理。

每个半磁面上，程序把周期修正写成正弦级数，去掉常数规范自由度。记 `ftp`、`fpp` 为程序内部带符号的两项磁通导数，则场线势及其导数采用

\[
\Psi=F_t'\theta-F_p'\zeta+\lambda,\qquad
\lambda=\sum_{m,n}\lambda_{mn}\sin(m\theta-n\zeta).
\]

[λ 方程](browse.html?file=terpsichore/reconstruct.py#L110)利用谐波乘积的和差关系，通过二维 FFT 收集度规矩，并对各半磁面的线性系统作 Cholesky 分解。重复或混叠的基函数会破坏可逆性；此时应先核对角向网格、模式和 Jacobian 定向，不应靠任意添加对角项掩盖问题。

## 3. 从 VMEC 角到 Boozer 角

记 \(Q\) 为由磁场协变分量重建的周期修正，\(C_I,C_J\) 对应 `civ,cjv`，\(D=F_p'C_J-F_t'C_I\)。[映射公式](browse.html?file=terpsichore/boozer.py#L13)为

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

CPU 分块生成相位，复用同一余弦矩阵投影九个偶通道。选择 `runtime.device="cuda"` 时，[Warp 内核](browse.html?file=terpsichore/warp_mapping.py#L11)在每个磁面、每个谐波上分别归约九个余弦通道与一个正弦通道。双精度归约顺序不同，结果应比较物理量和误差界，不要求逐位一致。`warp-cpu` 用于核验内核，不代表 CPU 多线程加速。

### 度规和压力

[全网格重构](browse.html?file=terpsichore/boozer.py#L76)从半网格几何恢复节点值以计算径向导数。这是映射阶段的几何插值，与平衡文件转换不是同一操作。[磁 Jacobian](browse.html?file=terpsichore/boozer.py#L107)由 \(J_B=D/(\sigma B^2)\) 得到；另用几何导数求行列式，比较二者给出的微分体积。内部采用负 Jacobian 定向，不能对所有含 \(J_B\) 的式子自行取绝对值。

`physics.lpress=2` 使用压力剖面差分，其余路径按径向力平衡重构。`lcurrf=9` 由几何求 \(\sigma B_s\)；其他支持的电流路径采用[磁微分方程](browse.html?file=terpsichore/boozer.py#L194)。记 \(h=mF_p'-nF_t'\)，共振附近的因子为

\[
\frac{h}{h^2+\max(\mathrm{deltajp},10^{-16})(h+F_p')^2}.
\]

改变 `deltajp` 会改变共振附近的系数，不是单纯收紧迭代精度。局部 [Mercier 诊断](browse.html?file=terpsichore/boozer.py#L235)在零剪切等奇异条件下可能无定义；缺失值不能解释为零驱动或稳定。

## 4. 扰动离散与移位求解

位移使用独立的 Fourier 表。相乘后只有环向和或差为 \(N_\mathrm{FP}\) 整数倍的项能在平衡周期平均后保留。[投影器](browse.html?file=terpsichore/fourier.py#L65)在规则 Boozer 角网格上使用 FFT，随后[径向混合元](browse.html?file=terpsichore/elements.py#L117)逐单元组装势能矩阵 \(W\) 和动能矩阵 \(K\)。法向自由度位于节点，切向自由度位于单元中心。伪真空贡献势能但不增加惯性，因此不能直接假定 \(K\) 可逆。

设谱移位 \(\sigma_0=\texttt{iteration.al0}\)。对 \(Wx=\lambda Kx\)，Python 求解器利用

\[
(W-\sigma_0K)^{-1}Kx=\frac{x}{\lambda-\sigma_0}.
\]

[分块 LU 与 Arnoldi](browse.html?file=terpsichore/solver.py#L20)先消去各单元的中心变量，再分解剩余的节点分块三对角系统。迭代复用这些因子，不显式构造全局逆矩阵。即使 \(W,K\) 都对称，移位逆算子也不一定在欧氏内积下对称。这是采用一般 Arnoldi 的原因。迭代不会更新 VMEC 或 DESC 平衡，也不会自动枚举整个模族的负谱。

## 5. 怎样判断收敛

Python 路径从未移位的能量型重新计算 Rayleigh 商及相对残差：

\[
\lambda_R=\frac{x^T W x}{x^T K x},\qquad
\varepsilon=\frac{\|Wx-\lambda_R Kx\|_2}{\|Wx\|_2+|\lambda_R|\|Kx\|_2}.
\]

[验收逻辑](browse.html?file=terpsichore/solver.py#L72)要求能量有限、单元势能与矩阵二次型一致。只有动能为正、残差不超过输入阈值且 `modelk` 为 0 或 1 时才标为通过。对 2、3 路径的惯性投影仍需独立核对。接近零的本征值还应检查绝对残差，因为相对残差的分母也可能很小。

| 检查层次 | 应查什么 | 不能据此推出什么 |
| --- | --- | --- |
| 平衡与坐标 | 体积、映射权重、磁与几何 Jacobian、力平衡差 | 体积相同不保证每个 Fourier 模式准确 |
| 代数本征对 | 原问题残差 \(Wx-\lambda Kx\)、正动能、Rayleigh 商、能量积分 | 参考求解的 `epspam` 分量停机条件不等价于残差达标 |
| 离散与分支 | 径向网格、`nj/nk`、两张谱表、`ivac` 加密，比较归一化本征函数的重叠 | 单次小残差不证明离散收敛或全谱稳定 |
| 物理模型 | 壁距、动力学模型、压力与电流重构、去谐参数 | 改变物理条件后数值变近不能称为同参数复现 |

接近边缘稳定时，先固定物理模型，扫描多个移位并跟踪同一分支。若本征值符号随网格或截断变化，结论应保留为“近临界，尚未确认”。
