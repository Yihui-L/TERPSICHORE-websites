# 输出文件与稳定性判读

先问两个问题：本征向量是否满足未移位的离散方程？这个离散问题是否代表要研究的平衡、壁面和扰动空间？`accepted` 主要回答前一个问题。后一个问题需要检查输入、模型适用性和收敛扫描。

## 从结果目录开始

`python -m terpsichore run case.toml -o runs/name` 完成后，先读 `results.json` 中的 `pairs`，再打开 `modes.npz`。第 \(j\) 个结果与模态数组的第 \(j\) 项对应，Python 下标从零开始。

| `pairs` 字段 | 应当怎样读 |
| --- | --- |
| `accepted` | 该离散本征对是否通过数值检查。`false` 不能直接翻译为“稳定”或“不稳定”。 |
| `eigenvalue` | 原方程的 Rayleigh 商 \(\lambda=W_P/W_K\)，不是输入的谱移位 `iteration.al0`。 |
| `ritz_value` | Python 求解器由移位反演算符的 Ritz 值 \(\mu\) 还原的 \(\sigma+1/\mu\)，与最终向量的 Rayleigh 商分别计算。 |
| `initial_residual`、`correction_steps` | Python 求解器修正前的相对残差、尝试评估的残差修正步数。只保留减小残差的候选解。 |
| `wp`、`wk` | \(z^T Wz\)、\(z^T Kz\)。Python 求解器对动能为正的向量归一化至 \(W_K=1\)。 |
| `wp_cells`、`cell_agreement` | 从各单元的局部矩阵独立累加势能；验收要求与 `wp` 的差不超过 `1e-5 × abs(wp)`，为零时要求两者均为零。 |
| `residual`、`defect` | 原方程的相对残差和绝对缺陷范数。两者都与迭代次数不同。 |
| `growth` | 带符号的归一化增长率指标；不能直接作为每秒增长率。 |
| `dominant_mn` | 等离子体内 `xi_half` 绝对峰值最大的谐波，按实际 \(m,n\) 给出；无径向投影时为 `null`。 |

### 本征对与迭代收敛

在 `timing` 查看 `factorization` 和 `krylov_method`。用 `krylov_seconds` 比较迭代耗时；Lanczos 路径的兼容字段 `arnoldi_seconds` 为零。多对且动能为正的 MODELK 0/1 还给出 `min_kinetic_gram` 和 `independent`。后者为假表示近线性相关，整组不得计为多个独立解。

设 \(r=Wz-\lambda Kz\)，程序以 \(\lVert r\rVert_2\) 作为绝对缺陷，以

\[
\epsilon=\frac{\lVert Wz-\lambda Kz\rVert_2}
{\lVert Wz\rVert_2+|\lambda|\lVert Kz\rVert_2}
\]

作为相对残差。求解器先用单元能量和矩阵二次型相互核对，再检查动能为正、残差不超过 `runtime.residual_tolerance`，并限制在 `modelk=0,1` 才接受结果。`modelk=2,3` 即使得到实数特征值，也只用于研究惯性投影的数值行为。[检查实现](browse.html?file=terpsichore/solver.py#L135)

`iteration.al0` 选择谱中关注的区域。移位反演把最靠近该点的有限特征值放大，故首个返回结果未必是最负的特征值。对接近零的分支，分母也可能很小；如果相对残差较大而绝对缺陷很小，应结合网格扫描判断，不宜放宽阈值后直接下结论。[残差修正](browse.html?file=terpsichore/solver.py#L187) · [移位反演与排序](browse.html?file=terpsichore/solver.py#L253)

`runtime.solver="python"` 使用固定种子生成初始向量。对照求解器 `reference` 的反迭代采用随机初值，并按归一化后 \(X,Y\) 各分量绝对幅值的变化量判停。它的 `iteration.epspam` 和上式 \(\epsilon\) 是两种判据，不能直接对比数值。即使输入完全相同，参考迭代次数也可能不同。应比较同一分支的形状和未移位残差。[Python 初值](browse.html?file=terpsichore/solver.py#L280) · [参考初值](browse.html?file=native/srcs/pamera_block_24.f#L847) · [参考判停](browse.html?file=native/srcs/pamera_block_24.f#L2304)

### 正负号与归一化

计算采用

\[
g=-\operatorname{sign}(\lambda)\sqrt{\frac{|\lambda|}{W_{\rm Alf}}},\qquad
W_{\rm Alf}=\frac{(2\pi)^3 R_{00,\rm edge}\,(B^2)_{00,\rm edge}}{V}.
\]

\(V\) 是等离子体体积，边缘量取最外等离子体半网格上的零次 Boozer 系数。这个归一化不等价于对任意实验密度剖面求得的物理频率。

- \(\lambda<0\) 且 `growth` 为正：若本征对通过检查且模型适用，这一分支存在理想不稳定性。
- \(\lambda>0\) 且 `growth` 为负：该分支为振荡解；负号是文件约定，不代表耗散阻尼。
- 当 \(\lambda\) 接近零，且改动网格、截断或输入精度就改变符号时，应报告为临界附近、符号尚未确定。

参考日志中的 `NUMBER OF NEGATIVE EIGENVALUES` 统计的是 \(W-\sigma K\) 消元时的负主元数。以 \(\sigma=-0.005\) 为例，若一支满足 \(\lambda=-7.7\times10^{-7}\)、\(W_K>0\)，则它在移位矩阵上的二次型为 \((\lambda-\sigma)W_K>0\)。所以负主元计数为零与输出负的 Rayleigh 商并不矛盾，也不能由零计数判定整个模族稳定。[参考移位](browse.html?file=native/srcs/pamera_block_24.f#L767) · [计数位置](browse.html?file=native/srcs/pamera_block_24.f#L575)

## 如何读取模态数组

记等离子体单元数为 \(N_I\)，总单元数为 \(N=N_I+\mathrm{ivac}\)，谐波数为 \(M\)，返回的本征对数为 \(P\)。\(s=1\) 为等离子体边缘；\(s>1\) 只是伪真空的延拓坐标。

| `modes.npz` 数组 | 网格或维度 | 含义 |
| --- | --- | --- |
| `s` | \(N+1\) 个节点 | 整网格。等离子体中为归一化环向磁通，不是 \(\sqrt{s}\)。 |
| `m`、`n`、`ql` | 各 \(M\) 项 | 实际极向数、有符号全环向数、轴正则化指数。只有 \(m=1\) 使用 `physics.qn`。 |
| `iota`、`pressure` | \(N_I\) 个单元中心 | 旋转变换和输入压强；NetCDF 转换后的压强是 \(\mu_0 p\)，不是 Pa。 |
| `glm` | 启用时 \(N_I\times4\) | [局部 Mercier 诊断](browse.html?file=terpsichore/boozer.py#L277)，前两列为 Kruskal–Oberman，后两列为非相互作用模型。无定义的项为 NaN，不等于全局本征值。 |
| `xi` | \(P\times(N+1)\times M\) | 含轴和最外边界的正则化 \(X\)。 |
| `eta` | \(P\times N\times M\) | 单元中心的 \(Y\)，可能包含伪真空。 |
| `xi_half` | \(P\times N_I\times M\) | 插值到等离子体半网格并去掉正则化的位移系数。 |
| `wpsi` | \(P\times N\) | 径向势能贡献，积分时必须恢复单元权重。 |
| `display_mask` | \(P\times M\) | 用于绘图的位移阈值标记，不裁减本征问题。 |
| `mb`、`nb`、`active_boozer` | 每个 Boozer 谐波一项 | 几何谱模号以及超过幅度阈值的标记；未标记项并未从投影中删除。 |
| `equiv`、`equi` | 各 \(N_I-1\) 项 | VMEC、Boozer 表示下内节点的归一化力平衡偏差，区别于本征方程残差。 |
| `angular_weight_mean`、`glm_valid` | 分别为 \(N_I\)、\(N_I\times4\) | 角坐标变换的平均权重、四列 Mercier 诊断各自的有效性标记。 |

对同一个谐波，令 \(s_{i+1/2}=(s_i+s_{i+1})/2\)，则

\[
\xi_{i+1/2}=\frac{X_i+X_{i+1}}{2s_{i+1/2}^{q_l}},\qquad
W_P=N_I\sum_{i=0}^{N-1}(s_{i+1}-s_i)\,\mathrm{wpsi}_i .
\]

第一式解释了为何不应在轴点直接除以 \(s^{q_l}\)；第二式说明加密真空层后直接求和会出错。求单元势能时保留位移之间的交叉项，所以某处 `wpsi` 为负不等于该磁面上有一个独立的不稳定本征模。[半网格位移与能量回算](browse.html?file=terpsichore/matrix.py#L134)

启用 `runtime.postprocess` 后，首个本征对还可能带有 `rmu` 和 `rmu_regularized`。若返回多对且平行位移可用，`rmu_all` 第一维按本征对排序，`rmu` 等于第一项。各对共用共振掩码。它们只覆盖等离子体。平行响应的分母为 \(mF'_P-nF'_T\)，其绝对值小于 \(10^{-12}\) 时替换成正的 \(10^{-12}\)。被标记点的尖峰不能解释为已分辨的物理发散。`modelk=1` 跳过该重构，压强导数或环向磁通导数为零时也可能没有有效数组。缺失不等于平行位移为零。[平行位移重构](browse.html?file=terpsichore/parallel_displacement.py#L9)

## 用 Python 交叉检查

下面的示例同时检查主导谐波与势能。运行位置为含 `runs/` 的目录。势能分区分别累计到最后一个等离子体单元和其外的所有伪真空单元。

```python
import json
from pathlib import Path
import numpy as np

folder = Path("runs/name")
pairs = json.loads((folder / "results.json").read_text())["pairs"]
with np.load(folder / "modes.npz", allow_pickle=False) as a:
    ni = a["iota"].size
    s = a["s"]
    sh = 0.5 * (s[1:] + s[:-1])
    for j, pair in enumerate(pairs):
        xi = a["xi_half"][j]
        i, k = np.unravel_index(np.argmax(abs(xi)), xi.shape)
        dwp = ni * np.diff(s) * a["wpsi"][j]
        print(j, pair["accepted"], pair["residual"], pair["eigenvalue"])
        print("m, n, s_peak:", a["m"][k], a["n"][k], sh[i])
        print("plasma, vacuum, total:", dwp[:ni].sum(), dwp[ni:].sum(), dwp.sum())
        print("energy difference:", dwp.sum() - pair["wp"])
```

### 如何判断两次计算是否追踪同一分支

1. 核对平衡来源、体积、半网格旋转变换与压强；确认两张模式表、周期性、奇偶性、壁距和响应模型相同。
2. 比较 `xi_half` 与 `eta` 的径向形状、节点和主要谐波比例。每幅图采用共同幅值尺度，避免逐谐波归一化。实向量整体翻号不改变物理。
3. 用相邻移位和更宽的谱窗口寻找相同结构。近简并时向量可能在子空间内旋转，应比较一组向量张成的空间。
4. 分开加密平衡径向网格、角积分网格、Boozer 谱、扰动谱和真空网格。记录本征值、残差及势能分区如何变化。数值复现不能代替壁面几何、平衡质量和惯性模型的物理核查。
