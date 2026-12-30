# wout2terps：平衡转换与校验

`TERPSICHORE-lyh2` 将转换功能放在 Python 模块 [equilibrium.py](browse.html?file=terpsichore/equilibrium.py#L1) 中。`prepare` 只准备输入，`run` 包含同一准备步骤。两者都从 TOML 读取稳定性设置，不会根据一份 `wout` 猜测模族、壁面或求解器移位。

## DESC 如何进入相同的计算链

只接受可信来源的 DESC HDF5 平衡，不反序列化 pickle。若输入是 `EquilibriaFamily`，程序选最后一个成员；需要检查中间态时，先在 DESC 中单独保存该平衡。当前导出要求仿星器对称、各向同性。

下面是替换算例中 `[equilibrium]` 的示例，其余 TOML 参数组仍需按目标平衡配置。

```toml
[equilibrium]
format = "desc"
path = "equilibrium.h5"
surfaces = 128
mpol = 0
ntor = 0
```

[DESC 适配器](browse.html?file=terpsichore/equilibrium.py#L239)调用 [DESC 官方 VMECIO.save](https://desc-docs.readthedocs.io/en/stable/_api/vmec/VMECIO/desc.vmec.VMECIO.save.html)，写出 `desc_wout.nc`。这是对原平衡的采样与谱表示变换，不会调用 VMEC 重新求平衡。

| TOML 参数 | 取 0 的含义 | 显式指定时的约束 |
| --- | --- | --- |
| `surfaces` | 128 个全网格面，含轴和边界 | 5–997；等间隔的是归一化环向磁通 \(s=\rho^2\)，不是 \(\rho\) |
| `mpol` | DESC 的 \(M+4\) | 派生量的 Nyquist 最大极向模数，至少覆盖 \(M\)，不超过 36 |
| `ntor` | 三维平衡取 \(N+2\)，轴对称取 0 | 每场周期 Nyquist 最大环向模数，至少覆盖 \(N\)，不超过 30；轴对称保持 0 |

这里的 `mpol`、`ntor` 不改动 DESC 几何谱，也不同于 `spectrum.mm`、`spectrum.mms`。例如 \(M=12,N=8\) 时，默认导出上限是 \(16,10\)。即使模式数足够，也要逐项检查 Boozer 表是否包含实际的有符号模式。对于 `vmec` 和 `fort18`，上述三个导出参数均保留为 0。

### 极向角与方向约定

导出前，程序在 \(\zeta=0\) 比较边界 \(\theta=0\) 的大半径与磁轴大半径。若该点在内侧，调用 `flip_theta`，将极向坐标原点平移 \(\pi\) 后再次检查。这个操作会同时改变奇数 \(m\) 的多个谱系数，不是改变磁场螺旋度。`theta_shift_pi` 记录是否实施了平移。

DESC 到 VMEC 的坐标手征变换由 `VMECIO.save` 处理。转换器不再翻转 `iotas` 或 `xn`。导出成功不等于平衡已收敛；需回到原 DESC 解检查力平衡误差，并为派生量做分辨率扫描。

## VMEC 数据怎样写入 fort.18

### 模式配对与相位

`xm,xn` 描述几何谱，`xm_nyq,xn_nyq` 描述 Jacobian 谱，两者长度和排列可以不同。转换器按完整的 \((m,n)\) [一一配对](browse.html?file=terpsichore/equilibrium.py#L108)：普通模式必须全部找到，Nyquist 表中没有对应几何项的槽位只把 \(R,Z\) 补零，保留 Jacobian。头部 `MPNT` 取 `mnmax_nyq`，不是 `mnmax`。

平衡的实空间展开使用

\[
 R=\sum_{m,n}R_{mn}\cos(m\theta-n\zeta),\qquad
 Z=\sum_{m,n}Z_{mn}\sin(m\theta-n\zeta).
\]

这里的 \(n\) 是带符号的全环 `xn`。例如 `NFP=3`、`xn=-6` 时，Boozer 表中的行号是 \(-2\)，相位为 \(m\theta+6\zeta\)。不可再对 `xn` 整体取负。读取后，[几何重构](browse.html?file=terpsichore/reconstruct.py#L61)按边界 \(Z_{1,0}\) 的符号同步调整 \(Z\) 与 Jacobian 的方向，这是独立的坐标处理。

### 混合径向网格和单位

设 `NI = NS - 1`。转换器不做半网格到全网格插值。数组位置按 Python 从 0 起算。

| 数据 | 径向位置 | 写出与使用 |
| --- | --- | --- |
| `rmnc, zmns` | 全网格 \(s_i=i/\mathrm{NI}\) | 几何单位 m；保留全网格。求解时才按 \(s^{m/2}\) 的近轴行为[插到单元中心](browse.html?file=terpsichore/reconstruct.py#L51) |
| `gmnc` | 首行是轴占位，随后为 `NI` 个半网格面 | 原样写入，计算时使用有效半网格 |
| `iotas, mass, pres, phips, vp` | 同样保留首项零占位 | 依次写 `iotas, mass, μ₀ pres, −phips, vp`；`pres` 输入单位为 Pa |
| 辅助谱 | 随每个模式写一行 | 各向同性转换中，只有零模的 `sigc=tauc=1`；其余为零 |

[写出代码](browse.html?file=terpsichore/equilibrium.py#L123)采用 \(\mu_0=4\pi\times10^{-7}\) 的程序约定。读取剖面后，`FTP = −phips`，`FPP = iotas × FTP`。`wout` 中的全网格 `iotaf` 不是这一项的数据源。若缺少 `itfsq` 或 `niter`，仅在头部用 0 占位并在 `missing_counters` 中记录；不补造物理量。

## 如何排查转换偏差

1. **读取前**：检查仿星器对称性、变量维数、缺失值、模式唯一性以及 \(n\) 能否被 `NFP` 整除。模式超出实现上限会报错，不截断。
2. **检查半网格**：轴占位应为零，真实半网格的 `vp` 为正，\(|g_{00}|=v_p\)。使用原始半网格数据计算

\[
 V_{\mathrm{mesh}}=\frac{4\pi^2}{\mathrm{NS}-1}
 \sum_{i=1}^{\mathrm{NS}-1} v_p[i].
\]

3. **检查体积**：来自 NetCDF 时，要求上述结果与 `volume_p` 的相对差不超过 \(10^{-5}\)。超差时先检查输入量是否已做半到全插值；DESC 导出还需加密径向面复核。不要人为缩放 `vp` 来消除差异。
4. **检查固定列文件**：[逐字段回读](browse.html?file=terpsichore/equilibrium.py#L177)临时文件，核对头部、模式、几何、辅助量、剖面及文件末尾。记录数应为 `1 + NS × (2 × MPNT + 1)`。全部通过才替换目标文件。

直接读取已有 `fort.18` 时没有原始 `volume_p` 可供外部核对。文件内的一致性只说明记录和部分不变量通过检查，不能单独确认坐标变换、物理平衡或本征解正确。可进一步查看[独立转换测试](browse.html?file=tests/test_equilibrium.py#L50)和[重构方程的实空间积分对照](browse.html?file=tests/test_reconstruct.py#L24)。
