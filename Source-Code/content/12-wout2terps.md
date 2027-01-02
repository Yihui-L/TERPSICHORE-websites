# wout2terps：平衡转换与校验

`TERPSICHORE-lyh2` 2.2.1 通过 [Python 读取器](browse.html?file=terpsichore/equilibrium.py#L357)直接传递平衡数组。正常计算只运行 `python -m terpsichore run case.toml -o runs/case`，无需单独调用转换器。平衡给出几何与剖面；扰动模族、壁面和谱移位仍由用户在 [TOML](parameters.html) 中指定。

## 直接读入与兼容导出

| 入口 | 如何传给求解器 | 保存哪些中间文件 |
| --- | --- | --- |
| Python `run`，`vmec` 或 `vmec852` | 直接解析数组，不经过固定列舍入 | 无 |
| Python `run`，`desc` | 临时导出 VMEC 表示，读入后通过同一数组接口传递 | 临时文件自动清理 |
| Python `run`，`fort18` | [读取旧记录](browse.html?file=terpsichore/equilibrium.py#L334)，精度受原文件限制 | 不复制原平衡 |
| `prepare` 或 `run --solver reference` | [兼容导出](browse.html?file=terpsichore/equilibrium.py#L378)；前者到此结束，后者继续求解 | 保留 `fort.18`、`terpsichore_input`；DESC 还保留 `desc_wout.nc` |

检查 `preparation.json` 时，`source_sha256` 对应输入平衡。Python 直读记录 `transfer="memory"`，已有固定列平衡则记录 `"legacy"`。前者表示求解器接收数组，并不表示 DESC 从未用过临时文件。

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

[DESC 适配器](browse.html?file=terpsichore/equilibrium.py#L263)在独立的 CPU 进程调用 [DESC 官方 VMECIO.save](https://desc-docs.readthedocs.io/en/stable/_api/vmec/VMECIO/desc.vmec.VMECIO.save.html)，写出临时 `desc_wout.nc`。这是对原平衡的采样与谱表示变换，不会调用 VMEC 重新求平衡。可核对 `desc_version`、`wout_sha256` 和 `theta_shift_pi`，分别确认 DESC 版本、导出文件及极向角原点调整。

| TOML 参数 | 取 0 的含义 | 显式指定时的约束 |
| --- | --- | --- |
| `surfaces` | 128 个全网格面，含轴和边界 | 5–997；等间隔的是归一化环向磁通 \(s=\rho^2\)，不是 \(\rho\) |
| `mpol` | DESC 的 \(M+4\) | 派生量的 Nyquist 最大极向模数，至少覆盖 \(M\)，不超过 36 |
| `ntor` | 三维平衡取 \(N+2\)，轴对称取 0 | 每场周期 Nyquist 最大环向模数，至少覆盖 \(N\)，不超过 30；轴对称保持 0 |

这里的 `mpol`、`ntor` 不改动 DESC 几何谱，也不同于 `spectrum.mm`、`spectrum.mms`。例如 \(M=12,N=8\) 时，默认导出上限是 \(16,10\)。即使模式数足够，也要逐项检查 Boozer 表是否包含实际的有符号模式。对于 `vmec`、`vmec852` 和 `fort18`，上述三个导出参数均保留为 0。

### 极向角与方向约定

导出前，程序在 \(\zeta=0\) 比较边界 \(\theta=0\) 的大半径与磁轴大半径。若该点在内侧，调用 `flip_theta`，将极向坐标原点平移 \(\pi\) 后再次检查。这个操作会同时改变奇数 \(m\) 的多个谱系数，不是改变磁场螺旋度。`theta_shift_pi` 记录是否实施了平移。

DESC 到 VMEC 的坐标手征变换由 `VMECIO.save` 处理。转换器不再翻转 `iotas` 或 `xn`。导出成功不等于平衡已收敛；需回到原 DESC 解检查力平衡误差，并为派生量做分辨率扫描。

## VMEC 数据怎样进入重构

### 同名 NetCDF 文件并不一定是同一平衡

两份 NCSX 文件都叫 `wout_ncsx_c09r00_fixed.nc`，都选 `format="vmec"`。程序按变量和数组维度读取，能识别时把文件内部的 `version_` 记作 `wout_version`，它不是 STELLOPT 的发布号。[读取与检查](browse.html?file=terpsichore/equilibrium.py#L97)要求仿星器对称，若文件提供 `ier_flag`，则要求为 0。

| NCSX 来源 | 文件版本 | 普通谱 / Nyquist 谱 | 直接读入后 CPU 的势能 / 动能 |
| --- | ---: | ---: | ---: |
| [教程文件](../EX-NCSX-official/wout_ncsx_c09r00_fixed.nc) | 8.47 | 137 / 137 | −1.1574837361e−6 |
| [VMEC2000 重算文件](../EX-NCSX-official/vmec9/wout_ncsx_c09r00_fixed.nc) | 9.0 | 137 / 479 | −5.6937128787e−7 |

两份平衡的几何谱与旋转变换也有差异，不能把表中差值归为 Nyquist 项数或文件格式的影响。隔离格式误差，要把**同一份平衡**直接读入和经固定列导出再读入：上述两例的 CPU 本征值相对差分别约为 5.47e−9、1.10e−8。详见 [NCSX 算例](../EX-NCSX-official/index.html)。

### QAS3 的 VMEC 8.52 文本

使用 [QAS3 的原始文本](../EX-QAS3-official/wout_QAS3_fx_cur75_bench.txt) 时指定 `format="vmec852"`。[专用解析器](browse.html?file=terpsichore/vmec852.py#L11)要求版本头为 8.52、对称、正常结束、`nbsets=0`、`signgs=-1`，并核对记录宽度。它跳过全网格剖面，从后续十列半网格记录中按从 1 起算的第 1、2、3、5、8 列提取剖面。其他文本布局不能靠改扩展名或版本头兼容。

### 模式配对与相位

`xm,xn` 描述几何谱，`xm_nyq,xn_nyq` 描述 Jacobian 谱，两者长度和排列可以不同。转换器按完整的 \((m,n)\) [一一配对](browse.html?file=terpsichore/equilibrium.py#L129)：普通模式必须全部找到，Nyquist 表中没有对应几何项的槽位只把 \(R,Z\) 补零，保留 Jacobian。兼容导出头部的 `MPNT` 取 NetCDF 的 `mnmax_nyq`，不是 `mnmax`。

平衡的实空间展开使用

\[
 R=\sum_{m,n}R_{mn}\cos(m\theta-n\zeta),\qquad
 Z=\sum_{m,n}Z_{mn}\sin(m\theta-n\zeta).
\]

这里的 \(n\) 是带符号的全环 `xn`。例如 `NFP=3`、`xn=-6` 时，Boozer 表中的行号是 \(-2\)，相位为 \(m\theta+6\zeta\)。不可再对 `xn` 整体取负。读取后，[几何重构](browse.html?file=terpsichore/reconstruct.py#L62)按边界 \(Z_{1,0}\) 的符号同步调整 \(Z\) 与 Jacobian 的方向，这是独立的坐标处理。

2.2.1 在重构前为 \(R,Z\) 与 Jacobian 取独立工作数组。即使调用者直接传入各通道分别连续存储的内存平衡，轴正则化和定向也不会改写原始系数。[方向保持测试](browse.html?file=tests/test_reconstruct.py#L16)

### 混合径向网格和单位

设 `NI = NS - 1`。转换器不做半网格到全网格插值。数组位置按 Python 从 0 起算。

| 数据 | 径向位置 | 内部表示与使用 |
| --- | --- | --- |
| `rmnc, zmns` | 全网格 \(s_i=i/\mathrm{NI}\) | 几何单位 m；保留全网格。求解时才按 \(s^{m/2}\) 的近轴行为[插到单元中心](browse.html?file=terpsichore/reconstruct.py#L52) |
| `gmnc` | 首行是轴占位，随后为 `NI` 个半网格面 | 原样传递，计算时使用有效半网格 |
| `iotas, mass, pres, phips, vp` | 同样保留首项零占位 | 依次存储 `iotas, mass, μ₀ pres, −phips, vp`；NetCDF 的 `pres` 输入单位为 Pa |
| 辅助谱 | 各径向面、各模式 | 各向同性转换中，只有零模的 `sigc=tauc=1`；其余为零 |

[剖面转换](browse.html?file=terpsichore/equilibrium.py#L151)采用 \(\mu_0=4\pi\times10^{-7}\) 的程序约定。读取剖面后，`FTP = −phips`，`FPP = iotas × FTP`。`wout` 中的全网格 `iotaf` 不是这一项的数据源。若 NetCDF 缺少 `itfsq` 或 `niter`，仅在兼容头部用 0 占位并在 `missing_counters` 中记录；不补造物理量。

## 如何排查转换偏差

1. **检查维度**：NetCDF 的 `rmnc, zmns, gmnc` 应当先径向、后 Fourier 模式。即使两维长度相等，[读取器](browse.html?file=terpsichore/equilibrium.py#L137)也按维度标识核对：径向维跟随 `vp`，几何谱维跟随 `xm`，Jacobian 谱维跟随 `xm_nyq`。模式须唯一，\(n\) 能被 `NFP` 整除。超出实现上限会报错，不截断。
2. **检查半网格**：轴占位应为零，真实半网格的 `vp` 为正，\(|g_{00}|=v_p\)。若提供 `signgs`，还须为 ±1 且每个真实半网格面满足 \(\mathrm{signgs}\,g_{00}>0\)。[定向检查](browse.html?file=terpsichore/equilibrium.py#L49)在几何重构之前完成；单看体积无法发现整体反号。使用原始半网格数据计算

\[
 V_{\mathrm{mesh}}=\frac{4\pi^2}{\mathrm{NS}-1}
 \sum_{i=1}^{\mathrm{NS}-1} v_p[i].
\]

3. **检查体积**：与 NetCDF 的 `volume_p` 或 QAS3 文本中的参考体积相比，相对差不得超过 \(10^{-5}\)。超差时先检查输入量是否已做半到全插值；DESC 导出还需加密径向面复核。不要人为缩放 `vp` 来消除差异。
4. **仅在兼容导出时检查固定列**：[逐字段回读](browse.html?file=terpsichore/equilibrium.py#L201)临时文件，核对头部、模式、几何、辅助量、剖面及文件末尾。记录数应为 `1 + NS × (2 × MPNT + 1)`。例如 VMEC 9.0 的 NCSX 有 49 个磁面和 479 个 Nyquist 项，导出 46,992 条记录。旧格式的字段宽度限制不等于直接读入的精度限制。

直接读取已有 `fort.18` 时没有原始 `volume_p` 可供外部核对。文件内的一致性只说明记录和部分不变量通过检查，不能单独确认坐标变换、物理平衡或本征解正确。可进一步查看[混合网格与单位](browse.html?file=tests/test_equilibrium.py#L51)、[数组精度](browse.html?file=tests/test_equilibrium.py#L138)、[QAS3 旧记录对照](browse.html?file=tests/test_equilibrium.py#L222)和[重构方程的实空间积分对照](browse.html?file=tests/test_reconstruct.py#L48)。
