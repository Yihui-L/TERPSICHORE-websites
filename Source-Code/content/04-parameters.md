# 输入参数表

TERPSICHORE-lyh2 用一个 TOML 文件定义一次稳定性计算。**平衡文件提供背景，TOML 指定位移空间、能量模型、边界条件和数值求解方式。** 即使两次计算读入同一份平衡，改变后四项也可能得到不同的本征值。

建议复制完整的 [QAS3 输入](TERPSICHORE-lyh2/examples/qas3.toml) 或 [NCSX 输入](TERPSICHORE-lyh2/examples/ncsx.toml) 后修改。前者直接读取 `fort.18`，后者从 VMEC 的 `wout_ncsx_c09r00_fixed.nc` 开始。路径相对于 TOML 所在目录；示例文件与平衡数据要放在一起，或改写 `equilibrium.path`。下方是替换平衡入口的**局部示例**，不能单独运行：

```toml
[equilibrium]
format = "desc"
path = "equilibrium.h5"
surfaces = 128
mpol = 0
ntor = 0
```

`surfaces`、`mpol`、`ntor` 仅控制 DESC 导出，`0` 表示自动选择。切换到 `vmec` 或 `fort18` 时将三者都设为 `0` 或省略。换用不同平衡后仍要重新核对场周期、谱覆盖和壁面，不能只替换文件名。

## 九个输入分组

| 分组 | 决定什么 | 主要检查 |
| --- | --- | --- |
| `case` | 算例标识 | 1–8 个可打印 ASCII 字符 |
| `equilibrium` | 平衡文件与 DESC 导出分辨率 | 核对磁面数、场周期和有符号谱 |
| `spectrum` | Boozer 谐波与位移谐波 | 两张表的顺序、截断、对称性和模族 |
| `grid` | 角向积分、伪真空网格、兼容容量 | 谱加宽后同时检查积分网格与工作区 |
| `physics` | 动能与压力模型、电流重构、奇偶性 | 与对照问题的物理定义保持一致 |
| `boundary` | 外区几何与导体壁 | 按 `nowall` 确认尺度含义及单位 |
| `iteration` | 谱移位与参考迭代控制 | `al0` 也用于 Python 求解，其余迭代阈值需区分后端 |
| `runtime` | Python/参考求解、设备、残差、目标本征对数 | 改动后保留配置，并复核残差与分支 |
| `output` | 诊断阈值和兼容输出字段 | 显示阈值不负责截断本征谱 |

## 两张谱表怎么读

每行是字符串，左端为 `m=0`，向右每个字符增加一个极向模数。字符 `1` 表示选中，`0` 表示不选。行号由首行索引和顺序决定；示例中的 `# n = ...` 只是注释。设行索引为 \(k\)，相位写成 \(m\theta-n\zeta\)。

- `spectrum.boozer`：从 `nmin` 到 `nmax` 排列，每行固定 37 位。只遍历 `0:mm`，实际全环 \(n=kN_\mathrm{FP}\)。必须包含常数项和 \((1,0)\)，覆盖输入平衡的每个模式。
- `spectrum.displacement`：从 `nsmin` 到 `nsmax` 排列，每行固定 56 位。只遍历 `0:mms`，实际极向模数另加 `mpinit`，全环 \(n=kN_\mathrm{FP}/\mathrm{nsta}\)。`nsta` 为正且必须整除场周期数。

例如三场周期平衡取 `nsta=3` 时，位移表行 1 对应全环 `n=1`，而 Boozer 表行 1 对应 `n=3`。二者不能直接复制。位移表中多个谐波共同组成一个本征向量，不能把每行解释成独立的稳定性结论。

[谱检查](browse.html?file=terpsichore/config.py#L130)会根据实际选中的谐波计算去重后的和差项数，核对 `lssl` 和 `lssd`。它们是容量上限，不是需要人为拟合的物理参数。QAS3 的位移表选中 191 项，实际用到 553 个和差项；输入的 `lssd=1065` 是预留容量。

## 哪些值要重新决定

- **平衡给出的量**：磁面数、场周期、几何、旋转变换和压力剖面。VMEC 入口不依赖 `qonax` 重设旋转变换；这个兼容字段仍须填非零值。
- **研究者给出的量**：位移谱、奇偶性、`modelk`、电流与压力重构、外区和壁面。固定边界使用 `grid.ivac=0`；大于零时构造伪真空。它与 VMEC 生成平衡时是否允许边界移动是两个问题。
- **计算精度控制**：`runtime.residual_tolerance` 控制 Python 本征残差；参考路径的 `iteration.epspam` 控制归一化向量分量绝对幅值的变化。两者数值相同不表示精度相同。
- **可比性**：先保持平衡、两张谱表和物理选项一致，再改动后端或线程数。`runtime.postprocess` 控制主本征对的平行位移重构；不产生 RMU 不能据此判稳。

## 显示阈值与物理谱的区别

Python 输出中有两组布尔标记。更改它们的阈值不会改变本征值，也不会删除未标记的谐波。

- [active_boozer](browse.html?file=terpsichore/boozer.py#L102) 对应几何谐波 `mb,nb`。将等离子体内各半径处的 R、Z 与环向角偏移的傅里叶系数取绝对值，最大值超过 `rplmin` 则标记。不同量纲的系数共用这一显示阈值，不能把它当成几何误差或能量占比。
- [display_mask](browse.html?file=terpsichore/config.py#L379) 对应位移谐波。仅在 `lefcpl=1` 时启用。先用含外区的整组 X、Y 的欧氏范数作临时归一，再检查等离子体内整网格 X 和半网格 Y 的最大绝对值是否超过 `xplo`。不用去正则化后的 `xi_half`，也不更改存储的本征向量。

势能 W 与动能 K 的[角向投影](browse.html?file=terpsichore/fourier.py#L65)使用平衡场和位移表中两两谐波的和频、差频，并按场周期筛选非零积分项。它不使用这两组显示标记。要研究谱截断误差，请修改 `spectrum` 中的谱表并复核角向分辨率。

## 参数明细

表格来自程序直接读取的[参数字典](TERPSICHORE-lyh2/terpsichore/parameters.json)。标为“必填”的键即使仅用于兼容也不能删除。可选键省略时使用表中默认值；“推荐”是有条件的起点。拼写错误、非有限数和不兼容设置会在[输入校验](browse.html?file=terpsichore/config.py#L152)中被拒绝。
