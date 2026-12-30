# 输入、处理与输出

`TERPSICHORE-lyh2` 在给定的三维平衡上求解理想 MHD 线性本征问题。一次计算需要**一个平衡结果和一份完整的 TOML 配置**。平衡决定几何和剖面；你要检验的扰动模族、边界条件、动能模型和目标谱区间由配置决定。

## 输入：先选平衡，再选稳定性问题

先复制 [NCSX 配置](browse.html?file=examples/ncsx.toml#L1) 或 [QAS3 配置](browse.html?file=examples/qas3.toml#L1) 为 `case.toml`，再按实际问题修改。以下三种入口任选一种；`equilibrium.path` 相对于 **TOML 所在目录** 解析，而不是当前终端目录。

| `equilibrium.format` | `equilibrium.path` 指向 | 处理方式 |
| --- | --- | --- |
| `"vmec"` | VMEC2000 的 `wout_*.nc` | 读取几何谱、Jacobian 和半网格剖面，写出并回读 `fort.18` |
| `"desc"` | 可信的 DESC 平衡 HDF5 | 取单个平衡或续算序列的最后一个平衡，导出 `desc_wout.nc` 后进入相同转换流程 |
| `"fort18"` | 已有的固定列 `fort.18` | 检查记录、模式及混合网格，保留文件原始字节 |

例如，使用 VMEC 结果时只替换下面这段；其他组仍需保留。VMEC 的 `input.*` 或 DESC 的求解输入文件不能代替已求得的平衡。

```toml
[equilibrium]
format = "vmec"
path = "wout_case.nc"
```

开始前核对以下三组条件。完整定义见[输入参数表](parameters.html)及[输入校验代码](browse.html?file=terpsichore/config.py#L152)。

- **谱与网格**：`spectrum.boozer` 要覆盖平衡的 Nyquist 模式；`spectrum.displacement` 选择允许耦合的位移谐波。`nsta` 必须整除平衡场周期数 `NFP`。将配置移植到其他装置时不能只改文件名。
- **物理问题**：`physics` 选择动能形式、电流与压力处理。`grid.ivac = 0` 表示固定等离子体边界；大于零时按 `boundary` 构造伪真空和壁面，等离子体边界可以位移。VMEC 的 `LFREEB` 不替你做这一选择。伪真空并非给定线圈外场的重建，不读取 `mgrid`。
- **谱搜索与计算资源**：`iteration.al0` 指定移位。`runtime` 选择求解器、计算设备、线程数和残差容限。先用 `solver = "python"`、`device = "cpu"` 建立对照，再只改变设备，其他设置保持一致。

## 处理：从平衡数据到本征解

准备和求解可以分开检查。下面两条命令各自从同一份配置出发，用不同的新目录保存产物。确认输入后可直接执行第二条。

```bash
python -m terpsichore prepare case.toml -o runs/check
python -m terpsichore run case.toml -o runs/name
```

1. [平衡转换](browse.html?file=terpsichore/equilibrium.py#L298)保留全网格几何与半网格剖面。先检查周期数、径向面数、模式覆盖和体积，详见[平衡转换与校验](wout2terps.html)。
2. [平衡重构](browse.html?file=terpsichore/reconstruct.py#L175)在每个半网格面上求解周期函数 \(\lambda\)，重构磁场，再[映射到 Boozer 坐标](browse.html?file=terpsichore/boozer.py#L13)。如有外区，按选定模型把界面延拓到壁面。
3. [扰动谱与 Fourier 积分](browse.html?file=terpsichore/fourier.py#L52)给出同一模族内的耦合项。[径向有限元](browse.html?file=terpsichore/elements.py#L117)据此组装势能矩阵 \(W\) 和动能矩阵 \(K\)，求解 \(W x=\omega^2 K x\)。
4. 用同一支本征向量[独立回算能量](browse.html?file=terpsichore/matrix.py#L137)，检查残差和动能符号。切换设备时还要检查本征值与模结构是否与 CPU 对照一致。

## 输出：如何验收一次运行

| 阶段 | 文件 | 首先检查什么 |
| --- | --- | --- |
| 准备 | `config.toml`、`terpsichore_input` | 本次采用的配置与固定列对照输入；修改源 TOML 后重新运行 |
| 准备 | `fort.18`、仅 DESC 路径的 `desc_wout.nc` | 实际读入的平衡；复核坐标、分辨率和剖面 |
| 准备 | `preparation.json` | 平衡来源摘要、模式数、体积与转换校验信息 |
| Python 求解 | `results.json` | 本征值、收敛信息和能量诊断 |
| Python 求解 | `modes.npz` | 模态及径向数据，用于辨认同一物理分支 |

输入校验通过不能证明平衡力残差足够小。求得一个低残差本征对，也不能证明整个模族稳定。判稳前还要固定物理设置，依次加密径向网格、角向积分网格与谱截断，跟踪同一分支。参见[输出与结果判读](results.html)。
