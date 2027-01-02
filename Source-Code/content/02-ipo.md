# 输入、处理与输出

`TERPSICHORE-lyh2` 2.2.1 的 Python 求解只需**一个平衡结果和一份完整的 TOML 配置**。直接执行 `run`，无需先转换或提供 `fort.18`。平衡决定几何和剖面；要检验的扰动模族、边界条件、动能模型和目标谱区间由配置决定。

## 输入：先选平衡，再选稳定性问题

按[安装说明](build.html)下载配套的配置与平衡，或复制 [NCSX 配置](browse.html?file=examples/ncsx.toml#L1)、[QAS3 配置](browse.html?file=examples/qas3.toml#L1)或 [DESC 配置](browse.html?file=examples/desc.toml#L1) 为 `case.toml` 后修改。`equilibrium.path` 相对于 **TOML 所在目录** 解析，`-o` 的相对路径则从执行命令的目录起算。

| `equilibrium.format` | `equilibrium.path` 指向 | 处理方式 |
| --- | --- | --- |
| `"vmec"` | VMEC2000 的 `wout_*.nc` | 读取普通谱、Nyquist 谱与剖面，直接传递数组；已验证 NCSX 8.47 和 9.0 文件 |
| `"vmec852"` | QAS3 的 VMEC 8.52 文本 `wout_QAS3_fx_cur75_bench.txt` | 按特定记录布局读取，不通用于其他文本版本 |
| `"desc"` | 可信的 DESC 平衡 HDF5 | 单个平衡或续算序列的末项；在独立 CPU 进程导出临时 VMEC NetCDF，读取后清理 |
| `"fort18"` | 已有的固定列 `fort.18` | 向后兼容；校验并读取原文件，Python 求解不复制它 |

例如，使用 VMEC 结果时只替换下面这段；其他组仍需保留。VMEC 的 `input.*` 或 DESC 的求解输入文件不能代替已求得的平衡。

```toml
[equilibrium]
format = "vmec"
path = "wout_case.nc"
```

开始前核对以下三组条件。完整定义见[输入参数表](parameters.html)及[输入校验代码](browse.html?file=terpsichore/config.py#L179)。

- **谱与网格**：`spectrum.boozer` 要覆盖平衡的 Nyquist 模式；`spectrum.displacement` 选择允许耦合的位移谐波。`nsta` 必须整除平衡场周期数 `NFP`。将配置移植到其他装置时不能只改文件名。
- **物理问题**：`physics` 选择动能形式、电流与压力处理。`grid.ivac = 0` 表示固定等离子体边界；大于零时按 `boundary` 构造伪真空和壁面，等离子体边界可以位移。VMEC 的 `LFREEB` 不替你做这一选择。伪真空并非给定线圈外场的重建，不读取 `mgrid`。
- **谱搜索与计算资源**：`iteration.al0` 指定移位。`runtime` 选择求解器、计算设备、线程数和残差容限。先用 `solver = "python"`、`device = "cpu"` 建立对照，再只改变设备，其他设置保持一致。

## 处理：从平衡数据到本征解

选择一个尚不存在的输出目录。[默认 Python 路径](browse.html?file=terpsichore/pipeline.py#L105)将内存中的平衡数组直接交给求解器。

```bash
python -m terpsichore run case.toml -o runs/name
```

1. [读取平衡](browse.html?file=terpsichore/equilibrium.py#L357)时保留全网格几何与半网格剖面。先检查周期数、径向面数、模式覆盖和体积，详见[平衡转换与校验](wout2terps.html)。
2. [平衡重构](browse.html?file=terpsichore/reconstruct.py#L200)在每个半网格面上求解周期函数 \(\lambda\)，重构磁场，再[映射到 Boozer 坐标](browse.html?file=terpsichore/boozer.py#L15)。如有外区，按选定模型把界面延拓到壁面。
3. [扰动谱与 Fourier 积分](browse.html?file=terpsichore/fourier.py#L65)给出同一模族内的耦合项。[径向有限元](browse.html?file=terpsichore/elements.py#L121)据此组装势能矩阵 \(W\) 和动能矩阵 \(K\)，求解 \(W x=\omega^2 K x\)。
4. 用同一支本征向量[独立回算能量](browse.html?file=terpsichore/matrix.py#L140)，检查残差和动能符号。切换设备时还要检查本征值与模结构是否与 CPU 对照一致。

## 输出：如何验收一次运行

| 阶段 | 文件 | 首先检查什么 |
| --- | --- | --- |
| 读入 | `config.toml` | 生效的配置与解析后的平衡路径；归档时另存原始平衡 |
| 重构 | `preparation.json` | `source_sha256`、`transfer`、可用的 `wout_version`、谱大小和体积；两份 NCSX 文件同名，务必核对来源 |
| Python 求解 | `results.json` | 本征值、收敛信息和能量诊断 |
| Python 求解 | `modes.npz` | 模态及径向数据，用于辨认同一物理分支 |

输入校验通过不能证明平衡力残差足够小。求得一个低残差本征对，也不能证明整个模族稳定。判稳前还要固定物理设置，依次加密径向网格、角向积分网格与谱截断，跟踪同一分支。参见[输出与结果判读](results.html)。

## 何时还需要固定列文件

仅当要与 Fortran 交换文件或审计舍入误差时，用 [`prepare`](browse.html?file=terpsichore/pipeline.py#L29) 导出 `fort.18` 和 `terpsichore_input`。此命令不求解；输入是 DESC 时还保留 `desc_wout.nc`。选用 `--solver reference` 则会先执行同样的导出，再调用编译好的参考程序。

```bash
python -m terpsichore prepare case.toml -o runs/export
```

若已有 [1.2 格式的定列控制文件](browse.html?file=terpsichore/config.py#L386)，可用 [`import-input`](browse.html?file=terpsichore/__main__.py#L15) 转为新的 TOML。这个命令只迁移控制参数，不包含平衡；示例明确指定之后要读取的 NetCDF 文件。

```bash
python -m terpsichore import-input terpsichore_input -o imported.toml --format vmec --equilibrium wout_case.nc
```
