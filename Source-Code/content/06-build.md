# 安装与运行环境

首次使用推荐先跑 QAS3 文本平衡，再跑 NCSX 的 VMEC NetCDF。2.2.1 只需 TOML 和对应平衡即可直接执行 Python 求解，**无需先生成 `fort.18`**，也无需编译 Fortran 或安装 STELLOPT、MPI、NetCDF-Fortran。

## 安装 Python 版本

下载[源码 ZIP](TERPSICHORE-lyh2.zip)，解压后进入包含 [pyproject.toml](browse.html?file=pyproject.toml#L1) 的目录。以下命令适用于 Linux 和 macOS 的 Bash 或 Zsh；以 Python 3.11 为例。

```bash
cd TERPSICHORE-lyh2
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
python -m pip check
python -m terpsichore --help
python -m pytest -q -rs
```

最小安装用 `python -m pip install -e .`。基础依赖为 NumPy、SciPy、netCDF4 和 threadpoolctl；`test` 额外安装 pytest。测试中 `SKIPPED` 表示该项没有执行，如缺少可选依赖、参考矩阵或外部平衡文件，不能计入通过项。另有 `plot`、`desc`、`gpu` 选项，可以组合安装，例如 `python -m pip install -e '.[test,desc,gpu,plot]'`。

## 第一次计算：QAS3 和 NCSX

按下表准备输入。前两项使用源码包内的示例 TOML，只需另下载平衡，保留原文件名放入 `examples/`。第三项将 TOML 与平衡一并下载到新建的 `vmec9/` 目录。**两份 NCSX 平衡文件同名但内容不同，不要相互覆盖。**

| 算例 | 配置 | 需下载的平衡 | 覆盖范围 |
| --- | --- | --- | --- |
| [QAS3](../EX-QAS3-official/index.html) | [examples/qas3.toml](browse.html?file=examples/qas3.toml#L1) | [wout_QAS3_fx_cur75_bench.txt](../EX-QAS3-official/wout_QAS3_fx_cur75_bench.txt) | `vmec852`：专用 VMEC 8.52 文本布局 |
| [NCSX 教程](../EX-NCSX-official/index.html) | [examples/ncsx.toml](browse.html?file=examples/ncsx.toml#L1) | [wout_ncsx_c09r00_fixed.nc](../EX-NCSX-official/wout_ncsx_c09r00_fixed.nc) | `vmec`：8.47，普通谱 / Nyquist 谱 137 / 137 |
| NCSX 重新计算 | [vmec9/ncsx.toml](../EX-NCSX-official/vmec9/ncsx.toml) | [wout_ncsx_c09r00_fixed.nc](../EX-NCSX-official/vmec9/wout_ncsx_c09r00_fixed.nc) | `vmec`：9.0，普通谱 / Nyquist 谱 137 / 479 |

```bash
python -m terpsichore run examples/qas3.toml -o runs/qas3-cpu
python -m terpsichore run examples/ncsx.toml -o runs/ncsx-cpu
python -m terpsichore run vmec9/ncsx.toml -o runs/vmec9-cpu
```

每次指定一个**尚不存在**的输出目录。先在 `preparation.json` 中核对 `source_sha256`、`wout_version` 和谱大小，再看 `results.json` 中的 `pairs` 和 `warnings`。QAS3 的原壁面参数会给出非正柱半径警告，保留它是为了回归对照。若程序写出结果后以状态码 2 结束，检查是否有未通过验收的本征对；命令行参数错误也可能返回 2。参见[输入与输出](ipo.html)、[结果判读](results.html)。

## DESC：由可信平衡生成输入

下面用 DESC 随包的 NCSX 示例生成 `examples/desc-ncsx.h5`。若该路径已有自己的平衡，请跳过生成命令。示例用于检查接口，不能假设它与上表中的 VMEC 结果是同一平衡。

```bash
python -m pip install -e '.[desc]'
JAX_PLATFORMS=cpu python -c "import desc.examples; desc.examples.get('NCSX').save('examples/desc-ncsx.h5')"
python -m terpsichore run examples/desc.toml -o runs/desc-cpu
```

只读取可信来源的 DESC HDF5 文件。[导出进程](browse.html?file=terpsichore/equilibrium.py#L303)使用 CPU 上的 JAX，并与本征求解进程分离。普通求解会在载入数组后清理临时 NetCDF 文件。[示例配置](browse.html?file=examples/desc.toml#L1)取 49 个磁面、固定边界；上面的 VMEC 示例则使用可动边界。更换平衡后应复核[分辨率和网格约定](wout2terps.html)、模族、壁面和边界条件。

## CPU 线程与 NVIDIA Warp

`--threads` 控制线性代数库的线程数；它不启动 MPI 进程。当扰动模数不超过 512 时，求解阶段单独限制 BLAS 为 1 线程，见 `timing.solver_blas_threads`；其余阶段按所设线程上限运行。批量扫描可为不同任务分配独立核和输出目录，避免并发进程争抢同一组核。以下命令沿用相同 QAS3 配置，每次只改变一个计算条件。

```bash
python -m terpsichore run examples/qas3.toml --device cpu --threads 4 -o runs/qas3-t4
python -m pip install -e '.[gpu]'
python -m terpsichore run examples/qas3.toml --device warp-cpu -o runs/qas3-warp
python -m terpsichore run examples/qas3.toml --device cuda -o runs/qas3-cuda
```

`warp-cpu` 在 CPU 上检查 Warp 内核；`cuda` 需要可用的 NVIDIA GPU 和兼容驱动，无设备时报错。Warp 加速 [Boozer 投影](browse.html?file=terpsichore/warp_mapping.py#L60)和[动能矩阵作用](browse.html?file=terpsichore/warp_ops.py#L20)，分块分解和 Krylov 迭代控制仍由 CPU 主导。比较设备时保持线程数一致，先检查本征值、残差和模态是否对应同一分支；计时应分别记录首次编译开销与预热后的重复运行。

## 可选：编译参考求解器

只有交叉核对参考算法时才需要 GNU Make 和 gfortran。如果只想导出固定列文件，执行 `python -m terpsichore prepare examples/qas3.toml -o runs/qas3-export` 即可，不需要编译。若要运行 Fortran 参考后端，保留上述可编辑安装，在同一源码目录执行：

```bash
make FC=gfortran PYTHON=python
python -m terpsichore run examples/qas3.toml --solver reference --device cpu -o runs/qas3-ref
```

[构建入口](browse.html?file=Makefile#L1)在 `build/` 内生成 `tpr_ap.x`。参考求解器仅支持 CPU 和单个本征对。其原生分量停止条件与 Python 的残差验收不同，应对照相同平衡、离散矩阵、移位及本征分支，不能只比较迭代数。
