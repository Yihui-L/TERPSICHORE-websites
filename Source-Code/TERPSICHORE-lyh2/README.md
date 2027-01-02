# TERPSICHORE-lyh2 · 2.2.1

从三维静态平衡求理想 MHD 位移本征对。Python 路径独立完成平衡转换、磁坐标重构、能量积分、径向混合有限元组装和移位本征求解；无需编译 Fortran，也不调用 STELLOPT。随附的 SPC-EPFL TERPSICHORE 1.2 源码只用于可选的[分阶段对照](VALIDATION.md)。

## 安装与首次运行

在本版本目录下使用 Python 3.11 或更高版本。以下命令适用于 POSIX shell；运行目录必须不存在。首次测试不需要外部平衡数据。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test]'
python -m pytest -q -rs
terpsichore run --help
```

[安装配置](pyproject.toml)定义依赖及可选功能。`python -m terpsichore` 与 `terpsichore` 等效。只需 VMEC 或已有 `fort.18` 时，无需安装 DESC 或 Warp。

| 配置 | 放在 TOML 旁的输入 | 稳定性边界 |
| --- | --- | --- |
| [qas3.toml](examples/qas3.toml) | 上游 `QAS3_fx_benchmark/wout_QAS3_fx_cur75_bench.txt`（VMEC 8.52） | 16 层伪真空 |
| [ncsx.toml](examples/ncsx.toml) | VMEC `wout_ncsx_c09r00_fixed.nc` | 12 层伪真空 |
| [desc.toml](examples/desc.toml) | DESC `desc-ncsx.h5` | 固定边界 |

源码中的 TOML 是控制参数，不代替平衡数据。可从 [SPC-EPFL 上游](https://gitlab.epfl.ch/spc/public/terpsichore) 取得 QAS3 平衡。已有 VMEC 结果或 QAS3 文件后，选对应的命令：

```sh
terpsichore run examples/ncsx.toml -o runs/ncsx-cpu --threads 1
terpsichore run examples/qas3.toml -o runs/qas3-cpu
```

**只需一份 TOML 和一份平衡结果，无需 fort.18。** `run` 将平衡数组直接交给重构与求解器，不经过固定列文本舍入，不生成 `fort.18` 或 `terpsichore_input`。在完整的示例 TOML 中按实际文件替换下面一组：

```toml
[equilibrium]
format = "vmec"
path = "wout_case.nc"
```

`equilibrium.path` 相对于 TOML 所在目录；`-o` 相对于执行命令的目录。VMEC NetCDF 用 `vmec`，DESC HDF5 用 `desc`；`vmec852` 只支持 QAS3 随附的 VMEC 8.52 文本记录布局，不自动猜测其他文本版本。已有老平衡仍可用 `format="fort18"` 加载，程序不会将其复制到输出目录。归档时需要另外保留原始平衡。

仅在向 Fortran 导出或审计时，执行 `terpsichore prepare examples/ncsx.toml -o runs/ncsx-input`。它和 `--solver reference` 仍生成并验证固定列文件。旧版兼容导出存在字段宽度和精度限制，不对 Python 直接读取的浮点数组做同样的舍入。使用已有 1.2 固定列控制文件时，可先导入，再检查[参数字典](terpsichore/parameters.json)中的物理与数值选项：

```sh
terpsichore import-input terpsichore_input -o case.toml --format vmec --equilibrium wout_case.nc
```

### 没有外部平衡文件时：DESC 示例

以下示例用 [DESC 内置的已求解平衡](https://desc-docs.readthedocs.io/en/stable/_api/examples/desc.examples.get.html) 生成 HDF5。仅在目标文件不存在时执行生成步骤。

```sh
python -m pip install -e '.[desc]'
JAX_PLATFORMS=cpu python -c 'from desc.examples import get; get("NCSX").save("examples/desc-ncsx.h5")'
terpsichore run examples/desc.toml -o runs/desc-ncsx
```

仅加载可信的、仿星器对称且无压力各向异性的 DESC HDF5。若为 `EquilibriaFamily`，取最后一个平衡。独立 CPU 子进程在必要时调整极向角原点，调用 `VMECIO.save` 生成临时 `desc_wout.nc`，载入数组后清理临时文件；显式 `prepare` 则保留它。导出分辨率由 `surfaces/mpol/ntor` 控制。两个 NCSX 示例的平衡来源、谱或边界可不同，不能直接将本征值之差归因于文件格式。

### 并行与 GPU

```sh
python -m pip install -e '.[gpu]'
terpsichore run examples/qas3.toml -o runs/qas3-warp-cpu --device warp-cpu
terpsichore run examples/qas3.toml -o runs/qas3-cuda --device cuda --threads 1
```

`--threads` 是 CPU 线程预算，不是 MPI 进程数。重构极向角修正量时，各磁面独立求解，单个磁面内不再嵌套 BLAS 并行。位移模数不超过 512 时，本征求解阶段 BLAS 使用单线程。先以 `--threads 1` 测基线。

`warp-cpu` 在 CPU 校验 Warp 内核；`cuda` 需要可用的 NVIDIA CUDA 设备。Warp 加速双精度 Boozer 非均匀角投影和迭代中的 K 乘向量；分块分解、三角回代、Krylov 调度和残差核验仍在 CPU。CPU 投影按重复波数复用三角函数，不规则稀疏谱保留直接求和。小算例不一定适合 GPU。

### 2.2.1 模块复核

- 入口：数组维名与径向坐标必须匹配；存在 `signgs` 时检查它与半网格 Jacobian 零模方向是否一致。直接求解及原生对照都检查角向基混叠和规定壁面周期。不改写调用者传入的平衡。
- 诊断：Mercier 使用中心化矩，避免大常量电流下的相减损失。真空能量中的模数运算先转浮点。PARVEC 保留原共振处方与掩码。
- 求解：对多个正动能本征对（MODELK 0、1）检查归一化 K-Gram 矩阵。若最小特征值不超过最大值乘以双精度机器精度的平方根，整组不予验收。它检查线性独立性，不按本征值间距剔除合法简并解。见 [验证步骤](VALIDATION.md)。

### 2.2.0 的数值方法

旧版 TOML 无需增加参数。现对单谐波采样混叠和不符合平衡周期的指定壁面报错；请调整角网格或检查壁谱，不要直接删去所需的扰动模。

设 `A = W − σK`。若单元和 Schur 补主元全部通过分块 Cholesky 分解，令 `A = LLᵀ`，在对称算子 `L⁻¹ K L⁻ᵀ` 上用 Lanczos 求解，恢复 `z = L⁻ᵀy` 和 `λ = σ + 1/μ`。若分解失败，回退到带块内主元的 LU，在 `A⁻¹K` 上用 Arnoldi。两条路径都不求 K 的逆。分解失败不会触发自动改移位或人为正则化。

`results.json` 的 `timing` 新增 `factorization`、`krylov_method`、`krylov_seconds` 和 `solver_blas_threads`；比较迭代耗时请用 `krylov_seconds`。兼容字段 `arnoldi_seconds` 在 Lanczos 路径为零。矩阵是否正定仅用于选算法，稳定性仍须由验收后的未移位本征对判断。

## 从输入到结果

- **平衡**：支持仿星器对称的 VMEC NetCDF。保留 `mθ − xnζ` 的有符号全环 `xn`，按模号将普通谱映射到 Nyquist 谱。R、Z 用整网格；Jacobian 和五列剖面保留轴占位及半网格。压力乘 μ₀，磁通导数用 `-phips`。不要在转换前自行插值或反转 `xn`。
- **边界**：`grid.ivac=0` 约束等离子体边缘法向位移；正值允许界面运动，用伪真空连接到导体壁，不读 `mgrid`，也不重建真实线圈场。此选择独立于输入平衡的生成方式。换平衡时重查场周期、两张谱表、角向积分、壁面和模型；不应仅替换路径。
- **求解**：在 `iteration.al0` 附近求 `Wz = λKz`。`runtime.eigenpairs` 可取 1–8；按离移位的远近搜索，不保证得到全谱最低值。`runtime.residual_tolerance` 检查原方程的相对残差。需要对照参考路径时，见 [VALIDATION.md](VALIDATION.md)。

| 文件 | 应检查的内容 |
| --- | --- |
| `config.toml` | 生效配置；归档分享前注意配置内解析后的本机路径 |
| `preparation.json` | 原平衡 SHA-256、输入方式、磁面数、体积、谱容量和可用的 `wout_version`；DESC 还记录 `desc_version`。前者是文件中的版本号，不是 STELLOPT 发布号；通过不保证平衡物理精度 |
| `results.json` | `warnings`、各 `pairs` 的 `accepted`、`residual`、`wp`、`wk`、`eigenvalue`、主谐波以及分阶段计时 |
| `modes.npz` | `m,n` 为全环模号；`xi,eta,xi_half,wpsi,display_mask` 第一维为本征对序号。可用字段见 `results.json` 的 `arrays` |

Python 路径还输出几何谱标记和力平衡检查量；`runtime.postprocess=true` 时仅在模型允许且分母有效时输出首个本征对的 `rmu`，多对时额外保存 `rmu_all[本征对, 等离子体单元, 模]`。应同时检查 `rmu_regularized`。未输出不等于物理值为零。

**先验收，再判读。** 有结果但任一本征对未通过验收时，`run` 退出码为 2；先确认结果文件存在并查看原因。`accepted=true` 仅说明该离散本征对满足程序的数值条件，不排除不合理壁面或谱截断。对正动能的合格分支，负 λ 对应不稳定方向；某一正 λ 不能证明全局稳定。`dominant_mn` 按半网格径向位移幅值选取，全零时为 `null`，不是独立本征值。`modelk=2,3` 保留作投影诊断，不予验收。

## 许可与引用

本版本按 [Apache License 2.0](LICENSE) 分发，保留 SPC-EPFL 的 [NOTICE](NOTICE.md)、[上游说明](README.upstream.md) 和 [贡献说明](CONTRIBUTING.md)。本目录的 Python 实现、TOML、测试与构建期审计工具为维护版改动。使用程序结果时请引用 [Anderson 等，1990，TERPSICHORE](https://doi.org/10.1007/978-1-4613-0659-7_8)，并报告实际版本、配置和所用平衡的来源。
