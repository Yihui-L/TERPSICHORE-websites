# NCSX：STELLOPT 教程对照

**未复现教程的本征值。** TERPSICHORE-lyh2 在当前离散空间得到一个负势能、正动能的本征对，径向位移在边缘局域，主要谐波为 (6,4)。这说明所选模型下存在一个离散不稳定方向，不说明整个模族的谱已经收敛。

## 平衡与控制条件

使用 [STELLOPT 教程](https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX.html)提供的 [wout_ncsx_c09r00_fixed.nc](wout_ncsx_c09r00_fixed.nc)。它是固定边界 VMEC 平衡，稳定性问题另设 12 层伪真空、可动等离子体边界。3 个场周期、49 个径向面、137 个普通及 137 个 Nyquist 模态；Boozer 谱 1073 项，位移谱 325 项，角网格 128 × 64，动能模型 1，移位 −0.005。

[原控制文件](terpsichore_input.official)补齐容量记录后得到[兼容输入](terpsichore_input)，再映射到 TOML。保留控制参数及谱表，Python 改用移位反演与原方程残差判停，不要求复现历史迭代序列。[来源与改动](input_provenance.json) · [许可](LICENSE_STELLOPT.txt) · [本次转换同字节的 fort.18](fort.18)。

## 为什么不把教程视作收敛真值

| 量 | [教程原始输出](official_output_excerpt.txt) | 本次 CPU |
| --- | ---: | ---: |
| 体积（m³） | 3.024308 | 2.96281333 |
| Rayleigh 商 | −0.239144 | −1.15748373e−6 |
| 势能 / 动能 | −0.244543359 | −1.15748373e−6 |
| 动能 | −3.03093e−4 | 1（归一化） |
| 归一化增长率指标 | 0.0278355982 | 5.99795949e−5 |

教程迭代至 1500 次上限，仍有 3682 个 X 和 1151 个 Y 分量未收敛，且动能为负。当前 VMEC 文件的体积为 2.96281416 m³，混合网格重构相对误差 2.78e−7。没有历史运行的平衡和中间矩阵哈希，不能锁定差异来源，更不能判定由程序版本单独造成。

当前 CPU 原方程相对残差从 1.84e−6 经两步修正降至 4.76e−9。等离子体与外区势能分别约为 −1.24139e−6 和 +8.39022e−8。径向位移在边缘几个网格内变号，下一步首先应加密径向方向并跟踪同一分支，不能把 (6,4) 或 (3,2) 分别当成独立本征模。

## 如何复算

按[安装说明](../Source-Code/build.html)准备 Python 环境。在本地新目录中将上面的 VMEC 文件与 [case.toml](case.toml) 放在一起。第一条命令只需要 CPU；第二条需要安装 GPU 依赖和可用的 NVIDIA GPU。

```bash
python -m terpsichore run case.toml --device cpu --threads 2 -o runs/cpu
python -m terpsichore run case.toml --device cuda --threads 2 -o runs/cuda
```

## 设备对照与原始数据

两轮以 CPU→CUDA、CUDA→CPU 的次序运行，均使用 2 个 BLAS 线程、相同控制参数和残差阈值 1e−7。CPU 为 Xeon Platinum 8470Q，混合路径另用 RTX 5090 与 Warp 1.20.1。计时取 `timing.total_seconds`，从准备输入到写出模态，包含两端数据传输，不含启动解释器和首次编译 Warp 内核。每个设备仅两次，未固定 CPU 亲和性，不能外推到其他网格或硬件。

| 后端 | 第一轮 λ | 原方程相对残差 | 时间 1 / 2（s） | 平均（s） |
| --- | ---: | ---: | ---: | ---: |
| CPU | −1.15748372986e−6 | 4.76e−9 | 34.57 / 34.15 | 34.36 |
| CPU + CUDA | −1.15748373015e−6 | 1.46e−8 | 19.03 / 18.00 | 18.52 |

两端本征值相对差约 2.50e−10，平均耗时比 1.86。 两轮同设备的本征值在保存精度内相同。将 `xi_half` 与 `eta` 分别展平，CPU 与 CUDA 对应向量夹角余弦的绝对值在舍入误差内均为 1；这是同分支的数值证据，不替代分辨率扫描。

- CPU：[第一轮结果](cpu/results.json) · [模态 NPZ](cpu/modes.npz) · [第二轮结果](cpu/repeat.json)
- CUDA：[第一轮结果](cuda/results.json) · [模态 NPZ](cuda/modes.npz) · [第二轮结果](cuda/repeat.json)
- [对比数据](comparison.json) · [绘图与复核脚本](compare.py) · [数据哈希](DATA_MANIFEST.json) · [求解器版本](../Source-Code/SOURCE_VERSION.json)

下载上述两个设备目录及脚本，安装 NumPy 和 Matplotlib 后在算例目录执行 `python compare.py` 可重建对照数据和下图。详见[模态与单元能量定义](../Source-Code/results.html)。
