# QAS3：上游数值回归

**本征值与上游给出的 Rayleigh 商在六位有效数字内一致。** 这是 [SPC-EPFL 随附的 QAS3](https://gitlab.epfl.ch/spc/public/terpsichore) 数值算例，不是 Li383；它直接读取已有平衡，不覆盖 VMEC 或 DESC 转换。

## 输入和对照

使用原始 [fort.18](fort.18) 和[定列控制文件](terpsichore_input)对应的 TOML。3 个场周期、65 个径向面、16 层伪真空；角网格 91 × 73，Boozer 谱 305 项，位移谱 191 项，动能模型 0，移位 −6e−5。Python 保留谱和边界，改用原方程残差检验本征对。

| 量 | [随附参考输出](official_output_excerpt.txt) | 本次 CPU |
| --- | ---: | ---: |
| 体积（m³） | 83.16997 | 83.1699747 |
| Rayleigh 商（六位有效数字） | −4.87062e−5 | −4.87062e−5 |
| 势能 / 动能 | −4.87061836e−5 | −4.87061838e−5 |
| 归一化增长率指标 | 8.31507674e−3 | 8.31507676e−3 |

能量比与参考打印值的相对差约为 4.16e−9。两边本征向量的归一化不同，应比较比值。取动能为 1，当前 CPU 的等离子体势能约 −9.09485e−5，外区约 +4.22423e−5。主导谐波 (2,1) 与其他分量属于同一本征向量。

## 物理限制

按原参数 `nowall=1` 构造的壁面采样点中最小柱半径为 **−0.2311 m**。程序给出了几何警告。这里保留原参数用于验证算法的一致性，不能把该负本征值视作真实装置外部不稳定性的定量预测。物理研究需要重新指定有效壁面，检查壁面与等离子体的相对位置，再做收敛扫描。

## 如何复算

按[安装说明](../Source-Code/build.html)准备 Python 环境。在本地新目录中将上面的 fort.18与 [case.toml](case.toml) 放在一起。第一条命令只需要 CPU；第二条需要安装 GPU 依赖和可用的 NVIDIA GPU。

```bash
python -m terpsichore run case.toml --device cpu --threads 2 -o runs/cpu
python -m terpsichore run case.toml --device cuda --threads 2 -o runs/cuda
```

## 设备对照与原始数据

两轮以 CPU→CUDA、CUDA→CPU 的次序运行，均使用 2 个 BLAS 线程、相同控制参数和残差阈值 1e−7。CPU 为 Xeon Platinum 8470Q，混合路径另用 RTX 5090 与 Warp 1.20.1。计时取 `timing.total_seconds`，从准备输入到写出模态，包含两端数据传输，不含启动解释器和首次编译 Warp 内核。每个设备仅两次，未固定 CPU 亲和性，不能外推到其他网格或硬件。

| 后端 | 第一轮 λ | 原方程相对残差 | 时间 1 / 2（s） | 平均（s） |
| --- | ---: | ---: | ---: | ---: |
| CPU | −4.87061838026e−5 | 6.90e−10 | 6.46 / 6.50 | 6.48 |
| CPU + CUDA | −4.87061838006e−5 | 6.55e−10 | 4.75 / 4.81 | 4.78 |

两端本征值相对差约 4.20e−11，平均耗时比 1.36。 两轮同设备的本征值在保存精度内相同。将 `xi_half` 与 `eta` 分别展平，CPU 与 CUDA 对应向量夹角余弦的绝对值在舍入误差内均为 1；这是同分支的数值证据，不替代分辨率扫描。

- CPU：[第一轮结果](cpu/results.json) · [模态 NPZ](cpu/modes.npz) · [第二轮结果](cpu/repeat.json)
- CUDA：[第一轮结果](cuda/results.json) · [模态 NPZ](cuda/modes.npz) · [第二轮结果](cuda/repeat.json)
- [对比数据](comparison.json) · [绘图与复核脚本](compare.py) · [数据哈希](DATA_MANIFEST.json) · [求解器版本](../Source-Code/SOURCE_VERSION.json)

下载上述两个设备目录及脚本，安装 NumPy 和 Matplotlib 后在算例目录执行 `python compare.py` 可重建对照数据和下图。详见[模态与单元能量定义](../Source-Code/results.html)。
