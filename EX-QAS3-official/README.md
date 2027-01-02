# QAS3：上游数值回归

**三条计算路径的主导谐波都是 (2,1)，能量商的相对差小于 5×10⁻⁹。** 但回代原方程后，只有 TERPSICHORE-lyh2 的 CPU 和 CUDA 向量达到 1e−7 的残差要求。算例来自 [SPC-EPFL 的 QAS3](https://gitlab.epfl.ch/spc/public/terpsichore)，不是 Li383。

## 2.2.1 直接输入复核

同一份 8.52 平衡，主导谐波 (2,1)，λ ≈ −4.870618379e−5。单核 CPU 平均 3.680 s，单核 + CUDA 平均 4.204 s。两条路径均通过数值验收；规定壁面仍只适合实现回归。 见[同输入对照](../Source-Code/validation.html#benchmark)和[逐次运行、矩阵回代与最终复验记录](audit.json)。下方历史对照中的 lyh2 与 `cpu/`、`cuda/` 输出保留自 2.1.0，不是本次重新计时的数据。

## 从原始平衡复算

按[安装说明](../Source-Code/build.html)准备环境。将 [case.toml](case.toml) 和 [VMEC 8.52 文本平衡](wout_QAS3_fx_cur75_bench.txt) 放在同一目录，在该目录运行。第二条命令需要 NVIDIA GPU 和 Warp。

```bash
python -m terpsichore run case.toml --device cpu --threads 1 -o runs/cpu
python -m terpsichore run case.toml --device cuda --threads 1 -o runs/cuda
```

`format="vmec852"` 只适用于此类 8.52 文本布局。程序直接读取平衡，不需要生成 `fort.18`。单次直读的 CPU 和 CUDA 本征值分别为 −4.8706183795e−5 和 −4.8706183794e−5，各自原方程相对残差为 6.61e−10 和 7.00e−10。

## 同一平衡下的结果和用时

为排除格式化舍入的影响，以下对照统一读取上游 [fort.18](fort.18)。如需复现这组数值，将其与 [controlled.toml](controlled.toml) 放在一起，用后者替换命令中的 `case.toml`，并选择新输出目录。已逐项核对[原定列输入](terpsichore_input)与 TOML 的 65 个共有字段，包括两张完整谱表。

3 个场周期，65 个径向面，16 层伪真空；角网格 91 × 73，Boozer 谱 305 项，位移谱 191 项，动能模型 0，移位 −6e−5。表中 λ 是各自的势能与动能之比；残差则把每个完整位移向量代回**同一套 Fortran 未移位矩阵**，重新计算能量商和[相对残差](../Source-Code/results.html)。

| 路径 | λ（两次相同则只列一次） | 同矩阵残差 | 两次墙钟（s） | 平均（s） |
| --- | ---: | ---: | ---: | ---: |
| lyh1 对照 | −4.870618360e−5 / −4.870618366e−5 | 4.37e−5 / 3.55e−5 | 13.702 / 13.796 | 13.749 |
| lyh2 CPU | −4.870618380e−5 | 4.58e−8 | 6.887 / 6.901 | 6.894 |
| lyh2 CPU + CUDA | −4.870618379e−5 | 4.58e−8 | 4.992 / 4.926 | 4.959 |

使用 Xeon Platinum 8470Q 的同一逻辑核，BLAS 和 OpenMP 均为 1 线程，混合路径另用 RTX 5090 和 Warp 1.20.1。首轮按表中顺序，次轮反向，Warp 缓存已预热。外部墙钟包括启动、读取、求解、后处理和写出，不含编译或平衡生成。新版 CPU 与 CUDA 的平均用时比为 **1.39**；旧版与两者分别为 1.99 和 2.77。后两者不是等精度加速比。

## 能量商吻合，为什么还要检查残差？

[上游参考输出](official_output_excerpt.txt)的能量商为 −4.87061836e−5，归一化增长率指标为 8.31507674e−3。新版 CPU 分别为 −4.87061838e−5 和 8.31507675e−3。只把 Fortran 矩阵交给新版求解器，得到 λ = −4.8706183793e−5，残差 6.46e−10，主导谐波仍为 (2,1)。

旧版两轮都在第 6 步满足分量变化判据 `EPSPAM=1e−4`。该判据不检验本征方程，能量商接近也不能保证位移各分量满足方程。日志中的负主元数针对移位后的矩阵；移位为负时，计数为零不排除原问题有负解。

**物理限制。** 按原参数 `nowall=1` 构造的壁面最小采样柱半径为 −0.2311 m。这里保留原参数仅为数值回归。预测真实壁面稳定性前必须重新指定有效壁面，核对壁面与等离子体的相对位置并做收敛扫描。

## 受控回归数据

- [逐次墙钟与同矩阵残差](matched.json) · [原矩阵重求解](pencil.json) · [输入及数据哈希](DATA_MANIFEST.json) · [源码版本](../Source-Code/SOURCE_VERSION.json)
- CPU：[第一轮](cpu/results.json) · [模态](cpu/modes.npz) · [第二轮](cpu/repeat.json)
- CUDA：[第一轮](cuda/results.json) · [模态](cuda/modes.npz) · [第二轮](cuda/repeat.json)

[设备对照](comparison.json)和各轮 `results.json` 使用程序内部计时，不含解释器启动；跨版本用时取上面链接的外部墙钟。下载两组设备数据及[脚本](compare.py)，安装 NumPy、Matplotlib 后运行 `python compare.py` 可重画下图。图中使用受控回归的第一轮 CPU 模态，参见[位移与单元能量定义](../Source-Code/results.html)。
