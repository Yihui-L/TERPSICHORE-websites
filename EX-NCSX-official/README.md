# NCSX：STELLOPT 教程对照

**未复现历史教程的本征值。** 对教程提供的 VMEC 8.47 平衡，TERPSICHORE-lyh2 的 CPU 和 CUDA 均得到 λ ≈ −1.15748e−6，主导谐波为 (6,4)。用新版求解器直接解 Fortran 导出的矩阵也得到同一分支。旧版两次运行虽都满足分量停止条件，但都没有得到低残差本征对。

## 2.2.1 直接输入复核

同一份 8.47 平衡，主导谐波 (6,4)，λ ≈ −1.157483736e−6。单核 CPU 平均 20.312 s，单核 + CUDA 平均 17.935 s。9.0 重算平衡的 λ ≈ −5.69371288e−7；没有复现历史教程。 见[同输入对照](../Source-Code/validation.html#benchmark)和[逐次运行、矩阵回代与最终复验记录](audit.json)。下方历史对照中的 lyh2 与 `cpu/`、`cuda/` 输出保留自 2.1.0，不是本次重新计时的数据。

## 先选对平衡文件

下面两份 NetCDF **文件名相同、内容不同**，请分目录存放。按[安装说明](../Source-Code/build.html)准备环境，每份平衡与对应配置放在一起即可，常规运行不需要 `fort.18`。

| 平衡来源 | 配置与输入 | 普通谱 / Nyquist 谱 | 直接读取的 CPU λ | 自身矩阵相对残差 |
| --- | --- | ---: | ---: | ---: |
| [STELLOPT 教程](https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX.html) 8.47 | [case.toml](case.toml) · [wout](wout_ncsx_c09r00_fixed.nc) | 137 / 137 | −1.1574837361e−6 | 1.12e−8 |
| VMEC2000 重算 9.0 | [vmec9/ncsx.toml](vmec9/ncsx.toml) · [wout](vmec9/wout_ncsx_c09r00_fixed.nc) | 137 / 479 | −5.6937128787e−7 | 1.69e−8 |

```bash
python -m terpsichore run case.toml --device cpu --threads 1 -o runs/tutorial-cpu
python -m terpsichore run case.toml --device cuda --threads 1 -o runs/tutorial-cuda
python -m terpsichore run vmec9/ncsx.toml --device cpu --threads 1 -o runs/vmec9-cpu
```

这里是 NCSX c09r00 固定边界 VMEC 平衡，不是 Li383。稳定性问题允许等离子体边缘运动，外接 12 层伪真空。3 个场周期、49 个径向面、角网格 128 × 64，Boozer 谱 1073 项，位移谱 325 项，动能模型 1，移位 −0.005。[原控制文件](terpsichore_input.official)仅补齐容量记录得到[兼容输入](terpsichore_input)。[来源与改动](input_provenance.json) · [许可](LICENSE_STELLOPT.txt)。

## 同一份 8.47 平衡的受控对照

为排除格式化舍入的影响，三条路径都读取同一份 [fort.18](fort.18)，并核对 65 个共有字段及完整谱表。复算下表时用 [controlled.toml](controlled.toml) 替换 `case.toml`，并另选输出目录。λ 取各自的势能与动能之比。把完整位移向量代入**同一套 Fortran 未移位矩阵**，重新计算能量商与[相对残差](../Source-Code/results.html)，避免把不同归一化的振幅直接相减。

| 路径 | λ | 主导 (m,n) | 同矩阵残差 | 外部墙钟（s） |
| --- | ---: | --- | ---: | ---: |
| lyh1 对照，第 1 轮 | −1.56136713e−7 | (3,2) | 0.8635 | 232.312 |
| lyh1 对照，第 2 轮 | −8.10233383e−7 | (6,4) | 0.5762 | 255.975 |
| lyh2 CPU | −1.157483730e−6 | (6,4) | 2.79e−8 | 34.590 / 34.591 |
| lyh2 CPU + CUDA | −1.157483730e−6 | (6,4) | 2.73e−8 | 20.938 / 20.763 |

两轮按旧版、CPU、CUDA 及其逆序运行，固定 Xeon Platinum 8470Q 同一逻辑核，BLAS 和 OpenMP 均为 1 线程；混合路径另用 RTX 5090、Warp 1.20.1，缓存已预热。墙钟包括启动、读入、计算和写出，不含编译与平衡转换。三者均值依次为 **244.143、34.591 和 20.851 秒**。新版 CPU 与 CUDA 的耗时比为 1.66，本征值相对差 5.27e−11。旧版与两者的耗时比为 7.06 和 11.71，不能当作等精度加速比。

### 区分停止条件与本征方程收敛

旧版 PAMERA 从随机向量出发，在第 562、666 步分别报告未收敛的 X、Y 分量均为零。这只表示归一化后的分量幅值变化不超过 `EPSPAM=1e−4`。两次向量与新版 CPU 半网格径向位移的夹角余弦绝对值分别为 0.621、0.948；即使第二轮主导谐波相同，原方程残差仍很大。

保留 Fortran 的势能与动能矩阵，只替换本征求解器，得到 λ = −1.1574837516e−6，残差 6.60e−9。与新版完整 CPU 计算相比，λ 相对差 1.88e−8，径向位移夹角余弦绝对值在舍入精度内为 1。**这组同输入差异主要指向本征迭代和验收方式。** 日志中负主元数针对移位矩阵 W − AL0 K；AL0 为负时，计数为零不代表原问题没有负解。

### 为什么 9.0 的结果不同？

[STELLOPT v6.5.0](https://github.com/PrincetonUniversity/STELLOPT/releases/tag/v6.5.0) 与 [develop 2acfe9e9](https://github.com/PrincetonUniversity/STELLOPT/tree/2acfe9e914216960a315466b7458997e15c1b81b/VMEC2000) 各自编译的 VMEC2000 读取[同一输入](vmec9/input.ncsx_c09r00_fixed)，都[正常终止](vmec9/vmec.log)，生成的 9.0 平衡逐字节相同。[重算记录](latest.json) · [9.0 原始矩阵复算](vmec9/pencil.json)。与 8.47 相比，除 Nyquist 模式数外，R、Z 系数最大绝对差分别约 2.89e−4、5.36e−4 m，旋转变换也相差至 2.49e−4。因此不能把本征值变化单独归因于 Nyquist 截断或文件版本。

9.0 的两种转换程序导出的 46,992 条记录逐字节相同。对这份格式化平衡，旧版在第 696 步停止，残差仍为 0.8153；新版 CPU 和 CUDA 在相同 Fortran 矩阵上的残差分别为 8.61e−8 和 7.93e−8。补充运行只做一次，绑核和运行时段不同，不纳入计时对比。

直读保留原始双精度，格式化会舍入。对 8.47、9.0 各自比较，两条入口的 CPU 本征值相对差仅为 5.47e−9、1.10e−8。不过将 9.0 直读向量代回格式化平衡的 Fortran 矩阵，CPU、CUDA 残差分别为 1.23e−7、1.19e−7，略超 1e−7。跨矩阵回代不能替代各自矩阵的验收。

## 历史教程为何不能用作收敛真值

[历史输出](official_output_excerpt.txt)的势能与动能之比为 −0.244543359，动能为负，达到 1500 步上限仍有 3682 个 X 和 1151 个 Y 分量未收敛。历史体积为 3.024308 m³；公开 8.47 文件的体积为 2.96281416 m³，重构值与该文件的相对差仅 2.78e−7。缺少当时运行的平衡与矩阵哈希，不能断定历史差异只来自程序版本。

当前正动能、负势能的解表明离散空间内存在不稳定方向。下图的边缘位移在几个网格内变号，仍需加密径向网格并跟踪同一分支。不能把 (6,4) 与 (3,2) 分别视作独立本征模。

## 受控回归数据

- [逐次墙钟与同矩阵残差](matched.json) · [原矩阵重求解](pencil.json) · [输入及数据哈希](DATA_MANIFEST.json) · [源码版本](../Source-Code/SOURCE_VERSION.json)
- CPU：[第一轮](cpu/results.json) · [模态](cpu/modes.npz) · [第二轮](cpu/repeat.json)
- CUDA：[第一轮](cuda/results.json) · [模态](cuda/modes.npz) · [第二轮](cuda/repeat.json)

[设备对照](comparison.json)和各轮 `results.json` 使用程序内部计时，不含解释器启动；跨版本用时取上面链接的外部墙钟。下载两组设备数据及[脚本](compare.py)，安装 NumPy、Matplotlib 后运行 `python compare.py` 可重画下图。图中使用受控回归的第一轮 CPU 模态，参见[位移与单元能量定义](../Source-Code/results.html)。
