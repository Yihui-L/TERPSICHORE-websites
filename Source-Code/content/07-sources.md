# 源码导航与参考

网站对应 [TERPSICHORE-lyh2 源码包](TERPSICHORE-lyh2.zip)。[版本清单](SOURCE_VERSION.json)追踪源码与来源；下表的链接定位到源码浏览器中的具体行。先确认输入、平衡和网格，再比较矩阵与本征值，通常比从末尾的增长率倒推更容易定位问题。

## 从输入到平衡

| 入口 | 可以核对的问题 |
| --- | --- |
| [pipeline.py](browse.html?file=terpsichore/pipeline.py#L1) | 各阶段怎样串联、选择哪条计算路径、结果存在哪里？ |
| [config.py](browse.html?file=terpsichore/config.py#L179) · [参数字典](TERPSICHORE-lyh2/terpsichore/parameters.json) | TOML 的类型、默认值和互斥条件是什么？[谱容量](browse.html?file=terpsichore/config.py#L104)怎样计算？ |
| [equilibrium.py](browse.html?file=terpsichore/equilibrium.py#L79) | VMEC 的两套谱如何对齐？如何[导出 DESC 平衡](browse.html?file=terpsichore/equilibrium.py#L263)及[回读验证](browse.html?file=terpsichore/equilibrium.py#L201)？ |
| [内存平衡](browse.html?file=terpsichore/equilibrium.py#L357) · [vmec852.py](browse.html?file=terpsichore/vmec852.py#L11) | 如何保留原始精度？哪些文本记录仅为 QAS3 兼容？ |
| [reconstruct.py](browse.html?file=terpsichore/reconstruct.py#L62) | 轴正则性、定向、混合网格和 [λ 方程](browse.html?file=terpsichore/reconstruct.py#L124)怎样处理？ |
| [boozer.py](browse.html?file=terpsichore/boozer.py#L15) | 怎样做非均匀角度求积、[度规重构](browse.html?file=terpsichore/boozer.py#L149)、[电流重构](browse.html?file=terpsichore/boozer.py#L236)和 [Mercier 诊断](browse.html?file=terpsichore/boozer.py#L277)？ |
| [vacuum.py](browse.html?file=terpsichore/vacuum.py#L128) | 怎样从界面延拓伪真空，解析壁、比例缩放与法向偏移有何区别？ |

## 从扰动到本征对

| 入口 | 可以核对的问题 |
| --- | --- |
| [fourier.py](browse.html?file=terpsichore/fourier.py#L65) | 如何把行号转换成全环模号，排除不满足周期性的和差项？ |
| [elements.py](browse.html?file=terpsichore/elements.py#L121) | 等离子体单元和伪真空单元如何组合，轴与导体壁上施加什么约束？ |
| [matrix.py](browse.html?file=terpsichore/matrix.py#L93) | 位移向量如何排列？如何由[单元积分](browse.html?file=terpsichore/matrix.py#L140)复核总势能？ |
| [solver.py](browse.html?file=terpsichore/solver.py#L24) | 如何消去单元中心变量、复用移位 Cholesky 或 LU 分解，并用 [Lanczos 或 Arnoldi 搜索](browse.html?file=terpsichore/solver.py#L253)和[原方程残差](browse.html?file=terpsichore/solver.py#L135)检查本征对？ |
| [parallel_displacement.py](browse.html?file=terpsichore/parallel_displacement.py#L9) | 哪些条件下可重构平行位移？有理面附近的分母怎样处理？ |

## 并行范围与交叉验证

- [warp_mapping.py](browse.html?file=terpsichore/warp_mapping.py#L12) 用 FP64 合并 Boozer 非均匀投影的十个通道。[warp_ops.py](browse.html?file=terpsichore/warp_ops.py#L20)把动能矩阵的非零块放在设备上，迭代时传入与传出向量。分块分解、Krylov 控制和结果验收仍在 CPU 上。GPU 性能必须按相同精度、相同输入和相同计时范围实测。
- [输入回归](browse.html?file=tests/test_config.py#L1)核对算例参数与谱表；[重构测试](browse.html?file=tests/test_reconstruct.py#L1)以直接积分对照 FFT 组装；[映射测试](browse.html?file=tests/test_boozer.py#L1)覆盖构造场、共振项、Mercier 极限和可选的 Warp 对照。
- [矩阵测试](browse.html?file=tests/test_matrix.py#L1)区分矩阵作用、单元能量与参考文件回放；[分支测试](browse.html?file=tests/test_variants.py#L1)检查不同模型下的固定边界结果。外部数据或设备缺失时跳过的测试不计为已验证。
- `native/` 和 [导出工具](browse.html?file=native_export/instrument.py#L1)用于生成独立算法对照。比较同一底层模型的两条实现能发现移植错误；它不能替代与独立物理模型、文献或实验的验证。

## 方法出处

- [SPC-EPFL TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore) 与 [上游引用说明](TERPSICHORE-lyh2/README.upstream.md)：物理方程与离散方法的来源。源码许可见 [Apache 2.0](TERPSICHORE-lyh2/LICENSE)。
- [Anderson 等，TERPSICHORE: A Three-Dimensional Ideal Magnetohydrodynamic Stability Program](https://doi.org/10.1007/978-1-4613-0659-7_8)：三维理想 MHD 稳定性计算的程序背景。
- [STELLOPT NCSX 教程](https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX.html)：NCSX 的公开控制参数与示例输出。参数一致不自动保证平衡文件或迭代终点一致。
- [NVIDIA Warp 分块运算](https://nvidia.github.io/warp/v1.19/user_guide/programming_model/tiles.html)：解释线程块协作、归约次序和 CPU 测试后端的行为；实际运行版本以算例记录为准。
- [SciPy eigsh](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html) 与 [eigs](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigs.html)：对称与一般 Krylov 求解接口。这里把分解后的算子传给接口，由程序还原本征对并复查原方程。参见 [SLEPc 谱变换说明](https://slepc.upv.es/release/documentation/manual/st.html)。
