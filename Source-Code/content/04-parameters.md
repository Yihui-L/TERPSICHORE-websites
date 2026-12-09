# 控制文件参数

本站参数表区分四件事：源码含义、是否由 wout 唯一确定、用户必须作出的决定、可用的起始值。起始值不是任何位形的最优值；比较官方案例必须使用该案例原参数，不能用转换器默认模板替换。

## 固定格式结构

```text
标题
MM NMIN NMAX MMS NSMIN NSMAX NPROCS INSOL
NJ NK IVAC LSSL LSSD MMAXDF NMAXDF
Boozer表：NMIN...NMAX，37个整数对应m=0...36
20个开关：5行×4
PVAC PARFAC QONAX QN DSVAC QVAC NOWALL
AWALL EWALL DWALL GWALL DRWAL DZWAL NPWALL
RPLMIN XPLO DELTAJP WCT CURFAC
MODELK（固定列）
NSTA（固定列）
位移表：NSMIN...NSMAX，56个整数对应m=0...55
NEV NITMAX AL0 EPSPAM IGREEN MPINIT
```

[EQINVM](browse.html?file=srcs/tprgl0_block_ap.f#L373) 和 [STABIN](browse.html?file=srcs/tprgl0_block_ap.f#L1382) 是读入顺序的权威依据。即使 MMS 小于55，每行位移表仍然读56项；Boozer 表同理固定读37项。`NI=NRHO−1` 由 fort.18 读入，不是这个版本需要手工重编译的常量。[动态尺寸](browse.html?file=srcs/tpr_modules_ap.f#L36)。

## 哪些由平衡决定

`QONAX` 在轴上 iota 非零时可由 `1/iotaf(1)` 计算；VMEC 路径的 INSOL 条件确定为0；NPER 和 NI 来自 fort.18。Boozer 表必须覆盖输入平衡谱，但“覆盖后再扩大多少”属于映射精度选择。NSTA、目标模族、位移谱、壁面、IVAC、AL0、容差及 MODELK 均不由 wout 唯一确定。

LSSL/LSSD/MMAXDF/NMAXDF 是给定表后可计算的工作区容量，不是直接由 wout 决定的物理参数。转换器只计算自己生成表所需的容量；用户改表之后必须重新核对它们。

## 模板实际默认与推荐原则

转换器默认 `--mode-n 1 --npertmax 3 --mms 55`，MSMAX 默认等于MMS；NJ/NK 从平衡映射表估算，IVAC 约为 NS/4。MODELK=1、NSTA=NFP、LCURRF=1、LPRESS=2、NOWALL=−2、AWALL=2、NEV=1、NITMAX=1500、AL0=−0.005、EPSPAM=0.0001。[默认配置](browse.html?file=wout2terps/wout2terps.f90#L38)、[生成输入](browse.html?file=wout2terps/wout2terps.f90#L976)。

这些值只提供可运行起点。例如 NJ 的估算主要基于平衡映射的 MM，不保证足够解析任意更高的位移 m；AL0=−0.005 也不是从平衡推导出的目标本征值。正式结果必须做相应网格、谱和分支检查。

## 几个容易误解的参数

| 参数 | 当前源码可证的行为 | 使用原则 |
| --- | --- | --- |
| NPROCS | FOURIN 内设为1；历史多任务调用已注释 | 保持1；不表示 MPI 进程数 |
| LMESHP / LITERS | 当前路径只读入、回显，没有活动网格/迭代控制引用 | 保留模板值；不把它们解释为有效加密/收敛开关 |
| RPLMIN | 标记并重印超过阈值的 Boozer 模表 | 展示阈值，不是删除求解几何谐波的物理截断 |
| XPLO | 与 LEFCPL=1 联合筛选 PARVEC 的打印/展示 | 不会删除本次本征求解已使用的谐波 |
| EPSPAM | 归一化后 X/Y 分量绝对幅值变化阈值 | 不是严格相对本征值残差；见数值流程 |
| IGREEN | 当IVAC=0时参与最外面矩阵边界分支判断 | 保持0；不能通过设1擅自声称得到已实现的Green函数真空解 |
| CURFAC | 在BOPHYS中乘零谐波的FPARJP贡献 | 保持1；不能称它把所有平行电流均匀缩放 |
| LPRESS | 2采用VMEC压力导数；当前源码以−9跳过Mercier调用 | 网页旧表出现的“9跳过”不适用于这个源码快照 |

证据：[FOURIN](browse.html?file=srcs/tprgl5_block_ap.f#L513)、[RPLMIN](browse.html?file=srcs/tprgl2_block_ap.f#L289)、[XPLO](browse.html?file=srcs/tprgl0_block_ap.f#L1970)、[IGREEN](browse.html?file=srcs/tprgl5_block_ap.f#L409)、[CURFAC](browse.html?file=srcs/tprgl2_block_ap.f#L864)、[LPRESS](browse.html?file=srcs/tprgl2_block_ap.f#L934)。

## 参数浏览表

下面的可筛选参数表来自同目录参数数据，所有“推荐值”均附用途条件。诊断开关与旧绘图开关不保证仍有原有绘图系统支持。将固定格式字段删掉与把其值设0不同：即使当前不使用，也仍须保留该字段。

<!-- PARAMETER_TABLE -->
