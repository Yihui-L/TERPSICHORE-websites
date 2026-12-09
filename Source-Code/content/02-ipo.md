# 输入、处理与输出

独立 VMEC 工作流最小需要 `fort.18` 和经标准输入读入的控制文件。求解器默认单元号是 input=5、equilibrium=18；并不是旧接口网页所说的所有情境都从 unit 15 读入。[当前单元号](browse.html?file=srcs/tpr_modules_ap.f#L39)。

```text
VMEC wout_*.nc
  → wout2terps
  → fort.18 + terpsichore_input（模板）
  → 用户核定谱、边界、模型与求解参数
  → tpr_ap.x
  → log.output + fort.16/17/19/22/23 等诊断产物
```

## 输入文件承担不同责任

| 文件 | 承载信息 | 不能由它单独决定的内容 |
| --- | --- | --- |
| wout_*.nc | 已求得平衡的几何、磁通、iota、压力及 Jacobian 等 | 所研究的稳定性模族、导体壁与本征分支 |
| fort.18 | 按当前读取器格式写出的平衡谱与半/全网格数据 | 不能证明原始平衡已收敛或稳定 |
| terpsichore_input | Boozer 映射谱、位移谱、积分网格、壁面、物理/数值开关 | 大多数值不是 wout 的唯一函数 |

固定格式读取包含跨行 `FORMAT`、固定列整数以及两张 0/1 表。标题实际仅读第16列起的8个字符；MODELK、NSTA 从固定列读入。重排注释、删去“空行”或用自由格式重写均可能导致错读。[EQINVM 输入顺序](browse.html?file=srcs/tprgl0_block_ap.f#L373)、[STABIN 固定列](browse.html?file=srcs/tprgl0_block_ap.f#L1382)。

## 处理链

| 步骤 | 程序入口 | 主要工作与检查 |
| --- | --- | --- |
| 读平衡 | EQINVM | 读控制参数、Boozer 表、fort.18、剖面；建立 NI=NRHO−1 与模式索引 |
| 平衡重构 | VEQREC | 几何全/半网格处理、坐标映射所需方程与平衡量重构 |
| 转 Boozer | MTASKB | VMTOBO、EXTINT、METRIC；按需要构造 PVI、壁面和伪真空，再计算 BOPHYS |
| 读扰动 | STABIN | 读 MODELK/NSTA、位移选择表与谱移位；计算模式和差组合 |
| 组矩阵 | MTASKA | Fourier 积分 FOURIN，组势能 LHSMAT 与动能 RHSMAT |
| 求本征解 | MTASKS_AP/PAMERA | 移位、分块消元、逆向量迭代、归一化与分量收敛判断 |
| 分析 | ENERGY/PARVEC | 回算 WP/WK、增长率和每个谐波的径向位移 |

[主程序实际调用](browse.html?file=srcs/materp_ap.f#L135) 是这条链的组织依据；自动化工具只能帮助保存输入/输出，不能替代物理条件的选择。

## 可复现运行

```bash
cd TERPSICHORE-lyh1
make
export TERPSICHORE_LYH1_ROOT="$PWD"
mkdir -p runs/case1
cd runs/case1
"$TERPSICHORE_LYH1_ROOT/wout2terps/wout2terps" /absolute/path/wout_case.nc --mode-n 1
# 核定并保存最终 terpsichore_input 后运行
"$TERPSICHORE_LYH1_ROOT/srcs/tpr_ap.x" < terpsichore_input > log.output 2>&1
```

每组算例使用新目录，保留原始 wout 的来源、最终 input、fort.18、编译选项、代码提交及日志。部分旧输出采用 `status='new'`，例如 `tpr16_dat_wall`；复用有旧输出的目录可能直接导致 I/O 失败。[壁面文件打开](browse.html?file=srcs/tprgl0_block_ap.f#L1003)。

成功转换只保证转换器定义的检查通过；控制模板仍需用户审查。尤其不能把 VMEC 的 `LFREEB=F` 直接理解为 TERPSICHORE 必须 `IVAC=0`：固定边界 VMEC 平衡也可以作为自由边界线性本征问题的背景，前提是接受并说明外区模型。
