# wout2terps 的转换合同

`wout2terps` 是独立Fortran命令，不调用pySTEL、LIBSTELL或TERPSICHORE库。主程序先读NetCDF，再写fort.18，最后生成控制模板；二进制以NetCDF-Fortran与GCC环境构建。[主调用](browse.html?file=wout2terps/wout2terps.f90#L1282)。

```bash
wout2terps wout_case.nc --mode-n 1 --npertmax 2 --msmax 32
```

默认输出名为 `fort.18`、`terpsichore_input`。`--fort18`、`--input`、`--name`可覆盖路径/8字符标题。三个输入输出文件名必须不同；更复杂的路径别名/软链接关系不能仅由字符串比较保证，因此使用独立输出目录。[文件名检查](browse.html?file=wout2terps/wout2terps.f90#L1283)。

## 混合径向网格：转换器不做半到全插值

| 量 | wout布局 | 写入fort.18 | 当前求解器如何消费 |
| --- | --- | --- | --- |
| rmnc / zmns | 全网格1:NS | 按(m,n)映射到Nyquist模式槽，数值不作径向插值 | EQINVM映射为内部0:NI，随后INTEXT计算几何半网格 |
| gmnc | 第1项轴占位，2:NS为有效半网格 | 原样保留 | 第J输入项映射到J−1内部项，1:NI保留有效半网格 |
| iotas / mass / pres / phips / vp | 第1项轴占位，2:NS为有效半网格 | 保留排列；仅作规定单位/符号处理 | 剖面明确读取J+1以构建NI=NS−1层 |

因此 `fort.18` 不是统一的全网格文件。当前转换器明确 `gmnc_out=gmnc`、`vp_out=vp`，没有h2f/h2fmn。[写出赋值](browse.html?file=wout2terps/wout2terps.f90#L453)。求解器 [J−1映射](browse.html?file=srcs/tprgl0_block_ap.f#L664)、[剖面J+1](browse.html?file=srcs/tprgl0_block_ap.f#L799) 和 [INTEXT调用](browse.html?file=srcs/tprgl1_block_ap.f#L222) 是这个合同的消费侧依据。

## 模式与相位

NetCDF的普通R/Z谱和Nyquist Jacobian谱可以有不同长度。转换器以完整 `(xm,xn)` 对逐项匹配普通谱到Nyquist表；没有R/Z模式的Nyquist槽补零，每个普通模式必须恰好命中一次。[模式匹配](browse.html?file=wout2terps/wout2terps.f90#L461)。

`xn_nyq` 按NetCDF原始符号写出，不做n翻号。求解器明确使用 `cos(m*theta−n*zeta)` / `sin(m*theta−n*zeta)`。[写模式](browse.html?file=wout2terps/wout2terps.f90#L522)、[求解器相位](browse.html?file=srcs/tprgl1_block_ap.f#L59)。

这里说的是相位前的减号与模式数组的有符号数配合；不能把“公式是减nζ”混同为“数组xn必须一律为负”。改符号必须同时改变对应坐标/系数约定，并通过几何重构证明等价，不能为了匹配一个本征值翻号。

## 单位与附加量

剖面输出顺序是 `iotas, mass, pres*mu0, −phips, vp`，其中 \(\mu_0=4\pi\times10^{-7}\)。几何行后写辅助各向同性数据：零谐波sigc=tauc=1，其余辅助谱为零。[辅助行](browse.html?file=wout2terps/wout2terps.f90#L515)、[剖面写出](browse.html?file=wout2terps/wout2terps.f90#L537)。这不能表示任意新增各向异性压力分布。

header中 `MPNT=mnmax_nyq`、`NRHO=NS`、`ENM1=1/NFP`，保留读取器的旧字段语义；不要凭MPOL/NTOR字段猜测文件中实际Jacobian模数。

## 控制模板哪些是推导，哪些是选择

Boozer表覆盖实际Nyquist范围，LSSL/LSSD计算模式和差组合；NSTA默认NFP。`--mode-n`和sidebands生成 \(n=\pm n_0+j\,\mathrm{NFP}\) 的位移族，最大m由MSMAX决定。NJ/NK、IVAC、壁面与求解初值是生成器选择的起点，不是VMEC平衡的唯一属性。[模板计算](browse.html?file=wout2terps/wout2terps.f90#L946)。

特别是WCT目前取第二个普通R系数的轴值，这是具体实现的模板赋值，不能将其解释为从VMEC唯一确定的物理导体壁参数；用户必须按NOWALL模型核定壁面。[WCT取值](browse.html?file=wout2terps/wout2terps.f90#L1028)、[辅助函数](browse.html?file=wout2terps/wout2terps.f90#L1257)。

## 支持范围

当前路径拒绝LASYM=T；要求NS≥3且≤997、Nyquist m≤36、|n|/NFP≤30，并检查变量秩/维数、有限数值、模式整数性与唯一性、轴占位、gmnc零模与vp关系。[读取与LASYM](browse.html?file=wout2terps/wout2terps.f90#L219)、[范围和输入校验](browse.html?file=wout2terps/wout2terps.f90#L583)。这些是当前格式和实现的范围，不代表VMEC本身只能用这些分辨率。
