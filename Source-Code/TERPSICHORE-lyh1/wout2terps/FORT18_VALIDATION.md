# `wout → fort.18` 全面审计记录

## 审计目标和证据优先级

生产目标是当前 EPFL TERPSICHORE 1.2：

```text
TERPSICHORE commit 04dcf9af3ceea7ef36198508f2beb5fafd9cef20
tag 1.2
```

审计顺序是：

1. 当前 `srcs/tprgl0_block_ap.f` 中 `EQINVM` 的实际读法；
2. 当前仓库仍附带的 `vmecv92terps.f` 写法；
3. VMEC2000 `read_wout_mod.f90` 对全/半网格的定义；
4. 真实 `wout_*.nc` 的独立数值不变量；
5. STELLOPT pySTEL 只作为差异审计，不作为覆盖当前 TERPSICHORE 读法的
   最终依据。

STELLOPT 本地审计版本：

```text
14b2d44031a5ac905c4f310335915b7d6dab0245
```

`stellopt_kink.f90` 不是官网所述的 pySTEL 转换入口，也不是生产实现依据。
它只适合做补充历史交叉检查；最终实现没有依赖它。

## 最重要的网格结论

### 转换器是否做半网格到全网格转换

没有。

```text
gmnc: 不做 h2fmn
vp:   不做 h2f
iotas/mass/pres/phips: 不做 h2f
```

### TERPSICHORE 到底读取哪种网格

它读取的是混合网格 `fort.18`：

| 数据 | 输入网格 | `EQINVM` 落点 |
|---|---|---|
| R/Z Fourier (`rmnc/zmns`) | VMEC 全网格 `1:NS` | `FRV/FZV(:,0:NI)`，随后 `INTEXT` 内部做全网格到半网格插值 |
| Jacobian Fourier (`gmnc`) | VMEC 半网格，输入第 1 项为轴占位 | `FVJAC(:,0:NI)`；真实 `1:NI` 半网格值直接使用 |
| `iotas/mass/pres/phips/vp` | VMEC 半网格，输入第 1 项为轴占位 | 剖面构造循环明确取输入 `J+1` |

这里 TERPSICHORE 对 R/Z 做的**全网格到半网格**内部插值，不等于转换器对
`gmnc/vp` 做半网格到全网格转换。后者不能做。

## 当前源码逐行证据

`EQINVM` 读 header 后设置：

```fortran
NSIN = NRHO - 1
NI   = NSIN
```

它把 `NS` 个 `gmnc` 记录依次存到：

```fortran
FVJAC(L,J-1) = signz * VJB(M,N,J)
```

所以输入 `J=1` 对应内部索引 0 的轴占位，输入 `J=2:NS` 对应内部
`1:NI` 的真实半网格。

剖面读取后，内部数组明确使用：

```fortran
FTP(J)   = PHIP1(J+1)
FPP(J)   = AIOTAH(J+1) * FTP(J)
PTH(J)   = PRES(J+1)
VPMOM(J) = VOL(J+1)
```

体积计算是：

```fortran
WALF = (2*pi)^2 * SUM(VOL) / (NS-1)
```

第 1 项为零占位，因此这里正好对 `NS-1` 个 VMEC 半网格值积分。

当前仓库自带的 `vmecv92terps.f` 也从旧 VMEC 文本输出只读取
`J=2:NS` 的半网格剖面，显式令第 1 项为零，然后原样写入 `fort.18`：

```fortran
aiota(1)=0; pres(1)=0; amass(1)=0; phip(1)=0; vp(1)=0
WRITE(18,...)(AIOTA,AMASS,PRES*mu0,-PHIP,VP,js=1,NS)
```

它同样直接写 `XJC`，没有对 Jacobian 做 `h2fmn`。

## 独立数值证据

使用不依赖 NetCDF-Fortran、pySTEL 或转换器本身的 NetCDF classic
解析器，递归检查了 STELLOPT `BENCHMARKS` 下 22 个真实
`wout_*.nc` 文件：

- 所有 `vp(1)` 和 `gmnc(:,1)` 都是零轴占位；
- 所有文件逐径向点满足
  `abs(gmnc(m=0,n=0)) = abs(vp)` 到机器精度；
- 原始半网格 `vp` 按 TERPSICHORE 公式得到的体积，相对
  `volume_p` 的最大误差小于 `1.8e-7`；
- 先做 `h2f(vp)` 再用同一公式，体积误差反而为约
  `0.77%–1.59%`。

NCSX 样例：

```text
volume_p                         = 2.962458719794087
4*pi^2*sum(raw_vp)/(NS-1)        = 2.962458484520927
raw relative error               = 7.94e-8
4*pi^2*sum(h2f_vp)/(NS-1)        = 2.992561331034453
h2f relative error               = 1.016%
```

这组数据独立排除了 `vp` 应先转全网格的假设。

## pySTEL 差异说明

当前 STELLOPT `VMEC.read_wout()` 会为了通用后处理，把 `vp` 调用
`h2f`、把 `gmnc` 调用 `h2fmn`。随后
`TERPSICHORE.write_eq_input()` 又直接写这些已经变换的成员。

这条组合路径与当前 TERPSICHORE `EQINVM` 的半网格合同及其自带旧转换器
不一致，也不能通过 `volume_p` 不变量。因此生产转换器不复制该行为。

`xn` 的情况不同：pySTEL 在读 VMEC 时先翻转一次，在写 TERPSICHORE 时又
翻转一次，净效果仍是 NetCDF 原始 `xn`。当前转换器直接保留原始符号，
与 TERPSICHORE 的 `cos(m*theta-n*zeta)`/`sin(m*theta-n*zeta)` 一致。

## 完整字段审计

### Header

```fortran
(1x,1pe22.12,1x,1p3e12.5,8i4,i1)
```

写入：

```text
wb, gamma, 1/NFP, 0,
mnmax_nyq, ns, mpol, ntor, mnmax, 1, itfsq, niter, 0
```

`MPOL/NTOR/NTOR0/MN0/NIT/IFSQ/KPRES` 在当前 `EQINVM` 中读入后不参与
计算；仍按当前 TERPSICHORE 自带转换器与 NetCDF pySTEL 路径能确定的
历史语义填写。真正控制模式读取的是 `MPNT=mnmax_nyq` 和后续每条记录的
`xm/xn`。

### Fourier 数据

- 输出模式表使用 `xm_nyq/xn_nyq`；
- `rmnc/zmns` 按 `(m,n)` 一一映射到 Nyquist 表；
- 高频 Nyquist 槽位的 R/Z 补零；
- `gmnc` 原样写入；
- `(0,0)` 的 `sigc=tauc=1`，其余辅助量为零；
- 只支持 `LASYM=F`。

### 剖面、单位和符号

```text
iotas
mass
pres * (4*pi*1e-7)
-phips
vp
```

这与当前仓库自带转换器的 `PRES*rmu0` 和 `-PHIP` 约定一致。

## 模式表和当前输入读取器

当前代码：

- Boozer 表每行固定读取 37 项，即 `m=0:36`；
- stability 表每行固定读取 56 项，即 `m=0:55`；
- 实际参与 stability 的项只遍历 `m=0:MMS`；
- `NSTA` 由输入注释行中的整数读出，必须满足 `mod(NPER,NSTA)=0`；
- 当前动态分配版本要求额外输入
  `NJ,NK,IVAC,LSSL,LSSD,MMAXDF,NMAXDF`。

转换器始终写足 37/56 项，并精确计算当前模表的 `LSSL/LSSD`。`MMAXDF`
至少为 110，以覆盖读取器固定存在的 `m=0:55` 表；`NMAXDF` 也按两套
模式范围的和/差上限保守设置。Boozer 范围直接包含
`xm_nyq/xn_nyq` 的实际最大值，不再只依赖“Nyquist 约为普通模式两倍”
这一经验关系；同时强制 `LMNB>=mnmax_nyq`，以避开当前源码中
`FVJAC(LMNB,0:NI)` 可能因表太小而越界的问题。

NCSX 教程式模表：

```text
mode-n=1, NFP=3, npertmax=2, MMS=55, active m=0:32
```

独立集合计数结果：

```text
MM/NMIN/NMAX = 32/-16/16
LMNB = 1073
LSSL = 6288
LMNS = 325
LSS  = 871
NJ/NK = 128/64
active n = -7,-5,-4,-2,-1,1,2,4,5,7
```

## 转换器的防静默错误机制

1. 检查 NetCDF 标量、向量、矩阵的秩和维度。
2. 检查有限值、整数模式、`NFP` 整除、唯一性及普通模式到 Nyquist
   模式的一一映射。
3. 检查 Boozer 表覆盖全部 Nyquist 模式且分配槽数足够。
4. 检查半网格轴占位、`gmnc(0,0)` 与 `vp` 的一致性。
5. 检查原始 `vp` 是否重现 `volume_p`；失败直接停止。
6. 按 `EQINVM` 格式回读临时 `fort.18`，逐字段比较并检查记录数和 EOF。
7. 只有全部通过才用原子 `rename()` 安装最终文件。

## 已知边界和仍需完成的端到端验收

转换器主动拒绝超过当前平衡静态数组的输入：

```text
NS > 997
max(m_nyq) > 36
max(abs(n_nyq))/NFP > 30
NJ > 999
NK > 999
LASYM = T
```

本地环境没有目标集群的 GFortran/NetCDF-Fortran，无法代替集群完成最终
二进制验收。目标集群必须同时满足：

```text
volume contract       = PASS
fort.18 content verification: PASS
fort.18 atomic installation: PASS
```

相同转换命令运行两次的 `fort.18` 应通过 `cmp`。随后当前 GCC 编译的
`tpr_ap.x` 必须正常读取，并且其 `PLASMA VOLUME` 与转换日志中的
`VMEC volume_p` 一致到打印精度。旧 NCSX 教程已在官网标注为 old，
其固定本征值或体积不能替代上述新版源码合同和数值不变量。
