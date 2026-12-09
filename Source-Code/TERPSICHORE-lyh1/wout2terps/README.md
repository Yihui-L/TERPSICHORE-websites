# `wout2terps`：VMEC2000 NetCDF 到当前 TERPSICHORE

## 结论先行

一次命令生成 TERPSICHORE 所需的两个文件：

```bash
./wout2terps /path/to/wout_case.nc
```

输出：

```text
fort.18
terpsichore_input
```

本工具的生产目标是 EPFL TERPSICHORE 1.2 当前源码，而不是旧版
STELLOPT NCSX 教程的数值输出。

### 径向网格合同

`fort.18` 是混合网格文件，不是“所有变量都在全网格”：

| 变量 | VMEC2000 网格 | 转换器是否插值 | TERPSICHORE 的处理 |
|---|---|---:|---|
| `rmnc`, `zmns` | 全网格，`1:NS` | 否 | 先读入全网格；内部再把 R/Z 全网格插值到半网格 |
| `gmnc` | 半网格；第 1 项为轴占位，`2:NS` 为 `NS-1` 个有效值 | 否 | 作为 Jacobian 半网格系数直接使用 |
| `iotas`, `mass`, `pres`, `phips`, `vp` | 半网格；同样有第 1 项轴占位 | 否 | 建立内部 `NI=NS-1` 数组时读取输入的 `J+1` |

因此，转换器**没有使用半网格到全网格转换**。特别是：

```text
gmnc_out = gmnc
vp_out   = vp
```

当前 TERPSICHORE `EQINVM` 令 `NI=NRHO-1`，把输入的第 1 个径向项映射为
内部索引 0；`gmnc` 在内部索引 `1:NI` 上就是 VMEC 的真实半网格数据。
剖面量则明确用 `PHIP1(J+1)`、`AIOTAH(J+1)`、`PRES(J+1)` 和
`VOL(J+1)`。不要预先对 `gmnc` 或 `vp` 做 `h2f/h2fmn`。

## 编译环境

加载同一套 GCC 11.2.0/OpenMPI/NetCDF：

```bash
module purge
module load gcc/11.2.0
module load openmpi/4.1.1-gcc-11.2.0
module load intel-oneapi-mkl/2024.1.0
module load fftw/3.3.10-gcc-11.2.0
module load hdf5/1.12.2-gcc-11.2.0-openmpi
module load netcdf-c/4.9.0-gcc-11.2.0-hdf5-openmpi
module load netcdf-fortran/4.5.3-gcc-11.2.0-hdf5-openmpi
```

Makefile 已固定使用：

```text
mpif90:
/dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/openmpi-4.1.1-egtinuxvgdi5ovkxtghzb545kduqoagk/bin/mpif90

NetCDF-C:
/dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/netcdf-c-4.9.0-tcx4lh3swqywfa2jdt4yedmj7j6cwexk

NetCDF-Fortran:
/dssg/opt/icelake/linux-centos8-icelake/gcc-11.2.0/netcdf-fortran-4.5.3-m23g5zxme62l6mxeptfhoqdhs3ufq3en
```

编译：

```bash
make clean
make
```

Makefile 不调用 `nf-config`/`nc-config`，也不链接 Intel Fortran 运行库。
转换器不需要 MPI 通信；这里使用 `mpif90` 只是为了与所选
NetCDF-Fortran 的 GCC/OpenMPI 工具链保持一致。

建议编译和运行转换器时不要把 SIMSOPT 虚拟环境的 `lib` 放在
`LD_LIBRARY_PATH` 最前面，以免抢先装入另一套 MPI/HDF5/NetCDF。

TERPSICHORE 本体也应完全使用 GCC Makefile 重新干净编译：

```bash
cd /path/to/terpsichore/srcs
make clean
make
```

## 使用

默认生成 `n=1` 模族及一个可运行的控制文件模板：

```bash
./wout2terps /path/to/wout_case.nc
```

常用选项：

```bash
./wout2terps wout_case.nc \
  --mode-n 1 \
  --npertmax 2 \
  --mms 55 \
  --msmax 32 \
  --fort18 fort.18 \
  --input terpsichore_input
```

- `--mode-n`：扰动模族。
- `--npertmax`：在 `±mode-n` 两侧包含多少个 `NFP` sideband。
- `--mms`：输入表声明的最大 `m`；当前读取器固定读取 `m=0:55`。
- `--msmax`：实际置 1 的最大扰动 `m`；默认等于 `MMS`。

对旧 NCSX 教程的 325 个扰动模式，模表设置是：

```bash
--mode-n 1 --npertmax 2 --mms 55 --msmax 32
```

它给出：

```text
MM/NMIN/NMAX = 32/-16/16
LMNB = 1073
LSSL = 6288
LMNS = 325
LSS  = 871
NJ/NK = 128/64
```

这只复现模表范围，并不自动保证 wall、压力/电流重构、网格和本征值初值
与旧教程完全相同。

运行：

```bash
./tpr_ap.x < terpsichore_input
```

## `fort.18` 的精确字段映射

header 格式：

```fortran
(1x,1pe22.12,1x,1p3e12.5,8i4,i1)
```

| `EQINVM` 名称 | 写入值 | 说明 |
|---|---|---|
| `VOLI` | `wb` | VMEC 边界环向磁通 |
| `GAM` | `gamma` | VMEC `gamma` |
| `ENM1` | `1/NFP` | TERPSICHORE 据此恢复 `NPER` |
| `ALPHA` | `0` | 非螺旋对称分支 |
| `MPNT` | `mnmax_nyq` | 实际读取的平衡模式数 |
| `NRHO` | `ns` | 输入径向记录数 |
| `MPOL` | `mpol` | VMEC 平衡截断；当前求解器读取但不再使用 |
| `NTOR` | `ntor` | VMEC 平衡截断；当前求解器读取但不再使用 |
| `NTOR0` | `mnmax` | 保留当前 TERPSICHORE 自带转换器的旧 header 语义 |
| `MN0` | `1` | 旧 header 字段 |
| `NIT` | `itfsq` | 与当前 pySTEL NetCDF 路径一致；求解器不使用 |
| `IFSQ` | `niter` | 与当前 pySTEL NetCDF 路径一致；求解器不使用 |
| `KPRES` | `0` | 标准 VMEC 分支 |

每个径向索引、每个 Nyquist 模式写两行：

```text
xm_nyq, xn_nyq, Rmn, Zmn, gmnc
sigc,   tauc,   0,   0
```

- `rmnc/zmns` 按完全相同的 `(m,n)` 映射到 Nyquist 模式表；
- Nyquist 表中没有普通 R/Z 模式的槽位补零；
- 只在 `(m,n)=(0,0)` 写 `sigc=tauc=1`；
- `gmnc` 原样写入，不做径向插值；
- `xn` 保留 NetCDF 原始符号。TERPSICHORE 使用
  `cos(m*theta-n*zeta)`/`sin(m*theta-n*zeta)`。

最后写入 `NS` 组剖面：

```text
iotas, mass, pres*mu0, -phips, vp
```

`iotas/mass/pres/phips/vp` 均保留 VMEC 半网格排列。`pres` 在
`wout_*.nc` 中是 Pa，乘 `mu0` 后恢复 TERPSICHORE 所需的内部量；
`phips` 按 TERPSICHORE 历史约定取负号。

## 内置正确性检查

转换器在写文件前检查：

- NetCDF 变量秩和每一维长度；
- NaN/Inf；
- 模数整数性、`xn` 对 `NFP` 的整除性及模式唯一性；
- 普通 R/Z 模式是否各自在 Nyquist 表中恰好出现一次；
- Boozer 表是否覆盖全部 Nyquist `(m,n)`，且 `LMNB>=mnmax_nyq`；
- 所有半网格变量第 1 项是否为轴占位值；
- `|gmnc(m=0,n=0)|` 是否逐径向点等于 `|vp|`；
- `4*pi^2*sum(vp)/(NS-1)` 是否重现 NetCDF 的 `volume_p`。

最后一项直接验证 TERPSICHORE 使用的半网格合同。成功日志必须包含：

```text
volume contract       = PASS
fort.18 content verification: PASS
fort.18 atomic installation: PASS
```

程序先写临时文件，再用 `EQINVM` 的格式完整回读 header、所有模式行和所有
剖面行；记录数和 EOF 也必须正确。只有全部通过才原子替换最终
`fort.18`，失败时保留原文件。

当前 TERPSICHORE 1.2 的静态平衡数组还要求：

```text
ns <= 997
max(xm_nyq) <= 36
max(abs(xn_nyq))/NFP <= 30
NJ <= 999
NK <= 999
```

`LASYM=T` 也会被拒绝，因为当前 `fort.18/EQINVM` 路径只有恒星器对称的
`R-cos/Z-sin` 数据槽。

## `terpsichore_input` 的边界

自动生成文件是**可运行模板**，不是由 `wout` 唯一决定的物理输入。

可从 `wout` 确定或安全派生：

- `NFP`、平衡模式范围、`NI=NS-1`；
- Boozer 模式表的基础范围；
- `QONAX=1/iotaf(1)`、轴位置；
- 满足当前动态分配所需的 `NJ/NK/IVAC/LSSL/LSSD/MMAXDF/NMAXDF`。

不能由 `wout` 唯一确定：

- 研究哪个 `mode-n` 和 sideband 范围；
- 扰动模谱收敛截断；
- 真空层分辨率和 wall 模型/位置；
- `LCURRF`、`LPRESS`、`MODELK`；
- `AL0`、`NITMAX`、`EPSPAM` 等本征求解设置。

模板默认采用：

```text
mode-n   = 1
npertmax = 3
MMS      = 55
MSMAX    = MMS
MODELK   = 1
NSTA     = NFP
LCURRF   = 1
LPRESS   = 2
LMESHV   = 3
NOWALL   = -2
NEV      = 1
NITMAX   = 1500
AL0      = -5.0E-3
EPSPAM   = 1.0E-4
```

`NOWALL=-2` 使用 TERPSICHORE 的解析/伪真空壁构造，不读取 VMEC `mgrid`
文件。正式本征值必须对模谱、`NJ/NK`、`IVAC`、wall 和求解参数做收敛
检查。

## 集群验收流程

转换并保存日志：

```bash
./wout2terps /absolute/path/wout_case.nc --mode-n 1 2>&1 | tee convert.log
grep -F 'volume contract       = PASS' convert.log
grep -F 'fort.18 content verification: PASS' convert.log
grep -F 'fort.18 atomic installation: PASS' convert.log
```

确定性复现：

```bash
cp fort.18 fort.18.first
./wout2terps /absolute/path/wout_case.nc --mode-n 1
cmp --silent fort.18.first fort.18
sha256sum fort.18
```

随后让当前 GCC 编译的 TERPSICHORE 消费文件：

```bash
./tpr_ap.x < terpsichore_input 2>&1 | tee terpsichore.log
```

TERPSICHORE 输出的 `PLASMA VOLUME` 应与转换日志中的 `VMEC volume_p`
一致到输出舍入误差。不要再把旧教程的固定体积数值当作新版转换的判据。

最后确认没有 Intel Fortran 运行库：

```bash
ldd ./wout2terps | grep -Ei 'ifcore|ifport|imf|svml'
ldd ./tpr_ap.x   | grep -Ei 'ifcore|ifport|imf|svml'
```

两条命令都应无输出；应能看到 `libgfortran` 和所选 GCC/OpenMPI 版
NetCDF/HDF5 依赖。
