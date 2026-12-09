# TERPSICHORE-lyh1

本版本将仓库原有的 TERPSICHORE 1.2 求解器与 `wout2terps` 转换器放入一个可构建的源码目录。整合基线为 `TERPSICHORE-docs` 提交 `3cd5fdaeca99b896259917849eee05ea9f68c2a5`；全部 `.f`、`.f90` 文件保持逐字节不变。`lyh1` 是本地集成版本名，不代表 EPFL 上游发布号。

## 目录

```text
TERPSICHORE-lyh1/
  Makefile                   统一构建入口
  srcs/                      原求解器源码；输出 tpr_ap.x
  wout2terps/                原转换器源码；输出 wout2terps
  tests/                     原回归测试及集成版测试入口
  QAS3_fx_benchmark/          原 benchmark 输入、平衡和参考输出
  README.upstream.md         原 TERPSICHORE README
  LICENSE, NOTICE.md, ...    原许可、声明和贡献说明
```

原 `Documents/` 的资料已在[公开手册](https://yihui-l.github.io/TERPSICHORE-websites/)中整理并按当前源码核对；旧目录已删除，原文件仍可从 Git 历史提交 `8eab93a1acad2d6cd76e553fd393a1119295068e` 恢复。

## 编译

需要 GCC/gfortran、GNU Make、NetCDF-Fortran；回归检查另需 Python 3 标准库。加载所选 GCC/NetCDF 环境后，在本目录执行：

```bash
make
```

生成 `srcs/tpr_ap.x` 和 `wout2terps/wout2terps`。不需要 STELLOPT、pySTEL 或 Intel Fortran。求解器不调用 MPI；如果 NetCDF 环境通过 GCC/OpenMPI wrapper 提供，可指定：

```bash
make FC=mpif90
```

统一入口使用 `nf-config --fflags/--flibs` 查找当前 NetCDF-Fortran，不根据编译器名称或库路径字符串作额外检查。选择另一套安装时：

```bash
make FC=/path/to/gcc/bin/gfortran NF_CONFIG=/path/to/netcdf-fortran/bin/nf-config
```

也可以显式给出库参数：

```bash
make FC=mpif90 \
  NETCDF_FFLAGS='-I/path/to/netcdf-fortran/include -I/path/to/netcdf-c/include' \
  NETCDF_LIBS='-L/path/to/netcdf-fortran/lib -lnetcdff -L/path/to/netcdf-c/lib -lnetcdf'
```

`make solver` 和 `make converter` 可分别编译。原 `srcs/Makefile` 和 `wout2terps/Makefile` 均保留：后者仍含原集群的 GCC 11.2 路径，直接在子目录调用它会使用那些路径；本目录的统一入口会覆盖这些设置。GCC >= 10 的求解器兼容选项通过 `SOLVER_FFLAGS` 传入；转换器保持独立的双精度声明与编译选项，不能给它添加 `-fdefault-real-8`。为适配原模块编译顺序，求解器子构建使用 `-j1`，没有增加 `.mod` 依赖。

更换编译器或编译选项时先执行 `make clean`。

## Input → Process → Output

```text
wout_case.nc
    → wout2terps：读取 VMEC2000 NetCDF、校验并写出
    → fort.18 + terpsichore_input
    → 用户确认扰动谱、边界/壁面与本征求解参数
    → tpr_ap.x：平衡重构、矩阵组装、本征值迭代
    → 运行日志、fort.* 及相关诊断文件
```

在独立的运行目录保存每个算例的输出。以下命令从本版本根目录开始执行，并假定平衡文件已经存在：

```bash
export TERPSICHORE_LYH1_ROOT="$PWD"
mkdir -p runs/case1
cd runs/case1
"$TERPSICHORE_LYH1_ROOT/wout2terps/wout2terps" /absolute/path/wout_case.nc --mode-n 1
# 按研究需求检查/修改 terpsichore_input，然后运行：
"$TERPSICHORE_LYH1_ROOT/srcs/tpr_ap.x" < terpsichore_input > log.output 2>&1
```

转换仍遵守原工具的混合径向网格约定：R/Z 为全网格，Jacobian 与相关剖面保留 VMEC 半网格排列；本次目录整合没有更改网格、模式符号、压力/磁通归一化或任何物理算法。详细映射与支持范围见 [转换器说明](wout2terps/README.md) 和 [转换校验说明](wout2terps/FORT18_VALIDATION.md)。

`wout` 不能唯一确定全部稳定性参数。自动输入模板不能代替边界条件、模谱与本征分支的选择及收敛检查。最终 `WP/WK < 0` 表示该本征解不稳定；一次找到的稳定解不证明整个模族稳定。

## 回归验证

```bash
make test
```

统一测试入口先编译求解器，再将随附 QAS3 输入和 `fort.18` 复制到独立的 `build/benchmark/`，检查程序退出码、有限数值、未收敛分量，以及体积、两个本征值估计、`WP/WK` 和带符号增长率相对参考输出的差异。相对容差为 `5e-5`；CPU 时间和迭代次数不作为逐字匹配要求。日志保留在 `build/benchmark/log.output`。原上游测试脚本保留原样。

该测试使用随附的既有 `fort.18`，覆盖求解器，不是 NetCDF 转换准确性的独立证明。完整流程还需用实际 `wout_*.nc` 验证转换日志中的体积、内容回读和原子安装检查，并比较求解器重构体积。仓库原 benchmark 的 `wout_*.txt` 不能传给 NetCDF 转换器。

本次集成的实际编译、回归和转换检查结果见 [VALIDATION.md](VALIDATION.md)。

## 来源与许可

求解器上游：[EPFL TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore)。上游安装、作者和引用说明完整保存在 [README.upstream.md](README.upstream.md)，原 [LICENSE](LICENSE)、[NOTICE.md](NOTICE.md) 等文件均保留。转换器来自本仓库整合前的 `wout2terps/`，本次不另行推定其许可授权。
