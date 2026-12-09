# 编译、运行与并行边界

`TERPSICHORE-lyh1/Makefile` 是集成入口，分别构建 `srcs/tpr_ap.x` 与 `wout2terps/wout2terps`。它保留原组件 Makefile，通过命令行覆盖提供跨环境配置。[统一Makefile](browse.html?file=Makefile#L1)。

```bash
cd TERPSICHORE-lyh1
make
make test
```

默认FC=gfortran。转换器依赖GCC兼容的NetCDF-Fortran，通过当前 `nf-config --fflags/--flibs` 获取参数。集群的NetCDF若由GCC/OpenMPI构建，可令 `make FC=mpif90`，但应确认wrapper背后的实际编译器和库一致；wrapper名字不是物理计算已并行的证据。

```bash
make FC=/path/to/gfortran NF_CONFIG=/path/to/netcdf-fortran/bin/nf-config
# 或显式覆盖
make FC=mpif90 \
  NETCDF_FFLAGS='-I/netcdf-fortran/include -I/netcdf-c/include' \
  NETCDF_LIBS='-L/netcdf-fortran/lib -lnetcdff -L/netcdf-c/lib -lnetcdf'
```

## 两种精度策略不能混用

求解器的传统 `real` 声明依靠 `-fdefault-real-8` 获得本版本要求的精度；转换器显式使用 `real(real64)`，单独用 `-O2 -std=f2008 -fimplicit-none`。统一入口没有把求解器精度选项传给转换器。GCC>=10 的历史实参接口兼容选项 `-fallow-argument-mismatch` 仅用于旧求解器。它允许已有接口编译，不是任意参数传递正确性的证明。

更换编译器、NetCDF或选项后先 `make clean`，避免混入Intel/GCC不兼容的 `.o/.mod`。原转换器子目录Makefile含先前集群绝对路径；优先使用版本根入口，直接进入子目录则须自行覆盖变量。

## 当前执行仍是CPU串行

公开源码保留历史多任务名称与注释，但当前FOURIN将 `npr=1,nprocs=1`，原多任务循环已注释，集成入口没有加入MPI、OpenMP、GPU或JAX路径。[FOURIN](browse.html?file=srcs/tprgl5_block_ap.f#L513)、[MTASKA](browse.html?file=srcs/tprgl0_block_ap.f#L1608)。`NPROCS` 保持1；不要对这个二进制用 `mpirun -np N` 来期待分布式求解，否则可能是多个程序争写同一组fort文件。

统一构建强制求解器子make使用 `-j1`，目的是遵守原有模块编译顺序；这说的是编译过程，不是新增的运行加速。未来加速应保持能量二次型、边界条件与原始网格语义，并按同一benchmark比较谱、分支与误差。

## 当前验收能力

`make test` 在隔离目录运行随附QAS3 fort.18/control，检查退出码、有限数值、未收敛分量和五个标量。它验证求解器回归，不能覆盖NetCDF转换器所有边界。编译时现有转换器的 `make_case_name` 可能出现GCC/LTO字符串告警；集成版本记录它但未修改该实现。[集成验证记录](TERPSICHORE-lyh1/VALIDATION.md)。

最新两个源码副本的哈希对应关系见网站来源清单。每个算例的计算环境和结果放在各自算例目录，而不是写入通用源码说明。
