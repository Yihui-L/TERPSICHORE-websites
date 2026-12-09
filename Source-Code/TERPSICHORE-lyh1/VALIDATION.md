# TERPSICHORE-lyh1 集成验证

日期：2026-12-09。基线：`TERPSICHORE-docs@3cd5fdaeca99b896259917849eee05ea9f68c2a5`。

## 内容完整性

- 原 `TERPSICHORE/` 内文件整体迁入版本根，原 README 改名为 `README.upstream.md`。
- 原 `wout2terps/` 整体迁入版本内的同名子目录。
- 除 `.gitignore` 增加构建输出规则外，原求解器、转换器、Makefile、benchmark、许可及声明文件均按 Git 基线逐字节核对一致。
- 集成校验时，仓库 `Documents/` 的三个文件逐字节保持不变。后续经用户确认删除旧目录，原文件保留在 Git 历史提交 `8eab93a1acad2d6cd76e553fd393a1119295068e`；这一文档整理未改动物理源码或上述校验结果。
- 新增统一 Makefile、版本说明、回归检查脚本及本验证记录。没有修改方程、离散方法、精度声明、径向网格映射或 Fourier 符号约定。

## 编译与求解器回归

在 Linux x86-64、GNU Fortran 11.4.0、系统 NetCDF-Fortran 环境运行：

```bash
make
make test
```

两个可执行程序均编译成功。求解器使用 `-fdefault-real-8 -O3 -fbacktrace -fallow-argument-mismatch -fbounds-check`；转换器使用 `-O2 -std=f2008 -fimplicit-none`，NetCDF 参数取自 `nf-config`。

| 检查量 | 本次结果 | 随附参考值 |
| --- | ---: | ---: |
| 等离子体体积 | 8.316997E+01 | 8.316997E+01 |
| Rayleigh quotient | -4.870620E-05 | -4.870620E-05 |
| Normalization eigenvalue | -4.870620E-05 | -4.870620E-05 |
| WP/WK | -4.870618360E-05 | -4.870618360E-05 |
| 带符号增长率 | +8.315076740E-03 | +8.315076740E-03 |

程序退出码为 0，X/Y 未收敛分量均为 0；以上标量在输出精度上相同。CPU 时间未作为比对指标。

GCC 的 LTO 编译同时报告了原转换器 `make_case_name` 的 `-Wstringop-overflow` 告警。此次保留原源码；下面的默认名称生成及 N=1 转换运行成功。此记录不把该告警当作已修复的问题。

## NetCDF 转换运行检查

使用已有 STELLOPT 教程样本 `wout_ncsx_c09r00_fixed.nc`，未将额外样本或运行产物加入仓库。

输入 SHA-256：`1005d81729366118ed51926c51b99b08bea21cfa77bb6f2874774632fb0a1e99`。

```bash
wout2terps wout_ncsx_c09r00_fixed.nc --mode-n 1 --npertmax 2 --msmax 32
```

- `NFP=3`、`NS=49`、普通/Nyquist 模数均为 137。
- VMEC `volume_p=2.96281416`，VP 重建体积 `2.96281333`，相对误差 `2.7824E-07`，通过转换器体积校验。
- `fort.18` 完整回读 13476 条记录；内容校验和原子安装均 PASS。
- 生成 `fort.18` 与 `terpsichore_input` 两个文件；重复执行后，两个文件分别逐字节相同。
- `fort.18` SHA-256：`adc44fad131f98ddef0052e055655cbc2be2f2f7a62442de1b0eb2acd0b2f834`。
- `terpsichore_input` SHA-256：`23b874faa921dc7876663068b01998d3389e9a161ca3434e7421d6c84fe13356`。

该项验证编译后的转换器能够读取现有 NetCDF 样本并重复生成两个文件。内部回读校验不等于独立物理验证；本次未新增宣称 NCSX 稳定性 benchmark 已复现，也未更改既有转换准确性结论。
