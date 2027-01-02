# TERPSICHORE-lyh2 验证与复现

本文件说明如何验证，不把未执行或跳过的测试算作通过。以下各节从版本目录开始，使用 [README](README.md) 中安装的可编辑环境。完整算例需要外部文件；每次使用新的运行目录，避免混入上一次的 `fort.*` 和二进制文件。

## 1. 不依赖参考程序的检查

```sh
python -m pytest -q -rs
python -m pytest -q -rs tests/test_solver.py tests/test_boozer.py -k warp
```

第一条覆盖固定列控制往返、混合网格和符号、正则轴、直接角积分、制造解、真空与边界、单元能量、平行位移及小矩阵的稠密广义本征值对照。第二条单独检查 Warp：缺少 `warp-lang` 会跳过；有 Warp 但无 CUDA 时只检查 Warp CPU。要声明 CUDA 覆盖，请在同一环境确认设备，并实际以 `--device cuda` 运行：

```sh
python -c 'import warp as wp; wp.init(); assert wp.is_cuda_available(); print(wp.get_device("cuda"))'
```

可选外部平衡测试如下，三条命令互相独立：

```sh
TERPS_NCSX_DIR=fixtures/ncsx python -m pytest -q tests/test_equilibrium.py -k ncsx_reference
TERPS_QAS3_DIR=fixtures/qas3 python -m pytest -q tests/test_equilibrium.py -k qas3_vmec852
TERPS_DESC_H5=examples/desc-ncsx.h5 python -m pytest -q tests/test_equilibrium.py -k desc_roundtrip
```

- `fixtures/ncsx/` 须同时提供 `wout_ncsx_c09r00_fixed.nc` 和对应的独立参考 `fort.18`。此测试逐字节比较，不应拿本次转换输出充当参考。格式、精度或谱顺序差异也会使测试失败。
- `fixtures/qas3/` 需要上游的 `wout_QAS3_fx_cur75_bench.txt` 和 `fort.18`。测试逐项核对模式、系数和剖面，并检查兼容导出的字节。只有此类对照测试需要同时持有两种格式。
- DESC 测试需要安装 `.[desc]` 并提供可信 HDF5。按默认导出分辨率生成 VMEC 中间文件，再从该文件转换、核对哈希。它检查两条入口的一致性，不证明导出的平衡已收敛，也不等于复算 `desc.toml` 指定的磁面数。

## 2. 构建原生对照与导出

使用 GNU Make 和支持 `-fallow-argument-mismatch` 的 gfortran。下文假设已有上游 QAS3 的 `examples/wout_QAS3_fx_cur75_bench.txt`。先运行：

```sh
make PYTHON=python FC=gfortran
terpsichore prepare examples/qas3.toml -o runs/audit/modules-QAS3
terpsichore prepare examples/qas3.toml -o runs/audit/check-QAS3
(
  cd runs/audit/modules-QAS3 || exit 1
  TERPS_FIELDS=1 TERPS_EXPORT=1 TERPS_CAPTURE=0 TERPS_IMPORT=0 \
    ../../../build/tpr_ap.x < terpsichore_input > solver.log 2>&1
)
```

[Makefile](Makefile) 将 `native/srcs/` 复制到 `build/`，只在副本上执行 [geometry.py](native_export/geometry.py) 和 [instrument.py](native_export/instrument.py)。除审计读写外，构建副本去掉对已释放 `PHIP1` 的无效读取，并将未定义的 RMU 槽置零。不要把填充值当作物理结果。保留默认实数 8 字节、整数 4 字节与单本征对限制；更换编译器或选项后用 `make -B` 强制重建。

| 控制变量 | 作用和产物 |
| --- | --- |
| `TERPS_FIELDS=1` | VEQREC 后导出 `veqrec.bin`，FOURIN 前导出 `fields.bin`（`TERPSF02`）；若未同时开启 EXPORT，在这里结束 |
| `TERPS_EXPORT=1` | FILTER 校正后、施加移位前导出 `pencil.bin`（`TERPSWK2`）；若未开启 CAPTURE，导出后结束，不会运行 PAMERA |
| `TERPS_CAPTURE=1` | 求解或导入后、ENERGY 前保存交错 X/Y 的 `reference.bin`，无长度头 |
| `TERPS_IMPORT=1` | 改读 `vector.bin`，跳过 PAMERA，运行原生后处理；与 EXPORT 互斥，须关闭 FIELDS。用 `terpsichore.matrix.write_vector` 写入，含 32 位长度头，不能直接复制 `reference.bin` |

上述文件均为小端流，不带 Fortran 顺序记录标记。各控制变量只对当前子命令生效。原生程序可能以普通 STOP 提前结束；应检查文件存在、能完整读回，再判断是否完成。

## 3. 分离重构、积分与装配误差

```sh
TERPS_VEQREC_DIR=runs/audit/modules-QAS3 python -m pytest -q -s tests/test_reconstruct.py -k test_veqrec
TERPS_VARIANTS_DIR=runs/audit python -m pytest -q -s tests/test_variants.py
```

第一项使用同目录的 `fort.18`、`veqrec.bin` 和 `config.toml`；仅当配置在别处时设置 `TERPS_CONFIG`。第二项使用 `modules-QAS3/fort.18`、`check-QAS3/config.toml` 和 `build/tpr_ap.x`，会在指定目录下建立临时计算目录。它将边界改为固定，缩减为 18 个位移谐波，测试四种 `modelk`。这不是原参数 QAS3 本征值 benchmark。

[分支测试](tests/test_variants.py)按字段和矩阵块计算 `max(abs(a-b))/max(1,max(abs(b)))`。参考场输入下的独立装配阈值为 `1e-10`；从平衡重新计算的场和矩阵阈值为 `1e-6`。还会检查动能子块负方向及 Y 耦合退化。发现负方向可以否定半正定性，未发现不能证明整体正定。

可对第 2 节保留的**完整** QAS3 谱直接打印两条路径的各块偏差。下例不调用本征求解器，输出为误差报告，不自动判定通过：

```sh
python - <<'PY'
from pathlib import Path
import numpy as np
from terpsichore.config import load_config
from terpsichore.pipeline import mapped_fields
from terpsichore.fourier import read_fields, coefficients
from terpsichore.elements import assemble
from terpsichore.matrix import load_matrix

d = Path("runs/audit/modules-QAS3")
p = load_matrix(d / "pencil.bin")
for route in ("native-fields", "python-fields"):
    f = (read_fields(d / "fields.bin") if route == "native-fields"
         else mapped_fields(d / "fort.18", load_config(d / "config.toml")))
    q = assemble(f, coefficients(f))
    for key in ("m", "n", "s"):
        np.testing.assert_allclose(getattr(q, key), getattr(p, key), rtol=1e-13, atol=1e-14)
    for form in ("W", "K"):
        for key in ("B", "C", "D", "E", "G"):
            a = getattr(getattr(q, form), key)
            b = getattr(getattr(p, form), key)
            assert a.shape == b.shape
            print(route, form, key, np.max(abs(a-b)) / max(1., np.max(abs(b))))
    del q, f
PY
```

若仅第二条路径偏差大，先核对 VEQREC、Boozer 映射与外区；若第一条路径也异常，先检查角向投影、块转置和边界条件。不要再对导出后的 W 变号。

## 4. 原参数本征对与验收

```sh
terpsichore run examples/qas3.toml -o runs/audit/python --device cpu --threads 1
terpsichore run examples/qas3.toml -o runs/audit/reference --solver reference --device cpu --threads 1
TERPS_AUDIT_DIR=runs/audit/reference python -m pytest -q tests/test_matrix.py -k captured_vector
```

参考路径要求 `runtime.eigenpairs=1`，自动启用 EXPORT 和 CAPTURE。最后一项用 `pencil.bin`、`reference.bin` 和 `fort.22` 比较归一化、二次型、Rayleigh 商以及等离子体区逐单元能量；不重新求解。若参考程序生成了 `results.json` 但退出码为 2，仍可单独执行这项检查；这不改变未验收状态。

1. 先核对两份 `preparation.json` 的平衡哈希、谱和网格，以及生效的物理选项、边界、移位。保留编译器版本、运行环境和日志。
2. 在原方程上比较 `λ = zᵀWz / zᵀKz` 与 `r = ‖Wz−λKz‖₂ / (‖Wz‖₂ + |λ| ‖Kz‖₂)`。程序同时要求动能为正、残差不超过阈值及 `modelk` 为 0 或 1。PAMERA 的向量分量变化判据不等价于该残差。
3. Python 向量按绝对动能归一；PAMERA 按 X、Y 联合欧氏范数归一。不能直接比较原始 WP、WK 或带符号振幅。先统一尺度与整体符号，核对模号和径向形状；近简并时应比较子空间。
4. 最后改变移位、角向和径向分辨率、两张谱表及外区网格，跟踪同一分支。非正壁半径的运行仅作程序回归；模型有效性、网格收敛及真实装置稳定性需要分别论证。

## 5. 多本征对与版本回放

- 设好第 1 节的 `TERPS_QAS3_DIR` 后，运行 `python -m pytest -q tests/test_solver.py -k two_pairs`。该测试从 8.52 文本平衡直接求两对，检查两支残差、动能 Gram 独立性、壁面警告、`rmu_all` 和旧 `rmu` 的逐项对应。它改变了请求对数，不计入单对计时。
- 对每个输入做 CPU 单线程、CPU 多线程与 CUDA 比较。外部墙钟须包含启动、读写与后处理；记录线程亲和性，先预热编译缓存，按正序和逆序交替各版本。多线程单次数据仅供诊断。
- 重新装配同一份基准矩阵，把各版本输出的 `xi` 与 `eta` 交错排列成向量，按第 4 节回代并重算 Rayleigh 商。用整体符号对齐单根，简并簇应比较子空间。原生对照的两边都读同一份格式化的 `fort.18`，不可混入内存全精度输入。
- [公开回归记录](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/validation.html#benchmark)单列直接输入、旧版定列对照和各自的限制。
