# TERPSICHORE 理想 MHD 稳定性手册与官方算例

[进入 TERPSICHORE 手册与算例](https://yihui-l.github.io/TERPSICHORE-websites/)

| 栏目 | 内容 |
| --- | --- |
| [源码知识](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/) | 物理模型、IPO、平衡重构、本征求解、输入参数及结果分析。 |
| [改动记录](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/lyh1.html) | 上游与 lyh1 集成的边界、wout2terps 的网格/符号/归一化及校验范围。 |
| [NCSX 官方教程重算](https://yihui-l.github.io/TERPSICHORE-websites/EX-NCSX-official/) | 按官方控制参数运行 lyh1，量化差异并检查历史参考的收敛状态。 |
| [QAS3 上游回归](https://yihui-l.github.io/TERPSICHORE-websites/EX-QAS3-official/) | 随附输入与 fort.18 的求解器回归，不将其标作 Li383。 |

稳定性结论对应具体本征分支和边界条件。历史教程输出不是自动成立的收敛基准；转换器的内容回读也不构成独立物理正确性证明。各页保留输入、参考来源、重算结果与限制。

GitHub Pages 从 `main:/` 发布。`Source-Code/` 保存实际源码副本、文章、字体许可与构建工具；每个算例在根目录下独立保存输入、对比数据、图表和复现脚本。源码版本及 SHA-256 见 [SOURCE_VERSION.json](Source-Code/SOURCE_VERSION.json)。私有维护仓库为 [TERPSICHORE-docs](https://github.com/Yihui-L/TERPSICHORE-docs)。

构建：`python -m pip install -r Source-Code/tools/requirements.txt`，然后 `python Source-Code/tools/build_site.py`、`python Source-Code/tools/check_site.py`。本机预览执行 `python -m http.server 8000`，打开 `http://localhost:8000/`。
