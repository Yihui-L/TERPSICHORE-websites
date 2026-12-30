# TERPSICHORE-lyh2 理想 MHD 稳定性手册

[进入 TERPSICHORE-lyh2 手册与算例](https://yihui-l.github.io/TERPSICHORE-websites/)

| 栏目 | 内容 |
| --- | --- |
| [使用手册](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/physics.html) | [2.1.0 安装与运行](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/build.html)：TOML 加 VMEC 或 DESC 平衡即可求解，无需 fort.18。 |
| [输入参数表](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/parameters.html) | 按 TOML 分组查看含义、单位、取值建议和源码。 |
| [TERPSICHORE-lyh2 改动记录](https://yihui-l.github.io/TERPSICHORE-websites/Source-Code/lyh2.html) | Python 重构、Warp 加速、平衡转换和分模块检查。 |
| [算例](https://yihui-l.github.io/TERPSICHORE-websites/#cases) | [QAS3 上游回归](EX-QAS3-official/) 和 [NCSX 教程对照](EX-NCSX-official/)，附 lyh1 与 lyh2 CPU、CUDA 的同输入耗时和原方程残差。 |

QAS3 用于离散实现回归，规定壁面存在几何问题；NCSX 用原始矩阵区分分量停止与本征对收敛，未复现历史教程。单个本征对通过残差检查不等于全谱或网格收敛。

GitHub Pages 从 `main:/` 发布。[Source-Code](Source-Code/) 保存[源码副本](Source-Code/TERPSICHORE-lyh2/)、[版本及校验值](Source-Code/SOURCE_VERSION.json)、手册和构建工具。每个 `EX-*` 目录独立保存输入、数据和图表。仓库根目录执行 `python -m http.server 8000` 后访问 <http://localhost:8000/>。
