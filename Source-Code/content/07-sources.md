# 源码导航与参考依据

网站保存实际 `TERPSICHORE-lyh1/` 源码副本，浏览器中的逐行链接指向这个快照。解释应首先与活动语句核对；旧注释、旧网页、变量名相似都不构成行为一致的证明。

| 文件/入口 | 从这里回答什么问题 |
| --- | --- |
| [materp_ap.f](browse.html?file=srcs/materp_ap.f#L135) | 主处理链、模块调用、阶段计时 |
| [tpr_modules_ap.f](browse.html?file=srcs/tpr_modules_ap.f#L36) | 动态尺寸、默认unit号、模块工作数组 |
| [EQINVM](browse.html?file=srcs/tprgl0_block_ap.f#L256) | 固定格式input、fort.18、混合网格、模式索引 |
| [veqrec/mtaskb](browse.html?file=srcs/tprgl0_block_ap.f#L1037) | VMEC重构到Boozer、度规、伪真空、背景物理量 |
| [STABIN](browse.html?file=srcs/tprgl0_block_ap.f#L1349) | MODELK/NSTA、位移谱、谱和差容量 |
| [tprgl1_block_ap.f](browse.html?file=srcs/tprgl1_block_ap.f#L24) | 相位mθ−nζ、全网格几何与半网格插值 |
| [tprgl2_block_ap.f](browse.html?file=srcs/tprgl2_block_ap.f#L22) | VMTOBO/EXTINT/METRIC/BOPHYS/MERCIER |
| [tprgl3_block_ap.f](browse.html?file=srcs/tprgl3_block_ap.f#L22) | PVI、NOWALL分支、VACMET几何 |
| [tprgl5_block_ap.f](browse.html?file=srcs/tprgl5_block_ap.f#L23) | Fourier积分、势能/动能矩阵、外边界处理 |
| [pamera_block_24.f](browse.html?file=srcs/pamera_block_24.f#L174) | 移位逆迭代、负主元计数、实际分量收敛 |
| [mtasks_ap.f](browse.html?file=srcs/mtasks_ap.f#L166) | NEV循环、ENERGY/PARVEC与后续移位 |
| [wout2terps.f90](browse.html?file=wout2terps/wout2terps.f90#L219) | NetCDF变量检查、模式映射、输出、模板生成 |

## 上游与文献

- [EPFL公共源码仓库](https://gitlab.epfl.ch/spc/public/terpsichore)：求解器上游。当前本地基线的发布记录见[README_tags](browse.html?file=README_tags#L19)：1.1为公开源码发布，1.2修正文档链接。不能据标签名推断所有科学代码的后续变更。
- [STELLOPT TERPSICHORE](https://princetonuniversity.github.io/STELLOPT/TERPSICHORE.html)：接口和用户背景；部分格式与参数说明须与当前源码核对。
- [STELLOPT NCSX教程](https://princetonuniversity.github.io/STELLOPT/Tutorial%20TERPSICHORE%20NCSX)：公开算例背景，页面自身标注旧教程。本站用当前版本同参数对比时保留实际差异。
- [Anderson等，1990年程序说明](https://doi.org/10.1007/978-1-4613-0659-7_8)：方法的原始文献来源；引用要求与作者信息同时见[上游README](TERPSICHORE-lyh1/README.upstream.md)。
- [NCSX Physics Validation Report第5章](https://ncsx.pppl.gov/pvr/Physics_Validation_Report/Chapter_5.pdf)：历史LI383稳定性与高模分支分析。该背景不等于当前所展示教程case就是同一个LI383平衡。

## 证据等级

本网站将源码可证行为、输入生成器默认、案例实测结果、历史文献结论分别标明。没有完整输入、外区模型或原始平衡时，不把“数字看起来相近”升级为严格复现；没有独立转换参考时，也不把内部回读PASS升级为从第一性原理证明无误。

网站改动记录用于持续保留已查明的格式与解释经验。原 `Documents/` 旧目录已删除，历史文档仍保存在源码仓库的 Git 提交 `8eab93a1acad2d6cd76e553fd393a1119295068e` 中；遇到与当前活动语句不同的表述，以本网站注明的源码核对结果为准。
