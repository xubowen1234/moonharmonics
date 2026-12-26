# 参考、依赖与许可证

MoonHarmonics 的生产实现是依据数学公式独立编写的 MoonBit 代码，MIT 许可证，Copyright (c) 2026 xubowen1234。没有复制 SciPy、SHTOOLS 或相邻 MoonBit 项目的源码。归属不表示上述项目为本库背书。

| 项目或资料 | 许可证/用途 | 本仓库边界 |
|---|---|---|
| moonbitlang/core，https://github.com/moonbitlang/core | Apache-2.0；数学、BigInt 精确累加、JSON、基础容器与调试接口 | 工具链提供的运行依赖，未 vendoring 源码 |
| NumPy 2.3.4，https://github.com/numpy/numpy | BSD-3-Clause（项目本身）；数组、范数与误差比较 | 与 SciPy 1.16.3 一起用于开发期验证，不随本包分发 |
| SciPy，https://github.com/scipy/scipy | BSD-3-Clause；开发参考 `sph_harm_y`、`roots_legendre` 、空间 `Rotation`、Padé `expm` 与 SVD `lstsq` | CI 按精确版本安装；本库无 Python 运行时依赖，未复制实现 |
| SHTOOLS，https://github.com/SHTOOLS/SHTOOLS | BSD-3-Clause；成熟球面谱处理能力对照 | 阅读 README、许可证以界定用途与边界，未复制代码，不兼容其所有约定/API |
| Driscoll–Healy DH sampling theorem | 等角球面采样及求积的数学依据；实现 DH1 布局 | 公式独立实现，不包含论文或第三方实现代码；与 SHTOOLS 的接口边界见 `docs/shtools-comparison.md` |
| NIST DLMF 14.30，https://dlmf.nist.gov/14.30 | 球谐数学定义的参考入口 | 本轮抓取正文失败，不能把链接当成已读取全文的证据；公式由解析测试及独立数值参考验证 |

Gauss–Legendre、归一化关联 Legendre 递推、Householder QR、Laplace–Beltrami 特征值与球面余弦卷积使用通用数学算法。测试中的解析数值和实时计算的 SciPy 对照结果不构成对上游实现代码的复制。没有来源不明的数据包或训练数据随发布物分发。

0.2.0 的角动量三对角生成元、实/复系数换基和分步 Taylor 指数作用依据数学关系独立实现。0.2.9 改为从二项式端点递推实 Wigner 矩阵元，同样依据数学恒等式独立实现。SciPy 的空间旋转与 Padé 指数仅用于开发期交叉验证，没有复制其旋转、矩阵指数或归一化转换代码。

分发本库源码或实质部分时保留 `LICENSE` 中的版权和许可声明。MoonCakes 源码包不捆绑 core、Python、第三方数值库、安装包或参考数据。若另行分发含 core 的编译产物，请按实际包含的组件保留 Apache-2.0 许可和适用的 `NOTICE` 等声明；例如本次工具链的 core 对 `math/hypot.mbt` 注明了 fdlibm 来源。若转发 NumPy、SciPy 的二进制包，还须核对各自随包的许可证及其内含组件的声明，本库 MIT 许可不覆盖这些组件。
