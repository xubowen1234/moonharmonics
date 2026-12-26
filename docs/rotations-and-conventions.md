# 空间旋转与系数互操作

## 主动 SO(3) 旋转

`Spectrum::rotate_zyz(alpha,beta,gamma)` 作用矩阵为 `Rz(alpha) Ry(beta) Rz(gamma)`。采用右手坐标系，参数为弧度，矩阵从右往左作用。新的场满足 `g(d)=f(R^-1 d)`。这包括任意三维正旋转，不包括反射。

```moonbit
let rotated = field.rotate_zyz(0.4, 0.8, -1.2).unwrap()
let target = direction.rotate_zyz(0.4, 0.8, -1.2).unwrap()
// rotated.evaluate(target) 约等于 field.evaluate(direction)
let restored = rotated.rotate_zyz(1.2, -0.8, -0.4).unwrap()
```

`rotate_z` 保留正弦/余弦二元操作。`rotate_y` 对每个绝对阶次对 `m >= n >= 0`，从 `l=m` 的二项式端点开始，沿 `l` 向上递推 Wigner 矩阵元。对符号列 `k=±n`，记 `R_l = sqrt((l²-m²)(l²-n²))`，递推式为：

```text
d_l = l(2l-1)/R_l * (cos(beta)-mk/(l(l-1))) * d_(l-1)
      - l R_(l-1)/((l-1)R_l) * d_(l-2)
```

`m=n=0` 单独使用勒让德递推。一般角度分开递推两个符号列，避免小列被大列淹没；接近直角时直接递推实基底对应的和与差，保留奇偶对称性。小角度的正弦幂延后还原。矩阵的另一半用 `D(-beta)=D(beta)^T` 得到。方向旋转保留可精确表示的离散经度，普通角度不吸附到附近节点。

递推只复用矩阵元，不混合不同 `l` 带的输入；精确算术下逐带能量不变。64 阶测试检查逆变换、组合、任意点求值和能量。独立参考使用 SciPy 空间旋转后的球谐及稠密 Padé 指数验证。总工作量为 `O(L^3)`，包含输出在内存储为 `O(L^2)`。不提供实时处理时限保证。

所有角必须有限且绝对值不超过 `1e12`，超范围返回错误。极大合法角在浮点约化中仍可能损失精度；高精度应用应先提供接近一个周期的角度。

## 三种归一化、两种相位、三种排列

`from_convention` 导入外部展开系数；`to_convention` 导出。两个函数均显式指定以下三个参数，不猜测来源。

| 归一化 | 外部基相对正交归一实基 R_lm 的因子 k_l | 单个基的球面积分平方 |
|---|---|---|
| `Orthonormal` | 1 | 1 |
| `FourPi` | sqrt(4*pi) | 4*pi |
| `Schmidt` | sqrt(4*pi/(2*l+1)) | 4*pi/(2*l+1) |

`CondonShortley` 保留本库的 CS 相位；`PhaseFree` 相对本库基再乘 `s_m=(-1)^|m|`。所以外部基 `B_lm=k_l*s_m*R_lm`，外部**展开系数**导入时乘 `k_l*s_m`，导出时除以该因子；不要将这个方向直接用于基函数采样值。

`FourPi + PhaseFree + Signed` 表示 N3D/ACN，`Schmidt + PhaseFree + Signed` 表示 SN3D/ACN。`from_sn3d` / `to_sn3d` 是后一组合的便利接口。其他组合须把三项参数连同数组一起保存在调用方的数据协议中。

每带从 `l*l` 开始，各排列中的 l=2 示例为：

| 排列 | m 顺序 | 对规范带 `[a_-2,a_-1,a_0,a_1,a_2]` 的导出结果（不改变相位及归一化） |
|---|---|---|
| `Signed` | -2,-1,0,+1,+2 | `[a_-2,a_-1,a_0,a_1,a_2]` |
| `Interleaved` | 0,+1,-1,+2,-2 | `[a_0,a_1,a_-1,a_2,a_-2]` |
| `CosineThenSine` | 0,+1,+2,-1,-2 | `[a_0,a_1,a_2,a_-1,a_-2]` |

```moonbit
let field = @h.Spectrum::from_convention(
  1, [1.0, 2.0, 3.0, 4.0], @h.Schmidt, @h.PhaseFree, @h.Signed,
).unwrap()
let n3d_acn = field.to_convention(@h.FourPi, @h.PhaseFree, @h.Signed).unwrap()
// n3d_acn 约为 [1,2/sqrt(3),3/sqrt(3),4/sqrt(3)]
```

支持 0..64 阶完整实系数带，长度必须恰为 `(L+1)^2`。形状错误、非有限值和转换溢出会返回错误；构造和访问均防御复制。未支持 FuMa 的整体通道/权重规则、任意厂家声道标记、未归一化阶乘型基或复球谐输入。JSON v1 仍只存规范内部约定，未改变格式或自动接受外部标签。
