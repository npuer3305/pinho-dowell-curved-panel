# Pinho-Dowell 三维曲板颤振仿真代码

本目录给出第一版可运行内核：将 Pinho 等人的统一 Ritz 壳几何框架用于 Dowell 曲板/壁板颤振模型，并拓展到三维曲面中面。

## 方法主线

给定曲板中面

```text
R = R(xi1, xi2)
```

代码自动计算 Pinho 几何量 `a_{alpha beta}`、`b_{alpha beta}`、`Gamma^gamma_{alpha beta}` 和 `sqrt(a)`，构造三参数薄壳 von Karman 应变

```text
eps^0_{alpha beta}
= 1/2 (u_{alpha|beta} + u_{beta|alpha})
  - b_{alpha beta} w
  + 1/2 w_{|alpha} w_{|beta}.
```

通过 ABD 本构形成结构势能，用 Ritz 正弦基离散 `u1, u2, w`，再叠加 Dowell 一阶准定常/活塞气动力，得到

```text
M qdd + (Cs + Ca) qd + (Ks + Ka) q + fnl(q)
  = Fcurv + Qp + QT.
```

## 快速运行

在 MATLAB 中运行：

```matlab
cd('D:\飞行器壁板可靠性\三维曲板\仿真代码')
run('tests\test_flat_plate_limit.m')
run('examples\demo_curved_panel.m')
```

线性动压扫描：

```matlab
run('examples\scan_flutter_pressure.m')
```

## 目录

- `docs/derivation.md`：建模与响应求解公式。
- `src/geometry`：Pinho 中面几何。
- `src/ritz`：Ritz 基函数。
- `src/core`：矩阵组装、非线性内力、气动力、时域响应。
- `examples`：曲板响应和线性动压扫描示例。
- `tests`：平板退化验证。

## 当前版本假设

- 参数域为矩形，第一版采用正弦 Ritz 基，适合先做简支/位移约束型退化验证。
- 壳模型为三参数 Kirchhoff-Love 浅壳近似，弯曲曲率采用 `kappa = -w_{|alpha beta}`。
- 默认材料为各向同性 ABD；也可在 `cfg.material.ABD` 输入自定义 `6 x 6` ABD 矩阵。
- Dowell 气动采用一阶活塞/准定常形式，流向由 `cfg.aero.flowAngle` 指定。

后续可在同一接口内替换 Pinho 富集三角基、复杂边界条件和复合材料层合 ABD。
