# Pinho-Dowell 三维曲板颤振仿真代码

本项目用于建立和求解三参数三维曲板/壁板的非线性气动弹性响应模型。代码保留 MATLAB 三参数位移场 `u1, u2, w`，其余建模环节尽量对标 ShellPy 的三参数 Sanders-Koiter 分支，并耦合 Dowell 一阶活塞/准定常气动力。

最终降阶方程为：

```text
M qdd + (Cs + Ca) qd + (Ks + Ka) q + fnl(q)
  = Fcurv + Qp + QT
```

其中 `q=[u1 模态; u2 模态; w 模态]`。

## 快速开始

在 MATLAB 中运行：

```matlab
cd("D:\飞行器壁板可靠性\三维曲板\仿真代码")
addpath(genpath("src"))
```

运行项目测试：

```matlab
results = runtests("tests");
assertSuccess(results)
```

运行曲板非线性响应实时绘图示例：

```matlab
run("examples\demo_curved_panel.m")
```

运行线性化动压扫描：

```matlab
run("examples\scan_flutter_pressure.m")
```

运行 Dowell 1970 Fig. 2 非线性时域对比：

```matlab
run("examples\compare_dowell1970_fig2.m")
```

## 主要功能

1. **Pinho 中面几何计算**

   给定中面 `R(xi1, xi2)`，自动计算：

   ```text
   a_{alpha beta}, a^{alpha beta}, b_{alpha beta},
   sqrt(a), C^i_{j alpha}, curvature_mixed
   ```

   对应文件：

   ```text
   src/geometry/pinhoGeometryAt.m
   src/geometry/surfacePoint.m
   ```

2. **ShellPy 对标三参数 Sanders-Koiter 结构模型**

   线性应变采用 Sanders-Koiter 膜应变和曲率变化，非线性项采用完整三参数 Green-Lagrange 二次膜应变：

   ```text
   gamma_nl_{alpha beta}
     = 1/2 g^{pi} u_{i|alpha} u_{p|beta}
   ```

   对应文件：

   ```text
   src/core/strainMatricesAt.m
   src/core/internalForceQuadrature.m
   ```

3. **曲坐标质量矩阵**

   质量矩阵包含曲面逆度量、厚度方向惯性矩和 shifter determinant 修正，比简单 `rho*h*S'*S` 更接近 ShellPy 的曲壳动能形式。

   对应文件：

   ```text
   src/core/buildCurvedPanelModel.m
   ```

4. **ABD 本构**

   默认使用各向同性平面应力材料生成 ABD；也可以直接传入自定义 `6 x 6` ABD 矩阵。

   对应文件：

   ```text
   src/config/makeABD.m
   ```

5. **Dowell 气动力**

   包含一阶活塞/准定常气动力：

   ```text
   p_a = sigma 2 q_inf/sqrt(M_inf^2-1)
         [d(w+z0)/ds + piston damping term]
   ```

   气动力生成 `Ka, Ca, Fcurv`，并耦合到最终动力学方程。

6. **线性颤振动压扫描**

   通过线性化状态矩阵最大实部判断颤振：

   ```text
   d/dt [q; qd] = A [q; qd]
   ```

   扫描脚本会打印：

   ```text
   临界颤振动压 q_f
   临界颤振马赫数 M_f
   Dowell 无量纲动压 lambda_f
   ```

7. **非线性时域响应**

   使用固定步长经典四阶 Runge-Kutta（RK4）对非线性降阶方程进行时域积分，默认步长为 `1e-3 s`。`demo_curved_panel.m` 会实时绘制参数点 `(0.75a, 0.5b)` 的横向位移 `w(t)`。

8. **非线性张量预计算**

   完整三参数非线性内力可写为：

   ```text
   f_int(q) = Ks*q + T2(q,q) + T3(q,q,q)
   ```

   当自由度数不大时，代码会预积分 `T2/T3` 加速时域响应；自由度过大时自动回退到逐 Gauss 点积分，以避免内存爆炸。

## 参数在哪里改

主要参数都在：

```text
src/config/defaultPanelConfig.m
```

常用配置如下。

板尺寸：

```matlab
cfg.domain.a = 0.50;
cfg.domain.b = 0.35;
```

曲面类型：

```matlab
cfg.surface.kind = "flat";        % 平板
cfg.surface.kind = "parabolic";   % 抛物曲面
cfg.surface.kind = "cylindrical"; % 圆柱曲面
cfg.surface.kind = "custom";      % 用户自定义 R(xi1,xi2)
```

抛物曲面矢高：

```matlab
cfg.surface.Hx = 0.004;
cfg.surface.Hy = -0.002;
cfg.surface.Hxy = 0.000;
```

材料和厚度：

```matlab
cfg.material.E = 70.0e9;
cfg.material.nu = 0.33;
cfg.material.rho = 2700.0;
cfg.material.h = 1.0e-3;
```

自定义 ABD：

```matlab
cfg.material.ABD = ABD6x6;
```

Ritz 模态阶数：

```matlab
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;
```

Ritz 基函数和边界条件：

```matlab
cfg.ritz.basis = "enrichedCosine";
cfg.ritz.boundary.u.xi1 = ["S", "S"];
cfg.ritz.boundary.u.xi2 = ["S", "S"];
cfg.ritz.boundary.v.xi1 = ["S", "S"];
cfg.ritz.boundary.v.xi2 = ["S", "S"];
cfg.ritz.boundary.w.xi1 = ["S", "S"];
cfg.ritz.boundary.w.xi2 = ["S", "S"];
```

其中 `u/v` 对标 ShellPy 的 C0 enriched cosine 集，支持 `S/F`；`w` 对标 C1 enriched cosine 集，支持 `S/F/C/FC`。

Gauss 积分点数：

```matlab
cfg.quad.nx = 10;
cfg.quad.ny = 10;
```

气动力参数：

```matlab
cfg.aero.enabled = true;
cfg.aero.Mach = 2.0;
cfg.aero.rhoInf = 0.0889;
cfg.aero.soundSpeed = 340.0;
cfg.aero.UInf = cfg.aero.Mach * cfg.aero.soundSpeed;
cfg.aero.dynamicPressure = [];
cfg.aero.flowAngle = 0.0;
cfg.aero.includeDamping = true;
cfg.aero.pressureSign = -1.0;
```

若 `cfg.aero.dynamicPressure = []`，程序按 `q_inf = 0.5*rhoInf*(Mach*soundSpeed)^2`
正向计算动压；线性动压扫描也使用用户给定的 `rhoInf` 与 `soundSpeed`
计算每个动压点对应的 `Mach`，不会反算空气密度或声速。

时域积分：

```matlab
cfg.time.tspan = [0.0, 0.015];
cfg.time.dt = 1.0e-3; % 固定 RK4 时间步长，单位 s
cfg.time.initialW = 0.10 * cfg.material.h;
```

`tspan(2)-tspan(1)` 必须是 `cfg.time.dt` 的整数倍。RK4 是固定步长算法，因此不再使用 `RelTol`、`AbsTol` 或 `MaxStep`。

注意：经典 RK4 是显式算法，稳定性不仅由输出曲线的时间分辨率决定，还受模型最高固有频率限制。当前六个流向模态的完整三参数 demo 中，线性化谱半径约为 `2.06e5 1/s`，`dt=1e-3 s` 会引起数值发散；这时应将 `cfg.time.dt` 减小到约 `1e-5 s` 后再做物理响应或颤振判定。代码仍按指定值默认设置为 `1e-3 s`，并在状态出现非有限值时立即报错，防止把数值不稳定误判为物理颤振。

非线性张量预计算：

```matlab
cfg.nonlinear.precomputeTensors = true;
cfg.nonlinear.maxTensorDofs = 45;
```

## 示例脚本

### `examples/demo_curved_panel.m`

非线性曲板响应示例。默认会：

- 组装 Pinho-Dowell 曲板模型；
- 对第一个 `w` 模态施加初始扰动；
- 用固定步长经典 RK4 积分；
- 实时绘制 `(0.75a, 0.5b)` 处的 `w(t)`；
- 打印该点和中心点的最终位移、最大位移。

如果运行很慢，可以先降低：

```matlab
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;
cfg.time.tspan = [0.0, 0.012];
cfg.time.dt = 1.0e-3;
```

### `examples/scan_flutter_pressure.m`

线性动压扫描示例。会输出临界颤振动压、临界 Mach 数和 Dowell 无量纲动压。

### `examples/compare_dowell1970_fig2.m`

读取 WebPlotDigitizer 导出的 `Dowell 1970 Fig. 2` 三条曲线数据，用非线性时域方法搜索临界无量纲动压，并与文献数据同图对比。

## 核心函数

```text
buildCurvedPanelModel(cfg)
```

组装模型，输出 `model.M, model.Ks, model.Cs, model.Ka, model.Ca, model.Fcurv` 等。

```text
internalForce(model, q)
```

计算完整结构内力 `f_int(q)`，自动选择张量预计算或逐 Gauss 点积分。

```text
responseRHS(t, y, model)
```

返回一阶状态方程右端 `[qd; qdd]`。

```text
simulateResponse(model, tspan, y0, forceFun, stepFun)
```

用固定步长经典 RK4 进行时域积分，并返回 `out.t, out.q, out.qd, out.center, out.timeStep`。`forceFun` 为可选时变外力，`stepFun` 为可选逐步回调，可用于实时绘图。

```text
sweepDynamicPressure(cfg, qGrid)
```

线性化动压扫描，返回增长率、频率、临界动压、临界 Mach 和无量纲动压。

```text
evaluateDisplacementAt(model, xi1, xi2, q)
```

根据广义坐标恢复指定参数点位移 `[u1; u2; w]`。

## 计算为什么会慢

当前模型对标 ShellPy 后，非线性项从旧版 `w`-only von Karman 扩展为完整三参数 Green-Lagrange 项。若 `ndof` 较大且张量预计算关闭，则每一个 RK4 时间步需要调用四次右端函数，每次都会遍历所有 Gauss 点重新计算非线性内力。

典型耗时来源：

```text
responseRHS
  internalForce
    internalForceQuadrature
      nonlinearMembraneStrainAndGradient
```

加速建议：

- 降低 `cfg.ritz.mMax, cfg.ritz.nMax`；
- 降低 `cfg.quad.nx, cfg.quad.ny`；
- 缩短 `cfg.time.tspan`；
- 提高 `cfg.nonlinear.maxTensorDofs` 以启用张量预计算，但会增加内存；
- 对大规模算例考虑固定步积分、MEX、并行化或进一步张量化。

## 验证

运行：

```matlab
results = runtests("tests");
assertSuccess(results)
```

该测试会检查：

- enriched cosine 基的默认类型和 S/S 边界位移约束；
- 平板曲率退化为零；
- 面积因子为一；
- 质量矩阵和刚度矩阵对称；
- 质量矩阵正定；
- 零位移内力为零；
- 张量预计算内力与逐积分点内力一致；
- 非线性内力随振幅增大。

## 目录结构

```text
docs/derivation.md              建模与响应求解公式
examples/demo_curved_panel.m    非线性响应实时绘图示例
examples/scan_flutter_pressure.m 线性动压扫描
examples/compare_dowell1970_fig2.m Dowell 1970 Fig. 2 对比
src/config                      参数和 ABD
src/geometry                    Pinho/ShellPy 中面几何
src/ritz                        ShellPy enriched cosine Ritz 基
src/core                        矩阵组装、内力、响应、动压扫描
src/utils                       自由度映射和 Gauss 积分
tests                           enriched cosine 基和平板退化测试
```

## 当前限制

- 当前保留三参数 `u1,u2,w`，不是 ShellPy 的 FSDT7/EAS 六参数模型。
- 默认 Ritz 基为 ShellPy 风格 enriched cosine；u/v 使用 C0 集，w 使用 C1 集，边界条件在 `cfg.ritz.boundary` 中配置。
- 自定义 ABD 被视为已经处于目标工程 Voigt 记号和目标壳坐标下，不再自动材料坐标转换。
- 高阶模态下完整三参数非线性非常耗时，需要控制阶数或启用更强的加速策略。
