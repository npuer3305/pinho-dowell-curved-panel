# 三维薄曲板 Pinho–Ritz 建模与颤振求解

本项目用 Pinho 等（2026）的统一 Ritz 框架独立建立三维薄曲板模型，并加入曲板颤振所需的 Green–Lagrange 几何非线性和一阶活塞气动力扩展。通用分支显式保留 `u,v,w`，因此可以通过富集余弦基切换边界；Airy 应力函数及 `X/Z` 仅用于四边简支 Dowell 验收特化。

两份根目录脚本只作为验收基准：

- `dowell_3d_curved_plate_response.m`：非线性时域响应基准；
- `calculate_dowell1970_fig2_critical_flutter_lambda.m`：临界无量纲动压基准。

`shell-mat` 的示例和核心函数均不调用这两个脚本。

## 理论范围

论文中实际给出的是线性自由振动框架：

- 由中面位置向量自动计算度量、曲率和 Christoffel 符号；
- 薄壳采用论文式 (9)–(11) 的三参数 Sanders–Koiter 运动学；
- 按式 (15)–(25) 用可分离的分层三角基展开；
- 由式 (47)–(55) 的能量驻值条件得到离散质量、刚度和特征方程。

论文没有给出非线性颤振方程。本项目的通用分支显式加入：

- 三参数 `u,v,w` 的完整 Green–Lagrange 二次膜应变；
- 任意中面位置向量下的数值积分内力及一致切线；
- 在所选富集边界下重新装配质量、刚度、非线性和气动力；
- 一阶准定常活塞气动力及气动阻尼；
- 动压续接静平衡、平衡点切线特征值和降阶非线性 RK4。

四边简支验收分支才使用 Airy 曲率特解、`X/Z` 张量和平均膜力。在四边简支正弦基、浅壳和 Dowell 无量纲参数下，它严格退化为两份验收脚本的模态方程；通用富集基按阶次收敛到同一结果。

## 快速运行

```matlab
cd("D:\飞行器壁板可靠性\三维曲板\shell-mat")
addpath(genpath("src"))
```

运行全部测试：

```matlab
results = runtests("tests");
assertSuccess(results)
```

运行独立时域响应：

```matlab
run("examples\demo_curved_panel.m")
```

运行临界动压曲线并与已有基准 CSV 对照：

```matlab
run("examples\compare_dowell1970_fig2.m")
```

比较不同边界条件：

```matlab
run("examples\compare_pinho_boundary_conditions.m")
```

从 `lambda=0` 到 `2000` 搜索全部已采样颤振窗口：

```matlab
run("examples\scan_ssss_flutter_windows.m")
```

窗口搜索使用 `scanStep=10`，对每次稳定性状态切换二分到
`boundaryTolerance=0.5`。窄于扫描步长且两个采样端点都稳定的窗口仍可能漏检；
需要排查更窄的失稳岛时应继续减小 `scanStep`。

## 两条求解链

### 通用 Pinho 三参数壳模型

推荐入口：

```matlab
cfg = pinhoFlutterPanelConfig("SSSS", 3.0, 800.0, 6, 4);
model = buildCurvedPanelModel(cfg);
```

将 `"SSSS"` 改为 `"CCCC"`、`"CFFF"` 或任意四字符组合即可切换边界。字符顺序为 `[xi1=0, xi1=a, xi2=0, xi2=b]`，支持：

- `C`：固支；
- `S`：简支；
- `F`：自由；
- `R`：横向位移自由、转角约束。

若需要分别指定 `u/v/w` 约束，可把完整的 `cfg.ritz.boundary` 结构直接传给 `pinhoFlutterPanelConfig`。通用链保留 `u1,u2,w` 三个位移场，边界条件会实际改变基函数及所有离散矩阵。

静平衡、临界动压和非线性时域的推荐调用为：

```matlab
continuation = solvePinhoStaticAtLambda(model, 800.0);
stability = pinhoFlutterLinearStability( ...
    continuation.model, continuation.q);
critical = findPinhoFlutterCriticalLambda(model);
reduced = buildModalReducedModel( ...
    continuation.model, continuation.q, 8);
response = simulateModalResponse(reduced, [0, 0.1], zeros(8,1), 1e-5);
```

`buildModalReducedModel` 在投影后直接积分三次非线性系数，不再要求保存随全阶自由度四次增长的 `T3` 张量。

### 富集基质量矩阵调理

C1 富集集同时含位移型和边界斜率型函数，原始广义坐标尺度不同。因此程序
不再直接用 dimensional `M` 构造 `M\K`，而是在每次动态线性化后执行：

1. 用 `diag(M).^(-1/2)` 构造无量纲质量相关矩阵；
2. 按相对质量谱识别近相关组合；
3. 在保留空间中构造 `T`，使 `T'*M*T=I`；
4. 一致变换结构切线、气动刚度、阻尼和特征向量；
5. 时域积分在白化坐标中进行，但非线性内力在恢复后的物理 Ritz 坐标中计算。

默认设置位于 `defaultPanelConfig`：

```matlab
cfg.numerics.massConditioning.enabled = true;
cfg.numerics.massConditioning.relativeRankTolerance = 1e-10;
cfg.numerics.massConditioning.rankPolicy = "truncate";
```

诊断结果由 `stability.massConditioning`、`critical.massConditioning` 和
`response.massConditioning` 返回。SSSS、`H/h=5`、`6x4` 富集算例中，
原始 `rcond(M)=8.306e-13`，对角尺度化后
`rcond(D*M*D)=3.741e-6`；默认阈值保留全部 `72/72` 个方向，白化误差小于
`4e-12`。这说明原始条件数的大部分来自坐标单位/尺度，而不是真正的秩亏。

质量调理消除了直接求 `M\K` 的数值放大，但不会自动修正壳理论、边界语义
或未收敛截断阶次中的模态分支变化。矩阵级审计已经证明当前富集集合严格
嵌套：使用相同积分规则时，高阶 `M`、`Ks`、`Ka`、`Ca` 的对应主子块与
低阶矩阵相对误差为 `0` 到 `5e-33`。Ganapathi 长矩形深曲率算例在白化后
仍随阶次出现不同首失稳分支；其二次特征残差约为 `1e-17`，因此不能再把
该差异归因于质量矩阵求逆误差或“非嵌套基”。

### Ritz 阶次收敛与全局支路跟踪

`scanPinhoFlutterWindows` 的可选支路跟踪不再逐对贪心匹配，而是联合使用
质量内积 MAC 和两点复特征值预测，随后用全局最小代价分配保证每个候选根
只分配给一条支路。`branchScan` 同时返回 `MAC` 与 `assignmentCost`。

对最终临界值应使用：

```matlab
audit = assessPinhoFlutterOrderConvergence(cfg, ...
    [4,3; 6,4; 8,6; 10,8], options);
```

该函数会统一所有阶次的积分规则，验证装配矩阵嵌套，并要求临界动压和颤振
频率在连续多个阶次增量上同时收敛。若未满足，返回
`status="not_converged"`、`trustedLambda=NaN`，而不会把某个孤立早期窗口
误报为可信临界值。

Ganapathi `a/b=2,R/b=2` 的审计结果为：

| Ritz 阶次 | 首失稳 `lambda` | 颤振圆频率 | 临界频率附近干模态相对间隙 | 结论 |
|---:|---:|---:|---:|---|
| `4x3` | 805.47 | 3732.3 | `4.33e-3` | 未收敛 |
| `6x4` | 17.969 | 3456.8 | `1.38e-4` | 孤立、截断敏感 |
| `8x6` | 200.00 | 3212.2 | `2.43e-3` | 未收敛 |
| `10x8` | 125.00 | 3179.2 | `1.41e-3` | 仅保留 239/240 质量方向，未收敛 |

因此 `17.969` 是由 6x4 截断中 `3456.608/3457.085 rad/s` 的偶然近简并
触发的真实离散复根，但不是已收敛的连续体临界值。

### Dowell 浅壳验收特化

入口：

```matlab
cfg = defaultPinhoDowellConfig();
model = buildPinhoDowellRitzModel(cfg);
```

主要函数：

```matlab
staticResult = solvePinhoDowellStatic(model, cfg.lambda);
stability = pinhoDowellLinearStability( ...
    model, staticResult.A, cfg.lambda);
response = simulatePinhoDowellResponse( ...
    model, cfg.lambda, staticResult);
critical = findPinhoDowellCriticalLambda(model, options);
```

默认 `acceptanceArithmetic="response"` 保持单一展向模态响应脚本的标量张量收缩顺序，可用于逐点时域验收。临界曲线示例使用 `"critical"`，与多展向模态临界脚本的张量装配顺序一致。

## 已验证结果

- 通用富集模型，平板 SSSS `6x4`：
  `lambda_cr=515.000`，与 Dowell/Navier 验收值一致；
- 同一通用模型切换边界后的平板结果：
  SSSS `514.84`、CCCC `855.47`、CFFF `128.91`；
- 通用降阶三次力与全阶 Green–Lagrange 数值积分的相对误差：
  `1.6e-17`；
- 非零曲率 `H/h=1` 时，通用 Pinho 模型 `8x4` 得到
  `lambda_cr=497.66`，Dowell 浅壳特化为 `486.88`。二者不是同一有限阶理论：
  前者保留三个位移场、完整曲面度量和 Green–Lagrange 项，后者消去面内场并使用浅壳 Airy 特解，因此不应强制逐点相等；
- 单模态方板：
  `X111 = 40(1-nu^2)(Gamma_x+Gamma_y)`；
- 单模态方板：
  `Z1111 = 3/2(1-nu^2)pi^4`；
- 平板 `N_m=8,q=1,Ca=0.01`：
  `lambda_cr=515`；
- 六个代表性曲率/展向截断点的临界动压与基准 CSV 零差；
- 默认 `N_m=6,q=1,H/h=3,lambda=800` 的 4001 个时域记录点中，
  `A(tau)`、`B(tau)`、`W_probe(tau)` 和时间数组与响应脚本逐元素零差。

## Azzouz 高曲率核验

针对 Azzouz (2005) 图 4.33 的 `H/h=4,4.5,5`，新增了：

- `inplaneInertia="neglect"`：静态问题保留 `u/v`，颤振切线按 Azzouz
  的假设用 Schur 补消去面内增量；
- `cfg.nonlinear.kinematics="marguerreVonKarman"`：只保留横向斜率的
  von Kármán 二次膜应变；
- 内置平面、抛物柱面和圆柱面的解析一、二阶几何导数；
- MAC 气动静态模态分支跟踪及 `lambda=0:2000` 全窗口扫描；
- `buildAzzouzFSDTRitzModel`：可选的五参数
  `u,v,w,thetaX,thetaY` Marguerre–FSDT Ritz 分支；
- SSSS 专用、与 `w_,x/w_,y` 严格配对的 Navier 转角空间，避免最高
  截断波数产生人为横向剪切模态。

运行完整高曲率比较：

```matlab
run("examples\compare_azzouz2005_high_curvature.m")
```

当前无拟合参数的 Navier–FSDT `8x5` 首次失稳结果为：

| H/h | 本模型 | Azzouz 模态 6/7 | Azzouz 模态 1/2 |
|---:|---:|---:|---:|
| 4.0 | 699.063 | 552.404 | 611.538 |
| 4.5 | 683.750 | 489.663 | 602.885 |
| 5.0 | 658.750 | 486.538 | 602.885 |

`H/h=5` 的 Navier–FSDT 阶次结果为 `4x3: 813.438`、
`6x4: 641.875`、`8x5: 658.750`、`10x6: 673.438`。因此不能把
`8x5` 与 Azzouz 弱分支的差值解释成“尚未提高阶次”；提高到 `10x6`
反而使首次失稳略微升高。比较程序同时保存所有窗口和跟踪分支，不能
仅凭某一个远端动压下的时域增长来倒推临界点。

## 关键目录

```text
src/config/defaultPanelConfig.m          通用有量纲壳模型配置
src/config/pinhoFlutterPanelConfig.m     可切换边界的颤振配置
src/config/defaultPinhoDowellConfig.m    无量纲浅壳验收配置
src/geometry/                            位置向量微分几何
src/ritz/                                富集余弦、Navier 与正弦基
src/core/buildCurvedPanelModel.m         通用三参数壳装配
src/core/buildAzzouzFSDTRitzModel.m      五参数 Marguerre–FSDT 装配
src/core/condensePinhoInplaneDynamics.m  忽略面内惯性的 Schur 凝聚
src/core/conditionDynamicSystem.m        质量尺度化、秩筛选与白化
src/core/massConditioningSettings.m      质量调理配置合并
src/core/assessPinhoFlutterOrderConvergence.m
src/core/auditNestedRitzModels.m
src/core/minimumCostModeAssignment.m
src/core/buildPinhoDowellRitzModel.m     独立浅壳 Ritz 装配
src/core/assemblePinhoDowellRitzCoefficients.m
src/core/findPinhoDowellCriticalLambda.m
src/core/findPinhoFlutterCriticalLambda.m
src/core/scanPinhoDowellFlutterWindows.m
src/core/scanPinhoFlutterWindows.m
src/core/solvePinhoStaticAtLambda.m
src/core/simulatePinhoDowellResponse.m
examples/demo_curved_panel.m
examples/compare_pinho_boundary_conditions.m
examples/compare_dowell1970_fig2.m
examples/compare_azzouz2005_high_curvature.m
examples/audit_ganapathi_flutter_convergence.m
examples/scan_ssss_flutter_windows.m
tests/
```

详细公式映射见 [docs/derivation.md](docs/derivation.md)。
