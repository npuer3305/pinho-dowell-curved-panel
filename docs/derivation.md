# Pinho 统一 Ritz 框架及曲板颤振扩展

## 0. 两种离散路线及边界条件

通用路线显式保留三个中面位移场：

```text
q = [q_u; q_v; q_w].
```

`u,v` 使用 Pinho 的 `C0` 富集余弦基，`w` 使用 `C1` 富集余弦基。每次改变边界代码，程序都会重新计算基函数并重新积分 `M, Ks, Ka, Ca`、Green–Lagrange 内力及一致切线。因此 CCCC、CFFF 等边界并不使用四边简支的 Airy 系数。

Dowell 验收特化只适用于四边简支正弦基。它消去面内自由度，通过 Airy 应力函数写成 `X/Z` 张量，优点是能与式 (3.11) 和原项目脚本逐项比较，不能用于一般边界切换。

通用路线在 SSSS、浅壳、阶次收敛时应逼近 Dowell 路线，而不要求两者在有限个不同基函数下逐元素相同。

## 1. 论文原始模型

中面由位置向量

```text
R = R(xi1,xi2)
```

给出。程序在积分点计算协变/逆变基、度量、曲率张量、Christoffel 符号和面积因子。对应实现为：

```text
src/geometry/pinhoGeometryAt.m
```

对薄壳采用论文式 (9) 的 Kirchhoff–Love 约束：

```text
v_alpha = -u3_|alpha,   v3 = 0
```

膜应变和曲率变化采用论文式 (10)：

```text
gamma_alpha_beta
  = 1/2 (u_alpha|beta + u_beta|alpha)

rho_alpha_beta
  = Gamma^gamma_alpha_beta u3|gamma
    - u3|alpha_beta
    + 1/2 (K^sigma_alpha u_sigma|beta
           + K^sigma_beta u_sigma|alpha)
```

厚度方向应变按式 (11) 线性展开：

```text
E = (gamma_alpha_beta + xi3 rho_alpha_beta)
    M^alpha tensor M^beta
```

位移按式 (15)–(20) 采用分量解耦、空间可分离的 Ritz 展开。一般边界使用式 (21)–(23) 的 `C0/C1` 富集余弦集；Dowell 验收特化采用四边简支正弦集。

能量驻值后得到式 (48)：

```text
M qdd + K q = 0
```

自由振动由式 (55) 的广义特征值问题求解。

## 2. 为颤振增加的模型

Pinho 论文只处理线性自由振动。为求临界颤振动压和非线性响应，项目在同一 Ritz 离散框架上加入浅壳兼容和活塞气动力。

无量纲横向位移写为

```text
W(xi,eta,tau)
  = sum_i A_i(tau) sin(m_i*pi*xi) sin(q_i*pi*eta)
```

Airy 应力函数分成：

```text
F = F_C + F_N
```

`F_C` 是曲率线性特解。第 `i=(m,q)` 个分支的幅值为

```text
fC_i =
  -12(1-nu^2)(alpha^2 Gamma_x q^2 + Gamma_y m^2)
  / [pi^2 (m^2 + alpha^2 q^2)^2]
```

`F_N` 对每一对模态 `(m,p),(r,q)` 产生四个余弦分支：

```text
(|m-r|,|p-q|), (|m-r|,p+q),
(m+r,|p-q|),   (m+r,p+q)
```

程序直接对完整 Airy 乘积作解析 Ritz 投影，装配：

```text
linearCurvature * A
- X : (A tensor A)
- Z : (A tensor A tensor A)
```

对应实现：

```text
src/core/assemblePinhoDowellRitzCoefficients.m
```

## 3. 最终模态方程

对每个 `(m,q)`，程序求解

```text
Add =
  - pi^4 (m^2 + alpha^2 q^2)^2 A
  + linearCurvature A
  - X:(A A)
  - Z:(A A A)
  + averageMembrane(A)
  - lambda aeroSlope A
  - [sqrt(lambda mu/M)+g_s] Ad
  + staticCurvatureAero
  + staticPressure
```

平均膜力同时包含挠度平方项、初始曲率线性项和曲率 Airy 特解修正；面内自由/约束条件通过 `inplaneCondition` 选择。

## 4. 静平衡与临界动压

气动静平衡满足

```text
R(A_s,lambda) = 0
```

由解析 Jacobian 和带回溯的 Newton 法求解。在线性化平衡点处：

```text
d/dtau [deltaA; deltaAd]
  = [0 I; Jq -gI] [deltaA; deltaAd]
```

按 `lambda` 递增扫描寻找第一个不稳定区间，再二分到给定容差。扫描不能只检查远端点，因为高阶模态可能形成有限宽度的不稳定窗口。

### 4.1 富集坐标的质量调理

C1 边界斜率富集函数显式包含边长，因此位移型和斜率型广义坐标并非同一
尺度。原始 dimensional 质量矩阵的条件数既包含真正的基函数相关性，也包含
坐标单位效应。先定义

```text
D = diag(M_11^(-1/2), ..., M_nn^(-1/2))
G = D' M D
```

再对对称质量相关矩阵作谱分解

```text
G = U diag(sigma) U'
```

保留满足 `sigma_i/sigma_max > tau_M` 的方向，并构造

```text
T = D U_r diag(sigma_r^(-1/2)).
```

于是 `T' M T = I`。令原动态坐标 `x=T z`，结构、气动和阻尼矩阵作一致合同
变换：

```text
K_z = T' K T,  C_z = T' C T.
```

若此前已经用 Schur 补消去面内增量，则完整恢复映射为
`delta q = T_Schur T z`。因此正交化不会改变点式边界条件，特征向量也能
恢复到原始 `u,v,w` 坐标后再识别主导模态。

白化启用时状态质量矩阵为单位阵，直接求普通非对称特征问题；若用户显式
关闭白化，则采用广义状态矩阵铅笔

```text
[0 I; -K -C] y = s [I 0; 0 M] y
```

而不在特征求解中显式形成 `M^(-1)K`。非线性时域同样在 `z` 坐标积分，
但通过 `q=T z` 回到原始 Ritz 坐标计算完整内力，再以 `T'` 投影。

### 4.2 嵌套审计、全局支路分配与可信临界值

富集一维函数不依赖总截断阶数，所以当 `mFine>=mCoarse` 且
`nFine>=nCoarse` 时，理论空间严格嵌套。不同阶次必须先使用相同 Gauss
规则，再按 `(m,n)` 和位移场建立坐标抽取矩阵 `P`，检查

```text
epsilon_nest(A)
  = norm(P' A_fine P - A_coarse,'fro') / norm(A_coarse,'fro'),
A in {M,Ks,Ka,Ca}.
```

同一阶次的正频率根使用质量 MAC 和复特征值两点预测构造代价：

```text
cost_ij = wM*(1-MAC_ij) + wP*predictionError_ij
```

随后用矩形 Hungarian 全局分配，避免贪心算法在模态转向/合并附近把两个
分支指派给同一候选根。跨 Ritz 阶次的最终结果还必须在连续多个增量上同时
满足

```text
abs(lambda_k-lambda_(k-1))/abs(lambda_(k-1)) <= tolLambda
abs(omega_k-omega_(k-1))/abs(omega_(k-1))    <= tolOmega.
```

未满足时，低残差只说明该根是当前离散系统的精确根，并不证明连续体临界值
收敛；接口返回 `trustedLambda=NaN`。

## 5. 时域响应

时域采用与基准脚本相同的经典四阶固定步长 RK4。默认单 `q` 响应模式保持相同的标量张量收缩顺序，以免不稳定非线性系统因浮点求和顺序差异在长时间后产生相位分离。

## 6. 论文—代码映射

| 论文内容 | 代码 |
|---|---|
| 式 (9)–(11) 三参数薄壳运动学 | `strainMatricesAt.m` |
| 式 (14) 动能 | `buildCurvedPanelModel.m` |
| 式 (15)–(20) 位移展开 | `makeRitzSet.m` |
| 式 (21)–(23) 富集三角基 | `evalSineBasis.m` |
| 式 (47)–(55) Ritz 离散/特征值 | `buildCurvedPanelModel.m`, `linearStateMatrix.m` |
| 富集动态质量调理 | `conditionDynamicSystem.m`, `massConditioningSettings.m` |
| 矩阵嵌套与阶次收敛 | `auditNestedRitzModels.m`, `assessPinhoFlutterOrderConvergence.m` |
| 全局支路分配 | `minimumCostModeAssignment.m`, `scanPinhoFlutterWindows.m` |
| 浅壳 Airy 扩展 | `assemblePinhoDowellRitzCoefficients.m` |
| 非线性模态方程 | `pinhoDowellRitzRHS.m` |
| 静平衡与切线 | `solvePinhoDowellStatic.m`, `pinhoDowellRitzJacobian.m` |
| 临界动压 | `findPinhoDowellCriticalLambda.m` |
| 非线性时域 | `simulatePinhoDowellResponse.m` |

## 7. Azzouz 假设分支

### 7.1 Marguerre–von Kármán 膜应变

五参数分支采用 Azzouz 的初始浅曲面斜率
`w0,x`、`w0,y`，膜应变写为

```text
epsilon_x = u_,x + w0_,x w_,x + 1/2 w_,x^2
epsilon_y = v_,y + w0_,y w_,y + 1/2 w_,y^2
gamma_xy  = u_,y + v_,x
          + w0_,x w_,y + w0_,y w_,x + w_,x w_,y
```

FSDT 曲率与横向剪切应变为

```text
kappa = [thetaX_,x;
         thetaY_,y;
         thetaX_,y + thetaY_,x]

gamma_s = [w_,x + thetaX;
           w_,y + thetaY]
```

各向同性本构使用 `A`、`D` 和
`As=(5/6)G h I`。`internalForceFSDT.m` 与
`internalTangentFSDT.m` 直接对面积积分，并由中心差分方向导数验证
一致切线。

### 7.2 忽略面内惯性

静平衡仍求解全部 `u/v/w(/theta)` 自由度。在线性化平衡点，把切线
按面内 `i` 与动态 `d` 分块：

```text
[Kii Kid; Kdi Kdd] [delta qi; delta qd] = 0
delta qi = -Kii^(-1) Kid delta qd
Kred = Kdd - Kdi Kii^(-1) Kid
```

质量矩阵直接保留 `Mdd`，不采用 `T' M T`，否则会把论文明确忽略的
面内惯性重新引入。对应实现为
`condensePinhoInplaneDynamics.m`。

### 7.3 SSSS Navier–FSDT 空间

为使薄板极限无剪切锁死，转角和横向位移导数逐模态配对：

```text
w       ~ sin(m pi x/a) sin(n pi y/b)
thetaX  ~ cos(m pi x/a) sin(n pi y/b)
thetaY  ~ sin(m pi x/a) cos(n pi y/b)
```

因此每一个保留的 `w(m,n)` 都有对应的 `thetaX(m,n)` 和
`thetaY(m,n)`。平板 `a/h=300` 时，`4x3` Navier–FSDT 的第一无量纲
频率相对 Kirchhoff 值 `2 pi^2` 的误差约为 `4.1e-5`。
