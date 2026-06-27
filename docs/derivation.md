# 建模与响应求解公式

## 1. 中面几何

令曲板中面由参数坐标 `xi^1, xi^2` 描述：

```text
R = R(xi^1, xi^2),    0 <= xi^1 <= a,    0 <= xi^2 <= b.
```

Pinho 几何计算从位置矢量开始：

```text
a_alpha = R_,alpha,
n = (a_1 x a_2) / |a_1 x a_2|,
a_{alpha beta} = a_alpha . a_beta,
sqrt(a) = sqrt(det[a_{alpha beta}]),
b_{alpha beta} = n . R_,alpha beta.
```

Christoffel 符号采用

```text
Gamma^gamma_{alpha beta}
= a^{gamma delta} a_delta . R_,alpha beta.
```

其中 `a^{alpha beta}` 是 `a_{alpha beta}` 的逆。代码文件：

```text
src/geometry/pinhoGeometryAt.m
```

## 2. 三参数薄壳 von Karman 应变

位移写成中面切向协变分量和法向位移：

```text
u = u_1 a^1 + u_2 a^2 + w n.
```

协变导数为

```text
u_{alpha|beta} = u_{alpha,beta} - Gamma^gamma_{alpha beta} u_gamma,
w_{|alpha} = w_,alpha.
```

采用图中给出的曲壳 von Karman 膜应变：

```text
eps^0_{alpha beta}
= 1/2 (u_{alpha|beta} + u_{beta|alpha})
  - b_{alpha beta} w
  + 1/2 w_{|alpha} w_{|beta}.
```

第一版弯曲曲率变化取浅壳 Kirchhoff-Love 形式：

```text
kappa_{alpha beta} = -w_{|alpha beta},
w_{|alpha beta} = w_,alpha beta - Gamma^gamma_{alpha beta} w_,gamma.
```

在工程 Voigt 记号中：

```text
eps = [eps11, eps22, 2 eps12]^T,
kap = [kap11, kap22, 2 kap12]^T.
```

## 3. ABD 势能与内力

结构势能为

```text
Pi_s = 1/2 int_Omega
       [eps; kap]^T [A B; B^T D] [eps; kap] sqrt(a) dxi^1 dxi^2.
```

虚功给出结构内力

```text
f_int(q) = partial Pi_s / partial q
         = Ks q + f_nl(q).
```

代码中没有手写三阶/四阶非线性刚度张量，而是在每个积分点由当前 `w_,1, w_,2` 直接构造非线性应变导数：

```text
delta eps11 = delta u_{1|1} - b11 delta w + w_,1 delta w_,1,
delta eps22 = delta u_{2|2} - b22 delta w + w_,2 delta w_,2,
delta gamma12 = delta u_{1|2} + delta u_{2|1}
                - 2 b12 delta w
                + w_,2 delta w_,1 + w_,1 delta w_,2.
```

对应代码：

```text
src/core/strainMatricesAt.m
src/core/internalForce.m
src/core/nonlinearForce.m
```

## 4. Ritz 离散

第一版采用矩形域正弦 Ritz 基：

```text
phi_mn = sin(m pi xi^1 / a) sin(n pi xi^2 / b).
```

位移展开为

```text
u_1 = sum_i U_i(t) phi_i,
u_2 = sum_i V_i(t) phi_i,
w   = sum_i W_i(t) phi_i.
```

广义坐标为

```text
q = [U_1 ... U_N, V_1 ... V_N, W_1 ... W_N]^T.
```

## 5. Dowell 一阶活塞气动力

沿参数域内方向

```text
s = cos(theta) xi^1 + sin(theta) xi^2
```

取一阶准定常/活塞压力：

```text
p_a = sigma 2 q_inf / beta
      [ partial(w + z0)/partial s
        + ((M_inf^2 - 2)/(M_inf^2 - 1)) (1/U_inf) partial w / partial t ],
beta = sqrt(M_inf^2 - 1).
```

其中 `z0 = R_3(xi^1, xi^2)`，`sigma = cfg.aero.pressureSign` 控制气动压力正负约定。由虚功

```text
delta W_a = int_Omega p_a delta w sqrt(a) dOmega
```

得到等效项

```text
Qa = QaK q + QaC qd + Fcurv.
```

移到方程左端后：

```text
Ka = -QaK,
Ca = -QaC,
Fcurv = int_Omega sigma 2 q_inf/beta
        phi_i partial z0/partial s sqrt(a) dOmega.
```

这正对应 Dowell 曲板模型中“由固有曲率引起的静气动载荷”。

## 6. 最终降阶方程

综合结构、阻尼、气动、静压和热载荷：

```text
M qdd + (Cs + Ca) qd + (Ks + Ka) q + f_nl(q)
  = Fcurv + Qp + QT.
```

线性稳定性分析使用

```text
d/dt [q; qd] =
[ 0              I
 -M^-1(Ks+Ka)   -M^-1(Cs+Ca) ] [q; qd].
```

非线性响应用 `ode45` 积分：

```text
qdd = M \ (Fstatic - (Cs+Ca) qd - Ka q - f_int(q)).
```

对应代码：

```text
src/core/buildCurvedPanelModel.m
src/core/responseRHS.m
src/core/simulateResponse.m
src/core/linearStateMatrix.m
src/core/sweepDynamicPressure.m
```

## 7. 与 Dowell/Pinho 的关系

- 当 `surface.kind = "flat"` 且 `b_{alpha beta}=0` 时，膜应变退化为平板 von Karman 形式。
- 当只保留一个跨向模态并令曲率只沿流向变化时，模型退化到 Dowell 曲板 Galerkin 思路。
- 当前代码保留 Pinho 的“从中面位置矢量自动计算几何量”的优点，但第一版 Ritz 基先用正弦基，便于检查和复现实验。
