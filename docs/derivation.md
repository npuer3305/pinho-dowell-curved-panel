# 建模与响应求解公式

## 1. 对标范围

当前 MATLAB 代码保留三参数位移场

```text
q = [u_1 modes, u_2 modes, w modes]^T
```

其余建模环节尽量对标 ShellPy 的三参数 Sanders-Koiter 分支，而不是
ShellPy 的 FSDT7/EAS 六参数分支。也就是说，代码采用：

- Pinho 中面微分几何；
- ShellPy 风格三维 Christoffel 符号；
- Sanders-Koiter 线性膜应变和曲率变化；
- 完整三参数 Green-Lagrange 二次膜应变；
- 曲坐标度量质量矩阵；
- shifter determinant 厚度修正；
- Dowell 一阶活塞/准定常气动力。

## 2. 中面几何

中面由

```text
R = R(xi^1, xi^2)
```

定义。代码在每个积分点计算

```text
a_alpha = R_,alpha
n = (a_1 x a_2)/|a_1 x a_2|
a_{alpha beta} = a_alpha . a_beta
a^{alpha beta} = inv(a_{alpha beta})
b_{alpha beta} = n . R_,alpha beta
sqrt(a) = |a_1 x a_2|
```

ShellPy 使用的三维 Christoffel 符号写作

```text
C^i_{j alpha} = A^i . A_{j,alpha},   i,j=1,2,3
```

其中 `A_1=a_1, A_2=a_2, A_3=n`。代码文件：

```text
src/geometry/pinhoGeometryAt.m
```

## 3. 三参数 Sanders-Koiter 线性应变

位移写成曲面基分量：

```text
u = u_1 A^1 + u_2 A^2 + w A^3
```

一阶协变导数：

```text
u_{i|alpha} = u_{i,alpha} - C^j_{i alpha} u_j
```

线性膜应变：

```text
gamma_{alpha beta}
  = 1/2 (u_{alpha|beta} + u_{beta|alpha})
```

曲率变化采用 ShellPy Sanders-Koiter 形式：

```text
rho_{alpha beta}
  = C^gamma_{alpha beta} w_{|gamma}
    - w_{|alpha beta}
    - 1/2 (K^s_alpha gamma_{beta s}
           + K^s_beta gamma_{alpha s})
```

工程 Voigt 记号：

```text
gamma = [gamma_11, gamma_22, gamma_12 + gamma_21]^T
rho   = [rho_11,   rho_22,   rho_12   + rho_21]^T
```

代码文件：

```text
src/core/strainMatricesAt.m
```

## 4. Green-Lagrange 非线性膜应变

对标 ShellPy 的三参数 Koiter 二次项：

```text
gamma^nl_{alpha beta}
  = 1/2 g^{pi} u_{i|alpha} u_{p|beta}
```

这里所有三个位移分量 `u_1,u_2,w` 都参与二次项，不再是旧版只含
`w_,alpha w_,beta` 的浅壳 von Karman 近似。

逐积分点内力：

```text
epsilon = Bm q + gamma^nl(q)
rho     = Bk q
N       = A epsilon + B rho
M       = B^T epsilon + D rho
f_int   = integral [(Bm + Gnl)^T N + Bk^T M] sqrt(a) dxi1 dxi2
```

代码文件：

```text
src/core/internalForceQuadrature.m
```

## 5. 本构与 shifter 厚度修正

若未提供自定义 ABD，代码先构造局部平面应力矩阵 `Q`，再按 ShellPy 的

```text
C_shell = T^T Q T
```

转到曲坐标壳框架。厚度积分包含 shifter determinant：

```text
det(I + z K) = 1 + tr(K) z + det(K) z^2
```

于是

```text
A = C_shell int det(I+zK) dz
B = C_shell int z det(I+zK) dz
D = C_shell int z^2 det(I+zK) dz
```

若用户提供 `cfg.material.ABD`，代码认为该 ABD 已经是目标工程 Voigt 记号下
的积分结果，不再二次转换。

## 6. 质量矩阵

质量矩阵对标 ShellPy 三参数质量形式：

```text
M_ij = integral rho g^{ab}
       (u_a^i + z mu_a^i)(u_b^j + z mu_b^j)
       det(I+zK) sqrt(a) dz dxi1 dxi2
```

其中

```text
mu_1 = -u^3_|1
mu_2 = -u^3_|2
mu_3 =  u^1_|1 + u^2_|2
```

这比旧版 `rho*h*S^T*S` 更接近 ShellPy 的曲坐标动能。

## 7. 张量预计算

完整三参数非线性内力可写为

```text
f_int(q) = Ks q + T2(q,q) + T3(q,q,q)
```

代码将积分点循环预压缩为 `T2/T3`。由于 `T3` 按 `ndof^4` 增长，配置项
`cfg.nonlinear.maxTensorDofs` 控制是否启用；超过上限时自动回退到逐 Gauss
点积分。

代码文件：

```text
src/core/precomputeNonlinearTensors.m
src/core/internalForce.m
```

## 8. Dowell 气动力和最终方程

Dowell 一阶活塞/准定常气动力仍只作用于横向位移 `w`：

```text
p_a = sigma 2 q_inf/sqrt(M_inf^2-1)
      [ d(w+z0)/ds
        + ((M_inf^2-2)/(M_inf^2-1)) (1/U_inf) dw/dt ]
```

最终降阶方程：

```text
M qdd + (Cs + Ca) qd + (Ks + Ka) q + f_nl(q)
  = Fcurv + Qp + QT
```

线性动压扫描现在会同步更新 `Mach` 和 `UInf`，保证输出的临界 Mach 与实际
气动力矩阵一致。
