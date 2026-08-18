# Dowell 式 (3.10) 线性部分与 Pinho 静力凝聚刚度审计

## 1. 约定

采用 Dowell 原文的浅曲板符号

\[
N_x=\Phi_{,yy},\qquad
N_y=\Phi_{,xx},\qquad
N_{xy}=-\Phi_{,xy},
\]

\[
w=\sum_j A_j
\sin\frac{m_j\pi x}{a}
\sin\frac{q_j\pi y}{b}.
\]

记

\[
k_{xj}=\frac{m_j\pi}{a},\qquad
k_{yj}=\frac{\alpha q_j\pi}{a},\qquad
\alpha=\frac{a}{b},
\]

\[
s_m=\frac{1-(-1)^m}{m\pi},\qquad
s_q=\frac{1-(-1)^q}{q\pi},
\]

\[
a_j=\frac{A_j}{h},\qquad
\Gamma_x=\frac{a^2}{R_xh},\qquad
\Gamma_y=\frac{a^2}{R_yh},\qquad
\bar R_x=\frac{a^2\bar N_x}{D},\qquad
\bar R_y=\frac{a^2\bar N_y}{D}.
\]

所有面积平均均定义为

\[
\langle f\rangle=\frac{1}{ab}\int_0^a\int_0^b f\,dy\,dx.
\]

## 2. 原文式 (3.8) 的漏印

原文式 (3.8) 印成

\[
u_{,x}=\frac{N_x-\nu N_y}{Eh}-\frac12w_{,x}^2,\qquad
v_{,y}=\frac{N_y-\nu N_x}{Eh}-\frac12w_{,y}^2.
\]

若直接使用该式，式 (3.2) 中的线性曲率项无法产生。与原文式 (3.2)

\[
\frac{1}{Eh}\nabla^4\Phi
=w_{,xy}^2-w_{,xx}w_{,yy}
+\frac{1}{R_x}w_{,yy}
+\frac{1}{R_y}w_{,xx}
\]

相容的应变式应为

\[
u_{,x}=\frac{N_x-\nu N_y}{Eh}
-\frac12w_{,x}^2-\frac{w}{R_x},
\]

\[
v_{,y}=\frac{N_y-\nu N_x}{Eh}
-\frac12w_{,y}^2-\frac{w}{R_y}.
\]

因此，原文式 (3.8) 漏印了 \(-w/R_x\) 和 \(-w/R_y\)。以下只保留关于
\(w\) 的线性项。

## 3. 曲率线性 Airy 特解

令

\[
\Phi=\Phi_h+\Phi_C+O(w^2),
\]

其中均匀膜力对应的齐次解为

\[
\Phi_h=\frac12\bar N_x y^2+\frac12\bar N_y x^2
-\bar N_{xy}xy.
\]

对单个 \((m_j,q_j)\) 模态，线性相容方程为

\[
\frac{1}{Eh}\nabla^4\Phi_{Cj}
=-\left(\frac{k_{yj}^2}{R_x}
+\frac{k_{xj}^2}{R_y}\right)
A_j\sin k_{xj}x\sin k_{yj}y.
\]

所以

\[
\Phi_{Cj}
=-EhA_j
\frac{k_{yj}^2/R_x+k_{xj}^2/R_y}
{(k_{xj}^2+k_{yj}^2)^2}
\sin k_{xj}x\sin k_{yj}y.
\]

由此得到

\[
N_{xj}^{C}
=EhA_j k_{yj}^2
\frac{k_{yj}^2/R_x+k_{xj}^2/R_y}
{(k_{xj}^2+k_{yj}^2)^2}
\sin k_{xj}x\sin k_{yj}y,
\]

\[
N_{yj}^{C}
=EhA_j k_{xj}^2
\frac{k_{yj}^2/R_x+k_{xj}^2/R_y}
{(k_{xj}^2+k_{yj}^2)^2}
\sin k_{xj}x\sin k_{yj}y.
\]

因此

\[
\langle w\rangle
=\sum_j A_j s_{m_j}s_{q_j},
\]

\[
\langle N_x^C\rangle
=\sum_j EhA_j s_{m_j}s_{q_j} k_{yj}^2
\frac{k_{yj}^2/R_x+k_{xj}^2/R_y}
{(k_{xj}^2+k_{yj}^2)^2},
\]

\[
\langle N_y^C\rangle
=\sum_j EhA_j s_{m_j}s_{q_j} k_{xj}^2
\frac{k_{yj}^2/R_x+k_{xj}^2/R_y}
{(k_{xj}^2+k_{yj}^2)^2}.
\]

而 \(N_{xy}^C\) 正比于
\(\cos k_{xj}x\cos k_{yj}y\)，故
\(\langle N_{xy}^C\rangle=0\)。

## 4. 逐项应用原文式 (3.7)

原文平均面内约束为

\[
\langle u_{,x}\rangle=0,\qquad
\langle v_{,y}\rangle=0,\qquad
\langle N_{xy}\rangle=0.
\]

保留线性项后，

\[
\begin{bmatrix}
1&-\nu\\
-\nu&1
\end{bmatrix}
\begin{bmatrix}
\bar N_x\\
\bar N_y
\end{bmatrix}
=Eh\langle w\rangle
\begin{bmatrix}
1/R_x\\
1/R_y
\end{bmatrix}
-
\begin{bmatrix}
1&-\nu\\
-\nu&1
\end{bmatrix}
\begin{bmatrix}
\langle N_x^C\rangle\\
\langle N_y^C\rangle
\end{bmatrix}.
\]

解此 \(2\times2\) 方程，

\[
\boxed{
\bar N_x^{(1)}
=\frac{Eh}{1-\nu^2}
\left(\frac1{R_x}+\frac{\nu}{R_y}\right)
\langle w\rangle
-\langle N_x^C\rangle
}
\]

\[
\boxed{
\bar N_y^{(1)}
=\frac{Eh}{1-\nu^2}
\left(\frac1{R_y}+\frac{\nu}{R_x}\right)
\langle w\rangle
-\langle N_y^C\rangle
}
\]

且第三个平均条件直接给出

\[
\boxed{\bar N_{xy}^{(1)}=0}.
\]

代入无量纲量后，

\[
\boxed{
\begin{aligned}
\bar R_x^{(1)}
={}&12(\Gamma_x+\nu\Gamma_y)
\sum_j a_j s_{m_j}s_{q_j}\\
&-12(1-\nu^2)
\sum_j a_j s_{m_j}s_{q_j}(\alpha q_j)^2
\frac{\Gamma_x(\alpha q_j)^2+\Gamma_y m_j^2}
{\left[m_j^2+(\alpha q_j)^2\right]^2},
\end{aligned}}
\]

\[
\boxed{
\begin{aligned}
\bar R_y^{(1)}
={}&12(\Gamma_y+\nu\Gamma_x)
\sum_j a_j s_{m_j}s_{q_j}\\
&-12(1-\nu^2)
\sum_j a_j s_{m_j}s_{q_j}m_j^2
\frac{\Gamma_x(\alpha q_j)^2+\Gamma_y m_j^2}
{\left[m_j^2+(\alpha q_j)^2\right]^2}.
\end{aligned}}
\]

这就是原文式 (3.10a,b) 的全部线性部分。Wolfram 对上面的
\(2\times2\) 消元给出恒等残差 \(\{0,0\}\)。审计脚本对所有测试模态得到

\[
\max|\bar R_{x,\mathrm{code}}^{(1)}
-\bar R_{x,\mathrm{closed}}^{(1)}|
=1.78\times10^{-15},
\]

\[
\max|\bar R_{y,\mathrm{code}}^{(1)}
-\bar R_{y,\mathrm{closed}}^{(1)}|
=7.11\times10^{-15}.
\]

因此当前代码忠实实现了 Dowell 式 (3.10) 的线性部分。

## 5. Dowell 凝聚横向刚度

在 \(a_j=0\)、\(\lambda=0\) 处线性化式 (3.11)，可写成

\[
K_D=K_b+K_C+K_{\bar N}.
\]

弯曲项为

\[
(K_b)_{ij}
=\pi^4\left[m_i^2+(\alpha q_i)^2\right]^2\delta_{ij}.
\]

曲率 Airy 特解项为

\[
(K_C)_{ij}
=12(1-\nu^2)
\frac{\left[\Gamma_x(\alpha q_i)^2+\Gamma_y m_i^2\right]^2}
{\left[m_i^2+(\alpha q_i)^2\right]^2}
\delta_{ij}.
\]

令式 (3.10) 的线性系数为

\[
\bar R_x^{(1)}=\sum_j r_j^x a_j,\qquad
\bar R_y^{(1)}=\sum_j r_j^y a_j,
\]

则均匀膜力凝聚项为

\[
\boxed{
(K_{\bar N})_{ij}
=4s_{m_i}s_{q_i}
\left(\Gamma_xr_j^x+\Gamma_yr_j^y\right).
}
\]

进一步定义

\[
g_j=12\left[
\Gamma_x^2+\Gamma_y^2+2\nu\Gamma_x\Gamma_y
-(1-\nu^2)
\frac{\left(\Gamma_x(\alpha q_j)^2+\Gamma_y m_j^2\right)^2}
{\left(m_j^2+(\alpha q_j)^2\right)^2}
\right],
\]

便有

\[
(K_{\bar N})_{ij}=4s_{m_i}s_{q_i}s_{m_j}s_{q_j}g_j,
\]

\[
(K_{\bar N})_{ij}-(K_{\bar N})_{ji}
=4s_{m_i}s_{q_i}s_{m_j}s_{q_j}(g_j-g_i).
\]

由于 \(g_j\) 随模态变化，Dowell 的平均膜力凝聚矩阵一般不对称。
这不是当前多 \(q\) 扩展才产生的现象；在原文单一 \(q\) 模型中也存在。

## 6. Pinho 静力凝聚

将 Pinho 的线性结构矩阵按面内和横向自由度分块：

\[
K_s=
\begin{bmatrix}
K_{ii}&K_{iw}\\
K_{wi}&K_{ww}
\end{bmatrix}.
\]

忽略面内惯性但保留面内静力松弛，

\[
K_{ii}\,\delta q_i+K_{iw}\,\delta q_w=0,
\]

故

\[
\boxed{
K_{ww}^{P,\mathrm{cond}}
=K_{ww}-K_{wi}K_{ii}^{-1}K_{iw}.
}
\]

转换到 Dowell 的无量纲模态力尺度：

\[
K_P^*=\frac{4a^3}{bD}K_{ww}^{P,\mathrm{cond}}.
\]

平板极限下，

\[
K_P^*
=\operatorname{diag}
\left\{\pi^4[m^2+(\alpha q)^2]^2\right\},
\]

数值归一化误差为 \(3.6\times10^{-8}\) 以下。

只要原始 Pinho 刚度和 \(K_{ii}\) 对称，Schur 补必然对称。本次计算中
Pinho 的相对非对称误差为 \(10^{-18}\) 至 \(10^{-19}\)，而 Dowell 在
\(H/h=1.25\) 时为 \(5.12\times10^{-4}\)；原文单 \(q\) 子模型为
\(9.12\times10^{-4}\)。

## 7. 逐模态数值比较

参数为方板、\(a/h=100\)、\(\nu=0.25\)、横流向曲率
\(\Gamma_x=0,\Gamma_y=8H/h\)。下表取 \(H/h=1.25\)、\(m_{\max}=7\)、
\(q=1{:}3\)，列出 \(q=1\) 对角项。Pinho-sine 表示四边
\(u=v=w=0\)；Pinho-Navier 表示边上法向面内位移为零、切向可滑移。

| \(m\) | Dowell \(K_{mm}\) | Pinho-sine | 差异 | Pinho-Navier | 差异 |
|---:|---:|---:|---:|---:|---:|
| 1 | 1274.526 | 1382.128 | -7.785% | 1371.424 | -7.065% |
| 2 | 3155.227 | 3440.455 | -8.290% | 3391.792 | -6.975% |
| 3 | 10673.239 | 10778.708 | -0.978% | 10743.057 | -0.650% |
| 4 | 29147.767 | 29214.131 | -0.227% | 29185.072 | -0.128% |
| 5 | 66892.873 | 66937.133 | -0.066% | 66917.112 | -0.036% |
| 6 | 134418.057 | 134463.130 | -0.034% | 134457.827 | -0.030% |
| 7 | 244604.781 | 244682.775 | -0.032% | 244683.006 | -0.032% |

第一模态的项级分解为

\[
K_D=389.636_{\text{bending}}
+281.250_{\text{Airy particular}}
+603.640_{\text{mean closure}}
=1274.526,
\]

\[
K_{P,\mathrm{sine}}
=1589.137_{\text{uncondensed }K_{ww}}
-207.009_{\text{Schur relaxation}}
=1382.128.
\]

第二模态的 Dowell 平均项为零，因为 \(s_2=0\)，但 Pinho 仍然需要满足
局部边界约束，因此仍有非零膜力刚度。这是两个闭合最直观的差别。

非对角项也不相同。例如

\[
(K_D)_{(3,1),(1,1)}=201.213,\qquad
(K_D)_{(1,1),(3,1)}=63.238,
\]

而 Pinho-sine 的两个互易项均为 \(11.447\)。

## 8. 曲率与展向阶数汇总

| \(H/h\) | Pinho 基 | 全矩阵相对误差 | 曲率增量相对误差 | 低阶 \(q=1,m\le3\) 误差 |
|---:|:---|---:|---:|---:|
| 0.125 | sine | 0.0022% | 21.03% | 0.0585% |
| 1.25 | sine | 0.2368% | 32.71% | 3.315% |
| 2.00 | sine | 0.5968% | 32.55% | 7.025% |
| 3.00 | sine | 0.8636% | 36.04% | 11.216% |
| 1.25 | Navier | 0.2319% | 32.97% | 2.933% |
| 2.00 | Navier | 0.5845% | 32.82% | 6.249% |
| 3.00 | Navier | 0.8631% | 36.75% | 9.958% |

全矩阵 Frobenius 误差看似很小，是因为高 \(m\) 弯曲对角项占据矩阵范数，
不能用来判断颤振敏感的低阶模态是否吻合。

若 Pinho 只保留 \(q=1\)，则面内场也被限制为 \(q=1\)，第一模态与
Dowell 的差异为 \(-19.14\%\)。逐步增加 Pinho 的展向载体后：

| Pinho \(n_{\max}\) | sine 第一模态差异 | Navier 第一模态差异 |
|---:|---:|---:|
| 1 | -19.137% | -19.215% |
| 3 | -7.785% | -7.065% |
| 5 | -7.254% | -6.481% |
| 7 | -7.152% | -6.372% |

因此，约 12 个百分点来自 Pinho 面内试函数空间不足；展向富集后仍残留约
6%–7%，主要来自 Dowell 的平均约束与 Pinho 的逐点边界约束不同。

## 9. 结论

1. 当前代码中的式 (3.10) 线性系数与独立推导一致，不存在该部分的编码
   或代数抄写错误。
2. 原文式 (3.8) 确实漏印了两个线性曲率应变项；修复后才能得到原文
   式 (3.2) 和式 (3.10)。
3. Dowell 平均膜力闭合不是 Pinho 面内自由度的静力 Schur 凝聚。前者
   一般产生非对称横向刚度，后者因来自势能 Hessian 而保持对称。
4. 单 \(q\) Pinho 比较会同时截断面内松弛空间，不能作为闭合优劣的最终
   判断；至少需要 \(n_{\max}=5\sim7\) 才基本收敛。
5. 展向富集后仍存在的低阶差异随曲率快速增大。这足以显著移动模态耦合
   和颤振边界，即使全矩阵 Frobenius 误差不到 1%。
6. 不应直接把 Dowell 矩阵强制对称化，因为这会改变原文模型。更合理的
   后续做法是以 Pinho Schur 补为保守结构基准，并把 Dowell 平均闭合保留
   为可选的历史复现分支。

可复现脚本：
`examples/audit_eq310_linear_condensed_stiffness.m`。

主要输出目录：
`results/eq310_linear_condensed_stiffness_audit`。
