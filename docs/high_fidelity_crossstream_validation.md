# 高保真 FSI / Euler 曲板文献对两个模型的适用性与验证

## 1. 结论

两篇论文并非都只能用于多层复合板：

- Liu 等（2026）的通用结构模型是层合曲板模型，但第 4.2 节专门给出了一个各向同性、单跨、四边简支、横流方向弯曲的高保真 FSI 算例。该算例可直接验证当前模型的无量纲临界颤振动压。
- An、Khoo 和 Cui（2017）的三维曲板主算例是五层正交各向异性、四边固支曲板，并采用非定常 Euler 流场。它与当前各向同性 Dowell–Airy/Pinho 模型的本构、边界和气动力均不相同，不能通过“等效弹性模量”作严格数值验证。

直接可比算例的结果表明：

1. Pinho 正弦振型模型通过了验证。在 \(0\le H/h\le3\) 的五个点上，临界动压误差不超过 \(0.453\%\)；在 Liu 等图 4 的 \(H/h=1.25\) 点，误差为 \(-0.0169\%\)。
2. 当前 Dowell–Airy 纠错版只在平板和极小横向曲率下吻合；随着横向曲率增大，它给出相反的临界动压趋势，在 \(H/h=1.25,2,3\) 时误差分别为 \(-16.10\%,-34.88\%,-59.37\%\)。
3. 两个模型采用相同的一阶活塞气动力、相同的 \(\mu/M_\infty=0.01\) 和相同的模态截断，而 Pinho 能重现参考结果。因此此处 Dowell 偏差不能归因于气动力模型，优先指向其横向曲率下的 Airy 均匀膜力闭合/曲率耦合装配。

## 2. 直接验证算例

Liu 等（2026）第 4.2 节参数为：

\[
a=b=0.305\ {\rm m},\qquad h=a/100,\qquad
E=69\ {\rm GPa},\quad \nu=0.25,\quad
\rho_s=2700\ {\rm kg/m^3},
\]

\[
H/h=1.25,\qquad M_\infty=2,\qquad{\rm SSSS}.
\]

图 4 使用 de Dominicis 和 Riso（2024）的单跨横流曲板结果作参考。后者还给出了相同无量纲问题在五个曲率点的收敛结果。验证统一采用

\[
\Lambda=\frac{2q_\infty a^3}
{D\sqrt{M_\infty^2-1}},\qquad
g_a=\sqrt{\Lambda\,\frac{\mu}{M_\infty}},
\qquad \frac{\mu}{M_\infty}=0.01.
\]

曲率必须放在展向：

\[
\Gamma_x=0,\qquad \Gamma_y=8H/h.
\]

Pinho 模型采用

\[
u,v,w\ \propto\
\sin\frac{m\pi x}{a}\sin\frac{n\pi y}{b},
\]

即与参考模型一致的四边面内不可移动 SSSS 解释，并保留面内惯性。几何采用浅抛物圆柱面；积分阶数至少为
\(\max(16,2M+4)\times\max(16,2N+4)\)。

## 3. 临界颤振动压结果

| \(H/h\) | \(M\times N\) | 参考 \(\Lambda_{\rm cr}\) | Pinho | Pinho 误差 | Dowell–Airy | Dowell 误差 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | \(6\times1\) | 514.090 | 513.965 | -0.0243% | 514.102 | +0.0022% |
| 0.125 | \(7\times1\) | 514.724 | 514.727 | +0.0005% | 514.141 | -0.1133% |
| 1.25 | \(7\times3\) | 520.596 | 520.508 | -0.0169% | 436.797 | -16.0968% |
| 2 | \(7\times3\) | 545.240 | 545.195 | -0.0082% | 355.078 | -34.8767% |
| 3 | \(7\times5\) | 721.945 | 725.215 | +0.4529% | 293.359 | -59.3654% |

Pinho 质量矩阵在这些正弦基算例中的条件数约为
\(1.00\sim1.01\)，故上述吻合并非病态矩阵或正则化产生的偶然结果。

高曲率 \(H/h=3\) 的约 \(0.45\%\) 偏差可由两种浅壳实现的高阶几何差异解释：
参考模型使用 Donnell 型恒定曲率浅壳项，当前 Pinho 装配仍保留中面度量和 Sanders–Koiter 几何项。

## 4. 非线性极限环幅值

为避免只用线性特征值判断模型，采用 12 个 Pinho 干态结构振型进行
时间域降阶积分，并从高动压向低动压连续跟踪 LCO 分支。Liu 图 4(a)
的红色高保真 FSI 曲线按图读数，读图不确定度约为 \(\pm0.02\)。

| \(\Lambda\) | 高保真 FSI \(w/h\) | Pinho + 一阶活塞 \(w/h\) | 相对差 |
|---:|---:|---:|---:|
| 525 | 0.15 | 0.196 | +30.9% |
| 550 | 0.34 | 0.343 | +0.8% |
| 575 | 0.46 | 0.444 | -3.6% |
| 600 | 0.56 | 0.519 | -7.3% |
| 625 | 0.64 | 0.571 | -10.8% |
| 650 | 0.72 | 0.559 | -22.4% |
| 675 | 0.77 | 0.648 | -15.9% |
| 700 | 0.83 | 0.715 | -13.9% |

这项结果给出比临界点更严格的结论：

- 在 \(\Lambda=550\sim625\) 的主要 LCO 区间，Pinho 幅值与高保真 FSI
  的差别约为 \(1\%\sim11\%\)，说明当前非线性膜力闭合具有定量可用性；
- 临界点附近的相对误差较大，但绝对幅值差仅约 \(0.046h\)，且该区间
  对积分时长、初扰动和图像读数非常敏感；
- 在 \(\Lambda\ge650\) 时，一阶活塞 Pinho 总体低估全流场 FSI 幅值，
  并在 625--650 之间出现轻微非单调变化。该差异不能靠继续调基函数
  消除，说明高动压下气动力近似和 LCO 分支选择开始成为主误差源；
- 当前 Dowell–Airy 模型在该曲率下的临界点已经提前到 436.8，故把它
  在 525--700 的响应直接与同一 FSI 曲线比较没有相同的相对超临界度，
  不构成有意义的非线性验证。

因此，Pinho 模型通过了“临界动压 + 中等超临界 LCO 幅值”的联合验证，
但不能据此称为全 Euler/NS 高保真等价模型。

## 5. Liu 等（2026）频率数据的量纲审计

在 \(H/h=1.25\) 临界点：

| 频率来源 | \(f\) (Hz) |
|---|---:|
| 当前 Pinho，de Dominicis 载体 \(a=1\) m、\(h=0.01\) m | 133.019 |
| de Dominicis 表 8 的滤波频率 | 132.941 |
| Liu 图 4(b) 在 \(\Lambda\approx520\) 附近的读图值 | 约 132 |
| 当前 Pinho 按 Liu 正文 \(a=0.305\) m、\(h=a/100\) 换算 | 419.66 |

在保持 \(a/h=100\) 时，物理频率满足

\[
f\propto \frac{1}{a}\sqrt{\frac{E}{\rho_s}}.
\]

因此 Liu 图 4(b) 的约 \(132\) Hz 实际对应其引用文献所用的
\(a=1\) m 载体，而不对应正文声明的 \(a=0.305\) m。最合理的解释是该图沿用了参考文献的有量纲频率而没有按新尺寸重标度，或正文尺寸存在误印。

这不会破坏无量纲临界动压的验证，但意味着不能同时把图 4(b) 的 Hz 值和正文的 \(0.305\) m 尺寸当作正确数据。

## 6. An、Khoo 和 Cui（2017）为什么不能直接验证

其三维曲板主算例为

\[
a=b=1\ {\rm m},\quad h=0.005\ {\rm m},\quad
H/h=5\ \text{或}\ 10,
\]

\[
E_1=40\ {\rm GPa},\quad E_2=1\ {\rm GPa},\quad
G_{12}=0.6\ {\rm GPa},\quad G_{13}=0.5\ {\rm GPa},
\quad \nu_{12}=0.25,\quad \rho_s=1500\ {\rm kg/m^3},
\]

采用五层 \([0/90/0/90/0]\) 或
\([45/-45/45/-45/45]\) 铺层、四边固支、三维非定常 Euler 流场，
马赫数为 \(0.76,0.96,1.2,1.67\)。

严格对比至少需要同时具备：

1. 层合板完整 \(A,B,D,A_s\) 矩阵及铺层坐标变换；
2. 与论文一致的 CCCC 位移和转角约束；
3. 能描述激波、局部亚声速区和流动分离的 Euler/CFD 气动力，或从该 CFD 提取的局部气动力修正；
4. 与论文一致的静态预变形分支和时间域颤振判据。

将五层板替换成一个“等效 \(E\)”会丢失
\(D_{11}/D_{22}\)、\(D_{12}\)、\(D_{66}\) 以及可能的弯扭耦合，所得误差无法用于判断当前膜力或气动力模型是否正确。

该文仍有两项间接用途：

- 其二维各向同性平板算例可检查时间积分器和低曲率平板气动力，但不能验证三维曲率闭合；
- 其 \(M_\infty=1.2,\ H/h=10\) 结果出现弓形激波和局部亚声速区，明确说明一阶活塞理论在这类工况下不具备适用条件；\(M_\infty=1.67\) 的弱扰动工况才更接近局部活塞模型的使用范围。

## 7. 可复现文件

- `examples/validate_high_fidelity_crossstream_panel.m`
- `results/high_fidelity_crossstream_validation/critical_flutter_comparison.csv`
- `results/high_fidelity_crossstream_validation/frequency_definition_audit.csv`
- `results/high_fidelity_crossstream_validation/lco_amplitude_comparison.csv`
- `results/high_fidelity_crossstream_validation/validation_scope.csv`
- `results/high_fidelity_crossstream_validation/critical_flutter_comparison.png`
- `results/high_fidelity_crossstream_validation/lco_amplitude_comparison.png`

该脚本只增加验证算例和结果文件，没有修改两个模型的控制方程。

## 8. 文献

1. H. Liu et al., “Nonlinear aero-thermo-elastic analysis of multi-bay
   composite curved panels in cross-stream supersonic flow,”
   *Aerospace Science and Technology*, 177 (2026) 112902.
2. X. An, B. C. Khoo, Y. Cui, “Nonlinear aeroelastic analysis of curved
   laminated composite panels,” *Composite Structures*, 179 (2017) 377–414.
3. D. de Dominicis, C. Riso, “Limit-Cycle Oscillation Prediction in
   Supersonic Panels Using Pre-Flutter Transient Responses,”
   AIAA SciTech Forum, 2024, DOI: 10.2514/6.2024-0190.
