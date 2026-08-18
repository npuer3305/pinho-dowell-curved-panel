# Yang–Zhou–Gu 流场修正局部活塞模型：双模型实现与验证

## 1. 实现范围

两套结构模型均保留原有 `curvatureModified` 气动力，并新增
`yangLocalPiston`：

\[
\Delta p
=\Delta p_s(x,y)
+\frac{2q_l(x,y)}{\sqrt{M_l^2(x,y)-1}}\,
\mu(x,y)
\left[
\frac{\dot w}{V_l(x,y)}
+\frac{\partial w}{\partial s_l}
\right].
\]

Pinho 模型在结构高斯点逐点装配局部气动刚度、阻尼和静载；Dowell–Airy
模型对同一局部流场执行带显式模态范数 \(1/4\) 的 Gauss 投影。两者共享
相同的无量纲局部流场：

\[
r_K=\frac{q_l\beta_\infty\mu}{q_\infty\beta_l},
\qquad
r_C=r_K\frac{U_\infty}{V_l},
\qquad
r_p=\frac{\Delta p_s}{2q_\infty/\beta_\infty}.
\]

其中 \(\beta=\sqrt{M^2-1}\)。

## 2. 稳态流场来源

代码支持三种使用方式：

1. `uniform`：平板和均匀流严格退化验证；
2. `tangentWedge`：附着弱激波/Prandtl–Meyer 膨胀波工程估算；
3. `makeYangLocalFlowProfileFromCfdTable`：导入真正的 CFD 表面局部流。

本次对比使用第二种方法，因为 Yang、Zhou 和 Gu 的论文只发表了局部流场
曲线图，没有给出可直接读取的 CFD 数值数组。因此本次结果验证了
Yang 局部活塞公式及其预期趋势，但不能冒充原论文 CFD 数值的逐点复现。

## 3. 数值验收

平板均匀流极限：

| 验收项 | 相对误差 |
|:---|---:|
| Pinho 气动刚度 | 0 |
| Pinho 气动阻尼 | 0 |
| Dowell 数值投影与解析气动刚度 | \(4.52\times10^{-15}\) |
| Dowell 数值投影与单位阻尼矩阵 | \(2.72\times10^{-15}\) |

平板首颤振动压进一步给出：

| 结构模型 | 曲率修正 | Yang 局部流 | 差值 |
|:---|---:|---:|---:|
| Pinho | 514.0625 | 514.0625 | 0 |
| Dowell–Airy | 514.6875 | 514.6875 | 0 |

## 4. 首失稳动压比较

共同参数采用 Yang 论文的
\(a=b=0.5\,\mathrm{m}\)、\(h=0.002\,\mathrm{m}\)、
\(E=78.55\,\mathrm{GPa}\)、\(\nu=0.3\)、
\(\rho_s=2710\,\mathrm{kg/m^3}\)、\(M_\infty=2\)、
\(\rho_\infty=0.364\,\mathrm{kg/m^3}\) 和
\(a_\infty=295.065\,\mathrm{m/s}\)。计算完整扫描
\(0\le\lambda\le2000\)。

| \(H/h\) | 结构 | 曲率修正首失稳 | Yang 首失稳 | 变化 |
|---:|:---|---:|---:|---:|
| 0.0 | Pinho | 514.0625 | 514.0625 | 0 |
| 0.0 | Dowell | 514.6875 | 514.6875 | 0 |
| 0.1 | Pinho | 512.8125 | 512.8125 | 0 |
| 0.1 | Dowell | 513.4375 | 513.4375 | 0 |
| 1.0 | Pinho | 495.3125 | 494.6875 | -0.126% |
| 1.0 | Dowell | 486.5625 | 486.5625 | 0 |
| 5.0 | Pinho | 852.1875 | 766.5625 | -10.05% |
| 5.0 | Dowell | 244.6875 | 247.1875 | +1.02% |
| 10.0 | Pinho | 627.1875 | 578.4375 | -7.77% |
| 10.0 | Dowell | 104.0625 | 98.4375 | -5.41% |

小曲率时两种气动力一致；高曲率时，Pinho 及 \(H/h=10\) 的 Dowell
均给出更低的首失稳边界，与 Yang 论文关于传统曲率修正方法偏不保守的
结论一致。

Dowell 在高曲率下有多个不稳定窗口，不能只比较第一临界值：

| \(H/h\) | 气动力 | 不稳定窗口 |
|---:|:---|:---|
| 5 | 曲率修正 | [244.6875, 336.5625], [612.1875, 2000+] |
| 5 | Yang | [247.1875, 323.4375], [599.0625, 2000+] |
| 10 | 曲率修正 | [104.0625, 135.9375], [255.3125, 351.5625], [795.9375, 2000+] |
| 10 | Yang | [98.4375, 126.5625], [254.0625, 317.1875], [783.4375, 2000+] |

在 \(H/h=5\) 的 Dowell 第一窗口中，Yang 首边界略升高，但窗口明显缩短，
第二窗口提前；这说明气动力变化与 Airy 膜力闭合产生了分支相关的耦合，
并非所有窗口都会按同一方向平移。

## 5. 结论和限制

- 新气动力层在平板/均匀流极限严格退化到原代码。
- 小曲率下两种气动力几乎相同，复现了 Yang 论文的定性结论。
- 大曲率下局部稳态流会使多数颤振边界降低约 5%–10%，证明原先的均匀
  自由流曲率修正可能不保守。
- Pinho 与 Dowell 在 \(H/h\ge5\) 仍有很大差异，主要来自结构和膜力闭合，
  不是局部气动力模型能够消除的。
- 当前高曲率数值使用激波—膨胀波工程基流。只有导入与当前几何、静态
  变形和马赫数一致的 Euler/URANS 表面流场后，才是严格的
  Yang–Zhou–Gu CFD 修正结果。

## 6. 可复现文件

- `src/core/makeYangLocalFlowProfile.m`
- `src/core/makeYangLocalFlowProfileFromCfdTable.m`
- `src/core/evaluateYangLocalFlowProfile.m`
- `src/core/assembleYangDowellAerodynamics.m`
- `examples/compare_yang_local_piston_two_models.m`
- `examples/postprocess_yang_local_piston_comparison.m`
- `tests/test_yang_local_piston.m`
- `results/yang_local_piston_comparison/`
