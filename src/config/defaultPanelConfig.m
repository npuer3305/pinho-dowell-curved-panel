function cfg = defaultPanelConfig()
%DEFAULTPANELCONFIG Baseline Pinho-Dowell curved panel parameters.
% 默认算例参数。所有长度采用 SI 制，角度采用弧度。

% 矩形参数域尺寸：xi1 方向长度 a，xi2 方向宽度 b。
cfg.domain.a = 0.50;
cfg.domain.b = 0.35;

% 曲板中面设置。
% kind 可取 "flat"、"parabolic"、"cylindrical"、"custom"。
% Hx/Hy/Hxy 控制抛物面在两个主方向和耦合方向的矢高。
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.004;
cfg.surface.Hy = -0.002;
cfg.surface.Hxy = 0.000;
% customR 用于自定义中面位置矢量 R(xi1, xi2)，必须返回 3x1 向量。
cfg.surface.customR = [];
% fdStep 是几何有限差分的相对步长，步长越小曲率越敏感。
cfg.surface.fdStep = 1.0e-5;

% 各向同性材料参数；若提供 cfg.material.ABD，则优先使用自定义层合板 ABD。
cfg.material.E = 70.0e9;
cfg.material.nu = 0.33;
cfg.material.rho = 2700.0;
cfg.material.h = 1.0e-3;
cfg.material.ABD = [];

% Ritz 正弦基阶数：总模态数 N = mMax * nMax，每个位移分量各 N 个自由度。
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;

% Gauss 积分点数。曲率较大或模态阶数较高时应适当增大。
cfg.quad.nx = 10;
cfg.quad.ny = 10;

% 结构阻尼参数。当前使用 Rayleigh 阻尼，并用前几个固有频率拟合阻尼比。
cfg.structural.zeta = 0.003;
cfg.structural.damping = "rayleigh";

% 非线性内力加速：将面积积分预计算成二阶/三阶张量。
% 当横向 Ritz 模态数较大时，三阶张量会占用较多内存，可关闭或调低上限。
cfg.nonlinear.precomputeTensors = true;
cfg.nonlinear.maxTensorModes = 40;
% ShellPy 对标后非线性张量包含 u/v/w 全自由度，内存按 ndof^4 增长。
% 默认 45 个自由度以内启用预计算；更高阶模态自动回退到 Gauss 点积分。
cfg.nonlinear.maxTensorDofs = 45;

% Dowell 一阶活塞/准定常气动力参数。
cfg.aero.enabled = true;
cfg.aero.Mach = 2.0;
cfg.aero.rhoInf = 0.0889;
cfg.aero.UInf = 680.0;
% dynamicPressure 为空时按 0.5*rhoInf*UInf^2 自动计算。
cfg.aero.dynamicPressure = [];
% flowAngle 是气流相对 xi1 方向的夹角。
cfg.aero.flowAngle = 0.0;
% pressureSign 控制气动力正负号约定；若响应方向相反，可只改该项。
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;

% 外载荷：pressure 为均布横向压力，thermalResultants 为等效热膜力 [Nx; Ny; Nxy]。
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

% 时域积分参数和初始扰动幅值。
cfg.time.tspan = [0.0, 0.015];
cfg.time.initialW = 0.10 * cfg.material.h;
cfg.time.relTol = 1.0e-6;
cfg.time.absTol = 1.0e-8;
end
