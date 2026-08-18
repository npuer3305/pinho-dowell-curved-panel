function cfg = defaultPanelConfig()
%DEFAULTPANELCONFIG Baseline Pinho-Dowell curved panel parameters.
% 所有长度采用 SI 制，角度采用弧度。

% 矩形参数域尺寸。
cfg.domain.a = 0.50;
cfg.domain.b = 0.35;

% 曲板中面设置。
% kind 可取 "flat", "parabolic", "cylindrical", "custom"。
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.004;
cfg.surface.Hy = -0.002;
cfg.surface.Hxy = 0.000;
cfg.surface.customR = [];
cfg.surface.fdStep = 1.0e-5;

% 各向同性材料参数；若提供 cfg.material.ABD，则优先使用自定义层合板 ABD。
cfg.material.E = 70.0e9;
cfg.material.nu = 0.33;
cfg.material.rho = 2700.0;
cfg.material.h = 1.0e-3;
cfg.material.ABD = [];

% Ritz enriched cosine 基阶数。总模态数 N=mMax*nMax，每个位移分量各 N 个自由度。
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;
cfg.ritz.basis = "enrichedCosine";

% ShellPy enriched cosine 边界条件：
% u/v 为 C0 集，支持 S/F；w 为 C1 集，支持 S/F/C/FC。
cfg.ritz.boundary.u.xi1 = ["S", "S"];
cfg.ritz.boundary.u.xi2 = ["S", "S"];
cfg.ritz.boundary.v.xi1 = ["S", "S"];
cfg.ritz.boundary.v.xi2 = ["S", "S"];
cfg.ritz.boundary.w.xi1 = ["S", "S"];
cfg.ritz.boundary.w.xi2 = ["S", "S"];

% Gauss 面积分点数。曲率较大或模态阶数较高时应适当增大。
cfg.quad.nx = 10;
cfg.quad.ny = 10;

% 动态质量坐标调理。富集 C1 边界函数同时包含位移型和斜率型函数，
% 原始广义坐标具有不同尺度；直接使用 dimensional M 的条件数会混合
% 单位效应和真正的近线性相关。动态求解前先对角尺度化质量 Gram 矩阵，
% 再删除相对质量小于阈值的组合并作质量白化。
cfg.numerics.massConditioning.enabled = true;
cfg.numerics.massConditioning.relativeRankTolerance = 1.0e-10;
cfg.numerics.massConditioning.rankPolicy = "truncate";
cfg.numerics.massConditioning.minimumRetainedRank = 1;
cfg.numerics.massConditioning.report = false;

% 结构阻尼参数。当前使用 Rayleigh 阻尼。
cfg.structural.zeta = 0.003;
cfg.structural.damping = "rayleigh";

% 非线性内力加速：将面积积分预计算为二阶/三阶张量。
cfg.nonlinear.precomputeTensors = true;
cfg.nonlinear.kinematics = "fullGreenLagrange";
cfg.nonlinear.maxTensorModes = 40;
% ShellPy 对标后非线性张量包含 u/v/w 全自由度，内存按 ndof^4 增长。
cfg.nonlinear.maxTensorDofs = 45;

% Dowell 一阶活塞/准定常气动力参数。
cfg.aero.enabled = true;
% Select either the Dowell curvature-modified baseline or Yang local flow.
cfg.aero.model = "curvatureModified";
cfg.aero.localFlow = [];
cfg.aero.Mach = 2.0;
cfg.aero.rhoInf = 0.0889;
cfg.aero.soundSpeed = 340.0;
cfg.aero.UInf = cfg.aero.Mach * cfg.aero.soundSpeed;
cfg.aero.dynamicPressure = [];
cfg.aero.flowAngle = 0.0;
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;
% 非空时直接匹配 Azzouz 无量纲气动阻尼 g_a=sqrt(lambda*Ca)。
% 这会覆盖由 Mach/UInf 计算的活塞阻尼，但不改变斜率气动力。
cfg.aero.nondimDampingParameter = [];

% 外载荷：pressure 为均布横向压力，thermalResultants 为 [Nx; Ny; Nxy]。
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

% 时域积分参数和初始扰动幅值；dt 为经典四阶 Runge-Kutta 固定步长（秒）。
cfg.time.tspan = [0.0, 0.015];
cfg.time.dt = 1.0e-3;
cfg.time.initialW = 0.10 * cfg.material.h;
end
