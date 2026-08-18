function cfg = azzouz2005PanelConfig(HOverH, lambda, mMax, nMax)
%AZZOUZ2005PANELCONFIG Azzouz (2005) 圆柱形曲板基准。
% 参考案例为简支 12 英寸 x 12 英寸 x 0.04 英寸
% 采用的各向同性铝板见表4.2和图4.33。  曲率是
% 流向，偏航角为零，无量纲气动
% 阻尼参数Ca=0.01。

if nargin < 1 || isempty(HOverH)
    HOverH = 1.0;
end
if nargin < 2 || isempty(lambda)
    lambda = 0.0;
end
if nargin < 3 || isempty(mMax)
    mMax = 8;
end
if nargin < 4 || isempty(nMax)
    nMax = 1;
end

validateattributes(HOverH, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(lambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

cfg = defaultPanelConfig();

% Azzouz 表4.2 尺寸和材料data（SI换算）。
cfg.domain.a = 12.0 * 0.0254;
cfg.domain.b = 12.0 * 0.0254;
cfg.material.h = 0.04 * 0.0254;
cfg.material.E = 71.0e9;
cfg.material.nu = 0.30;
cfg.material.rho = 2700.0;
cfg.material.ABD = [];

% 从弦 a 和升 H 获得精确的圆弧半径。
% Azzouz 后接负号(4.1)，w0=-0.5*(x-a/2)^2/Rx。
rise = HOverH * cfg.material.h;
if rise == 0.0
    cfg.surface.kind = "flat";
    cfg.surface.radius = inf;
else
    cfg.surface.kind = "cylindrical";
    cfg.surface.radius = -(cfg.domain.a^2 + 4.0 * rise^2) / (8.0 * rise);
end
cfg.surface.fdStep = 2.0e-5;

% Azzouz 边缘约束：
% u(0,y)=u(a,y)=0，v(x,0)=v(x,b)=0，所有边上的w=0。
% 特定于字段的Navier函数直接施加这些条件。
cfg.ritz.basis = "navier";
cfg.ritz.mMax = mMax;
cfg.ritz.nMax = nMax;
cfg.ritz.boundary.u.xi1 = ["S", "S"];
cfg.ritz.boundary.u.xi2 = ["F", "F"];
cfg.ritz.boundary.v.xi1 = ["F", "F"];
cfg.ritz.boundary.v.xi2 = ["S", "S"];
cfg.ritz.boundary.w.xi1 = ["S", "S"];
cfg.ritz.boundary.w.xi2 = ["S", "S"];

cfg.quad.nx = max(16, 2 * mMax + 2);
cfg.quad.ny = max(10, 2 * nMax + 6);
cfg.nonlinear.precomputeTensors = true;
cfg.nonlinear.maxTensorDofs = max(cfg.nonlinear.maxTensorDofs, 3 * mMax * nMax);

% Azzouz 等式（2.207）：g_a=sqrt(lambda*Ca)，其中Ca=0.01。
cfg.aero.enabled = true;
cfg.aero.Mach = 5.0;
cfg.aero.flowAngle = 0.0;
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;
cfg.aero.nondimDampingParameter = 0.01;
beta = sqrt(cfg.aero.Mach^2 - 1.0);
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = lambda * abd.D(1, 1) * beta / ...
    (2.0 * cfg.domain.a^3);

cfg.structural.zeta = 0.0;
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

cfg.reference.name = "Azzouz (2005)，表4.2和图4.33";
cfg.reference.HOverH = HOverH;
cfg.reference.lambda = lambda;
cfg.reference.Ca = 0.01;
cfg.reference.yawDegrees = 0.0;
end
