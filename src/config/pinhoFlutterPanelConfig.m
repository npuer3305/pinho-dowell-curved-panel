function cfg = pinhoFlutterPanelConfig(boundaryPreset, HOverH, lambda, mMax, nMax)
%PINHOFLUTTERPANELCONFIG Pinho 富集 Ritz 非线性颤振配置。
% boundaryPreset 的边界顺序为 [xi1=0, xi1=a, xi2=0, xi2=b]。
% 每个字符可取 C（固支）、S（简支）、F（自由）或
% R（横向位移自由、转角约束），例如 "SSSS"、"CCCC"、"CFFF"。
%
% 也可以传入结构体，直接设置 cfg.ritz.boundary，从而分别指定
% u、v、w 在各边上的约束。

if nargin < 1 || isempty(boundaryPreset)
    boundaryPreset = "SSSS";
end
if nargin < 2 || isempty(HOverH)
    HOverH = 1.0;
end
if nargin < 3 || isempty(lambda)
    lambda = 100.0;
end
if nargin < 4 || isempty(mMax)
    mMax = 6;
end
if nargin < 5 || isempty(nMax)
    nMax = 5;
end

validateattributes(HOverH, {'numeric'}, ...
    {'real', 'finite', 'scalar'});
validateattributes(lambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(mMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
validateattributes(nMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});

cfg = defaultPanelConfig();

% 使用与 Dowell/Azzouz 验收算例相同的有量纲参数载体。
% 方程保持有量纲形式，仅在气动力装配处将 lambda 转换为物理动压。
cfg.domain.a = 12.0 * 0.0254;
cfg.domain.b = 12.0 * 0.0254;
cfg.material.h = 0.04 * 0.0254;
cfg.material.E = 71.0e9;
cfg.material.nu = 0.30;
cfg.material.rho = 2700.0;
cfg.material.ABD = [];

% Azzouz 式 (4.1)：w0=-0.5*(x-a/2)^2/Rx。取中心挠度为零时，
% 两侧边界位于 -H；因此对于图 4.33 中定义为正值的 H/h，
% 此处有符号抛物线参数 Hx 取负值。
cfg.surface.kind = "parabolic";
cfg.surface.Hx = -HOverH * cfg.material.h;
cfg.surface.Hy = 0.0;
cfg.surface.Hxy = 0.0;
cfg.surface.fdStep = 2.0e-5;

cfg.ritz.basis = "enrichedCosine";
cfg.ritz.mMax = mMax;
cfg.ritz.nMax = nMax;
if isstruct(boundaryPreset)
    cfg.ritz.boundary = boundaryPreset;
    presetName = "CUSTOM";
else
    [cfg.ritz.boundary, presetName] = boundaryFromPreset(boundaryPreset);
end

cfg.quad.nx = max(16, 2 * mMax + 4);
cfg.quad.ny = max(16, 2 * nMax + 4);

% 完整非线性张量的规模按 (3*mMax*nMax)^4 增长；时域计算改用
% 对小规模模态空间的直接数值积分投影。
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "fullGreenLagrange";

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

cfg.reference.name = "Pinho 富集 Ritz 非线性曲板颤振";
cfg.reference.boundaryPreset = presetName;
cfg.reference.edgeOrder = ["xi1=0", "xi1=a", "xi2=0", "xi2=b"];
cfg.reference.HOverH = HOverH;
cfg.reference.lambda = lambda;
cfg.reference.Ca = cfg.aero.nondimDampingParameter;
end

function [boundary, preset] = boundaryFromPreset(boundaryPreset)
%BOUNDARYFROMPRESET 将物理边缘标签转换为字段约束。
preset = upper(char(string(boundaryPreset)));
if numel(preset) ~= 4 || any(~ismember(preset, 'CSFR'))
    error("pinhoFlutterPanelConfig:boundaryPreset", ...
        "边界预设必须包含四个 C/S/F/R 字符。");
end

% C0 边界代码：S 约束相应位移分量，F 表示自由。
uCodes = repmat('F', 1, 4);
vCodes = repmat('F', 1, 4);
thetaXCodes = repmat('F', 1, 4);
thetaYCodes = repmat('F', 1, 4);
wCodes = strings(1, 4);
for edge = 1:4
    code = preset(edge);
    switch code
        case 'C'
            uCodes(edge) = 'S';
            vCodes(edge) = 'S';
            thetaXCodes(edge) = 'S';
            thetaYCodes(edge) = 'S';
            wCodes(edge) = "C";
        case 'S'
            % 简支边约束面内法向位移，但允许切向滑动。
            if edge <= 2
                uCodes(edge) = 'S';
                % xi1 边上的 w=0 同时使切向 xi2 斜率为零；
                % thetaY 是相应的 FSDT 转角。
                thetaYCodes(edge) = 'S';
            else
                vCodes(edge) = 'S';
                thetaXCodes(edge) = 'S';
            end
            wCodes(edge) = "S";
        case 'F'
            wCodes(edge) = "F";
        case 'R'
            wCodes(edge) = "FC";
    end
end

boundary.u.xi1 = reshape(string(uCodes(1:2).'), 1, 2);
boundary.u.xi2 = reshape(string(uCodes(3:4).'), 1, 2);
boundary.v.xi1 = reshape(string(vCodes(1:2).'), 1, 2);
boundary.v.xi2 = reshape(string(vCodes(3:4).'), 1, 2);
boundary.w.xi1 = wCodes(1:2);
boundary.w.xi2 = wCodes(3:4);
boundary.thetaX.xi1 = reshape(string(thetaXCodes(1:2).'), 1, 2);
boundary.thetaX.xi2 = reshape(string(thetaXCodes(3:4).'), 1, 2);
boundary.thetaY.xi1 = reshape(string(thetaYCodes(1:2).'), 1, 2);
boundary.thetaY.xi2 = reshape(string(thetaYCodes(3:4).'), 1, 2);
end
