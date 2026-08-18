function benchmark = literatureFlutterBenchmarkConfig(spec, orders)
%LITERATUREFLUTTERBENCHMARKCONFIG 将一个文献案例映射到两个模型。
% 必填规格字段：
% boundaryModel、aOverB、aOverH、HOverH、马赫、dampingParameter
% 可选字段：
% nu、E、rho、dowellInplaneCondition、lambdaReference
%
% boundaryModel 是以下之一：
%   SSSS, CCSS, SSCC, CCCC,
% HASHIMOTO_SSSS（x 边上 Nx=0,v=0；y 边上 Ny=0,u=0），
% GANAPATHI_SSSS（所有边上 u=v=w=0）。

if nargin < 2
    orders = struct();
end
mMax = readOption(orders, "mMax", 6);
nMax = readOption(orders, "nMax", 4);
dowellMMax = readOption(orders, "dowellMMax", mMax);
dowellQMax = readOption(orders, "dowellQMax", 1);

aOverB = readRequired(spec, "aOverB");
aOverH = readRequired(spec, "aOverH");
riseOverThickness = readRequired(spec, "HOverH");
mach = readRequired(spec, "Mach");
dampingParameter = readRequired(spec, "dampingParameter");
boundaryModel = upper(string(readRequired(spec, "boundaryModel")));
nu = readOption(spec, "nu", 0.30);
young = readOption(spec, "E", 210.0e9);
density = readOption(spec, "rho", 7800.0);
lambdaReference = readOption(spec, "lambdaReference", 100.0);

% 一米的流向载体保持方程的维度，同时
% 保留所有无量纲文献参数。
a = 1.0;
b = a/aOverB;
h = a/aOverH;
rise = riseOverThickness*h;

[pinhoBoundary, pinhoBoundaryName] = pinhoBoundaryDefinition(boundaryModel);
pinho = pinhoFlutterPanelConfig( ...
    pinhoBoundary, riseOverThickness, lambdaReference, mMax, nMax);
pinho.domain.a = a;
pinho.domain.b = b;
pinho.material.h = h;
pinho.material.E = young;
pinho.material.nu = nu;
pinho.material.rho = density;
pinho.material.ABD = [];
pinho.surface = crossflowCylinder(rise, b);
pinho.ritz.basis = "enrichedCosine";
pinho.quad.nx = max(16, 2*mMax+4);
pinho.quad.ny = max(16, 2*nMax+4);
pinho.nonlinear.precomputeTensors = false;
pinho.nonlinear.kinematics = "fullGreenLagrange";
pinho.aero.enabled = true;
pinho.aero.Mach = mach;
pinho.aero.flowAngle = 0.0;
pinho.aero.pressureSign = -1.0;
pinho.aero.includeDamping = dampingParameter > 0.0;
pinho.aero.nondimDampingParameter = dampingParameter;
abd = makeABD(pinho.material);
beta = sqrt(mach^2-1.0);
pinho.aero.dynamicPressure = lambdaReference*abd.D(1, 1)*beta ...
    /(2.0*a^3);
pinho.structural.zeta = 0.0;
pinho.loads.pressure = 0.0;
pinho.loads.thermalResultants = [0.0; 0.0; 0.0];
pinho.reference.name = "与文献参数匹配的 Pinho 富集模型";
pinho.reference.boundaryPreset = pinhoBoundaryName;
pinho.reference.HOverH = riseOverThickness;
pinho.reference.lambda = lambdaReference;
pinho.reference.Ca = dampingParameter;

dowell = defaultPinhoDowellConfig();
dowell.nu = nu;
dowell.streamwiseModes = dowellMMax;
dowell.spanwiseModes = 1:dowellQMax;
dowell.aspectAB = aOverB;
dowell.gammaX = 0.0;
if rise == 0.0
    radius = inf;
    dowell.gammaY = 0.0;
else
    radius = (0.25*b^2+rise^2)/(2.0*rise);
    dowell.gammaY = a^2/(radius*h);
end
dowell.lambda = lambdaReference;
dowell.muOverM = dampingParameter;
dowell.structuralDamping = 0.0;
dowell.staticPressure = 0.0;
dowell.inplaneCondition = readOption( ...
    spec, "dowellInplaneCondition", "restrained");
dowell.acceptanceArithmetic = "critical";

dowellTransverseSupported = ismember(boundaryModel, ...
    ["SSSS", "HASHIMOTO_SSSS", "GANAPATHI_SSSS"]);

benchmark.spec = spec;
benchmark.pinho = pinho;
benchmark.dowell = dowell;
benchmark.geometry.a = a;
benchmark.geometry.b = b;
benchmark.geometry.h = h;
benchmark.geometry.rise = rise;
benchmark.geometry.radius = radius;
benchmark.geometry.gammaY = dowell.gammaY;
benchmark.geometry.aOverB = aOverB;
benchmark.geometry.aOverH = aOverH;
benchmark.geometry.HOverH = riseOverThickness;
benchmark.pinhoBoundaryName = pinhoBoundaryName;
benchmark.dowellTransverseSupported = dowellTransverseSupported;
end

function surface = crossflowCylinder(rise, chord)
if rise == 0.0
    surface.kind = "flat";
    return;
end
radiusMagnitude = (0.25*chord^2+rise^2)/(2.0*abs(rise));
surface.kind = "cylindrical";
surface.axis = "xi2";
% 负半径将曲板中心置于其两个展开方向边缘之上。
surface.radius = -sign(rise)*radiusMagnitude;
end

function [boundary, name] = pinhoBoundaryDefinition(boundaryModel)
if boundaryModel == "HASHIMOTO_SSSS"
    boundary = baseBoundary();
    % Hashimoto 等式 (14)–(15)：x边上v=0且Nx=0；
    % y 边上 u=0 且 Ny=0。  力的条件是自然的。
    boundary.u.xi1 = ["F", "F"];
    boundary.u.xi2 = ["S", "S"];
    boundary.v.xi1 = ["S", "S"];
    boundary.v.xi2 = ["F", "F"];
    name = "HASHIMOTO_SSSS";
elseif boundaryModel == "GANAPATHI_SSSS"
    boundary = baseBoundary();
    boundary.u.xi1 = ["S", "S"];
    boundary.u.xi2 = ["S", "S"];
    boundary.v.xi1 = ["S", "S"];
    boundary.v.xi2 = ["S", "S"];
    % Ganapathi 与 Varadan（1995）式 (12)：除了
    % u=v=w=0，在 x=+-a 上theta_y=0，在 y=+-b 上theta_x=0。
    % 这些旋转约束不影响三场KL分支，
    % 但当选择五字段FSDT分支时，它们是必需的。
    boundary.thetaY.xi1 = ["S", "S"];
    boundary.thetaX.xi2 = ["S", "S"];
    name = "GANAPATHI_SSSS";
elseif ismember(boundaryModel, ["SSSS", "CCSS", "SSCC", "CCCC"])
    boundary = char(boundaryModel);
    name = boundaryModel;
else
    error("literatureFlutterBenchmarkConfig:boundary", ...
        "不支持文献给出的边界条件“%s”。", boundaryModel);
end
end

function boundary = baseBoundary()
boundary.u.xi1 = ["F", "F"];
boundary.u.xi2 = ["F", "F"];
boundary.v.xi1 = ["F", "F"];
boundary.v.xi2 = ["F", "F"];
boundary.w.xi1 = ["S", "S"];
boundary.w.xi2 = ["S", "S"];
boundary.thetaX.xi1 = ["F", "F"];
boundary.thetaX.xi2 = ["F", "F"];
boundary.thetaY.xi1 = ["F", "F"];
boundary.thetaY.xi2 = ["F", "F"];
end

function value = readRequired(s, name)
if ~isfield(s, name) || isempty(s.(name))
    error("literatureFlutterBenchmarkConfig:missing", ...
        "缺少必需的配置字段“%s”。", name);
end
value = s.(name);
end

function value = readOption(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
