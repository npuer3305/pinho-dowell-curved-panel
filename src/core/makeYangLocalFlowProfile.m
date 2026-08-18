function profile = makeYangLocalFlowProfile(cfg, options)
%MAKEYANGLOCALFLOWPROFILE 构造 Yang–Zhou–Gu 局部活塞理论的平均流数据。
%
% Yang、Zhou 和 Gu（JSV 333，2014）先由 CFD 获得定常壁面压力、
% 局部动压、马赫数与速度，再针对平均流附近的小扰动运动应用
% 活塞理论。本函数构造与此过程一致的数据接口，并提供两种来源：
%
% “uniform”：用于平板/均匀流极限的精确验证；
% “tangentWedge”：沿流向表面的二维工程激波—膨胀估算。
%
% 若要严格复现 Yang 模型，应使用 CFD 提取场替换工程剖面；
% CFD 数据需采用下文记录的相同归一化字段。

if nargin < 2
    options = struct();
end
source = lower(string(readOption(options, "source", "tangentWedge")));
sampleCount = readOption(options, "sampleCount", 401);
gamma = readOption(options, "gamma", 1.4);
compressionSlopeSign = readOption( ...
    options, "compressionSlopeSign", 1.0);

validateattributes(sampleCount, {'numeric'}, ...
    {'real','finite','scalar','integer','>=',5});
validateattributes(gamma, {'numeric'}, ...
    {'real','finite','scalar','>',1});
validateattributes(compressionSlopeSign, {'numeric'}, ...
    {'real','finite','scalar','nonzero'});
if ~isfield(cfg, "aero") || ~cfg.aero.enabled
    error("makeYangLocalFlowProfile:aero", ...
        "cfg.aero 必须描述启用的超音速流。");
end
if cfg.aero.Mach <= 1.0
    error("makeYangLocalFlowProfile:mach", ...
        "Yang 局部活塞理论需要超音速局部平均流。");
end

aero = normalizeReferenceFlow(cfg.aero, gamma);
xi = linspace(0.0, 1.0, sampleCount).';
etaMid = 0.5;
slope = zeros(sampleCount, 1);
for i = 1:sampleCount
    x = xi(i)*cfg.domain.a;
    y = etaMid*cfg.domain.b;
    geom = pinhoGeometryAt(cfg.surface, x, y, cfg.domain);
    slope(i) = cos(aero.flowAngle)*geom.R1(3) ...
        + sin(aero.flowAngle)*geom.R2(3);
end
surfaceAngle = atan(slope);
mu = cos(surfaceAngle);

machRatio = ones(sampleCount, 1);
pressureRatio = ones(sampleCount, 1);
densityRatio = ones(sampleCount, 1);
temperatureRatio = ones(sampleCount, 1);
velocityRatio = ones(sampleCount, 1);
waveKind = strings(sampleCount, 1);

switch source
    case "uniform"
        waveKind(:) = "uniform";
    case "tangentwedge"
        for i = 1:sampleCount
            turn = compressionSlopeSign*surfaceAngle(i);
            state = tangentWedgeState(aero.Mach, turn, gamma);
            machRatio(i) = state.Mach/aero.Mach;
            pressureRatio(i) = state.pressureRatio;
            densityRatio(i) = state.densityRatio;
            temperatureRatio(i) = state.temperatureRatio;
            velocityRatio(i) = state.velocityRatio;
            waveKind(i) = state.waveKind;
        end
    otherwise
        error("makeYangLocalFlowProfile:source", ...
            "不支持局部平均流来源“%s”。", source);
end

localMach = aero.Mach*machRatio;
if any(localMach <= 1.0)
    error("makeYangLocalFlowProfile:localMach", ...
        ["工程平均流剖面包含局部马赫数 <= 1。" ...
         "请改用 Euler/URANS 空气动力学模型，而非局部活塞理论。"]);
end
betaInf = sqrt(aero.Mach^2-1.0);
betaLocal = sqrt(localMach.^2-1.0);
dynamicPressureRatio = pressureRatio.*(localMach/aero.Mach).^2;

% 比率乘以统一的一阶活塞斜率系数，
% 分别为均匀Yang阻尼系数。
slopeRatio = dynamicPressureRatio.*(betaInf./betaLocal).*mu;
dampingRatio = slopeRatio./velocityRatio;

% Delta-p_s除以2*q_inf/beta_inf。  空气动力压力符号为
% 仅当剖面组装成结构模型时应用。
staticSlopeEquivalent = ...
    (pressureRatio-1.0)*betaInf/(gamma*aero.Mach^2);

profile.kind = "yang-local-piston-mean-flow";
profile.source = source;
profile.xi = xi;
profile.eta = etaMid;
profile.slopeRatio = slopeRatio;
profile.dampingRatio = dampingRatio;
profile.staticSlopeEquivalent = staticSlopeEquivalent;
profile.flowAngle = repmat(aero.flowAngle, sampleCount, 1);
profile.mu = mu;
profile.surfaceSlope = slope;
profile.surfaceAngle = surfaceAngle;
profile.localMach = localMach;
profile.localDynamicPressure = aero.dynamicPressure ...
    *dynamicPressureRatio;
profile.localVelocity = aero.UInf*velocityRatio;
profile.localPressure = aero.staticPressure*pressureRatio;
profile.localDensity = aero.rhoInf*densityRatio;
profile.localSoundSpeed = aero.soundSpeed*sqrt(temperatureRatio);
profile.waveKind = waveKind;
profile.referenceMach = aero.Mach;
profile.referenceDynamicPressure = aero.dynamicPressure;
profile.referenceVelocity = aero.UInf;
profile.referenceStaticPressure = aero.staticPressure;
profile.referenceHOverA = cfg.material.h/cfg.domain.a;
profile.gamma = gamma;
profile.compressionSlopeSign = compressionSlopeSign;
profile.isCfdMeanFlow = false;
if source == "uniform"
    profile.qualification = ...
        "仅验证均匀平均流";
else
    profile.qualification = [ ...
        "工程切楔平均流；若需严格复现 Yang–Zhou–Gu 模型，" ...
        "请替换为 CFD 提取场"];
end
end

function aero = normalizeReferenceFlow(aero, gamma)
if ~isfield(aero, "flowAngle") || isempty(aero.flowAngle)
    aero.flowAngle = 0.0;
end
if ~isfield(aero, "soundSpeed") || isempty(aero.soundSpeed)
    if isfield(aero, "UInf") && ~isempty(aero.UInf)
        aero.soundSpeed = aero.UInf/aero.Mach;
    else
        error("makeYangLocalFlowProfile:soundSpeed", ...
            "cfg.aero.soundSpeed 或 UInf 是必需的。");
    end
end
aero.UInf = aero.Mach*aero.soundSpeed;
if ~isfield(aero, "rhoInf") || isempty(aero.rhoInf)
    if isfield(aero, "dynamicPressure") ...
            && ~isempty(aero.dynamicPressure)
        aero.rhoInf = 2.0*aero.dynamicPressure/aero.UInf^2;
    else
        error("makeYangLocalFlowProfile:density", ...
            "cfg.aero.rhoInf 或 dynamicPressure 为必填项。");
    end
end
if ~isfield(aero, "dynamicPressure") ...
        || isempty(aero.dynamicPressure)
    aero.dynamicPressure = 0.5*aero.rhoInf*aero.UInf^2;
end
aero.staticPressure = 2.0*aero.dynamicPressure ...
    /(gamma*aero.Mach^2);
end

function state = tangentWedgeState(MachInf, turn, gamma)
tolerance = 1.0e-12;
if abs(turn) <= tolerance
    state.Mach = MachInf;
    state.pressureRatio = 1.0;
    state.densityRatio = 1.0;
    state.temperatureRatio = 1.0;
    state.velocityRatio = 1.0;
    state.waveKind = "uniform";
elseif turn > 0.0
    state = weakObliqueShock(MachInf, turn, gamma);
else
    state = prandtlMeyerExpansion(MachInf, -turn, gamma);
end
end

function state = weakObliqueShock(MachInf, theta, gamma)
machAngle = asin(1.0/MachInf);
betaGrid = linspace(machAngle+1.0e-9, pi/2.0-1.0e-9, 2001);
residual = thetaFromShockBeta(MachInf, betaGrid, gamma)-theta;
crossing = find(residual(1:end-1).*residual(2:end) <= 0.0, 1, "first");
if isempty(crossing)
    error("makeYangLocalFlowProfile:detachedShock", ...
        ["表面转角 %.4f 度超过马赫数 %.4f 下的" ...
         "附着弱激波极限。"], theta*180.0/pi, MachInf);
end
beta = fzero(@(value) ...
    thetaFromShockBeta(MachInf, value, gamma)-theta, ...
    betaGrid(crossing:crossing+1));

Mn1 = MachInf*sin(beta);
pressureRatio = 1.0 + 2.0*gamma/(gamma+1.0)*(Mn1^2-1.0);
densityRatio = (gamma+1.0)*Mn1^2 ...
    /((gamma-1.0)*Mn1^2+2.0);
temperatureRatio = pressureRatio/densityRatio;
Mn2Squared = (1.0+0.5*(gamma-1.0)*Mn1^2) ...
    /(gamma*Mn1^2-0.5*(gamma-1.0));
Mach = sqrt(Mn2Squared)/sin(beta-theta);

state.Mach = Mach;
state.pressureRatio = pressureRatio;
state.densityRatio = densityRatio;
state.temperatureRatio = temperatureRatio;
state.velocityRatio = Mach/MachInf*sqrt(temperatureRatio);
state.waveKind = "compression";
end

function theta = thetaFromShockBeta(Mach, beta, gamma)
numerator = 2.0*cot(beta).*(Mach^2*sin(beta).^2-1.0);
denominator = Mach^2*(gamma+cos(2.0*beta))+2.0;
theta = atan(numerator./denominator);
end

function state = prandtlMeyerExpansion(MachInf, theta, gamma)
targetNu = prandtlMeyerNu(MachInf, gamma)+theta;
upperMach = max(2.0*MachInf, MachInf+1.0);
while prandtlMeyerNu(upperMach, gamma) < targetNu
    upperMach = 2.0*upperMach;
    if upperMach > 1.0e4
        error("makeYangLocalFlowProfile:expansion", ...
            "无法确定 Prandtl–Meyer 膨胀后的马赫数搜索区间。");
    end
end
Mach = fzero(@(value) ...
    prandtlMeyerNu(value, gamma)-targetNu, [MachInf, upperMach]);
temperatureRatio = ...
    (1.0+0.5*(gamma-1.0)*MachInf^2) ...
    /(1.0+0.5*(gamma-1.0)*Mach^2);
pressureRatio = temperatureRatio^(gamma/(gamma-1.0));
densityRatio = temperatureRatio^(1.0/(gamma-1.0));

state.Mach = Mach;
state.pressureRatio = pressureRatio;
state.densityRatio = densityRatio;
state.temperatureRatio = temperatureRatio;
state.velocityRatio = Mach/MachInf*sqrt(temperatureRatio);
state.waveKind = "expansion";
end

function nu = prandtlMeyerNu(Mach, gamma)
root = sqrt(Mach.^2-1.0);
factor = sqrt((gamma+1.0)/(gamma-1.0));
nu = factor*atan(sqrt((gamma-1.0)/(gamma+1.0))*root) ...
    - atan(root);
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
