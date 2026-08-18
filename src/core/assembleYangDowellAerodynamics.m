function aerodynamic = assembleYangDowellAerodynamics( ...
        cfg, modeM, modeQ)
%ASSEMBLEYANGDOWELLAERODYNAMICS 项目 Yang 局部活塞数据到正弦上。
%
% 归一化遵循除以后的DowellRitz方程
% 正弦模范数 1/4。  轮廓比参考
% 自由流一阶活塞系数2*q_inf/beta_inf。

if ~isfield(cfg, "aero") || ~isfield(cfg.aero, "localFlow") ...
        || isempty(cfg.aero.localFlow)
    error("assembleYangDowellAerodynamics:profile", ...
        "cfg.aero.localFlow 为必填项。");
end
profile = cfg.aero.localFlow;
if ~isfield(profile, "referenceHOverA") ...
        || profile.referenceHOverA <= 0.0
    error("assembleYangDowellAerodynamics:hOverA", ...
        "局部流剖面的 referenceHOverA 必须为正值。");
end

N = numel(modeM);
nx = max(80, 8*max(modeM)+16);
ny = max(40, 8*max(modeQ)+16);
if isfield(cfg.aero, "quadrature")
    if isfield(cfg.aero.quadrature, "nx") ...
            && ~isempty(cfg.aero.quadrature.nx)
        nx = cfg.aero.quadrature.nx;
    end
    if isfield(cfg.aero.quadrature, "ny") ...
            && ~isempty(cfg.aero.quadrature.ny)
        ny = cfg.aero.quadrature.ny;
    end
end
[xq, wx] = gaussLegendre(nx, 0.0, 1.0);
[yq, wy] = gaussLegendre(ny, 0.0, 1.0);

slope = zeros(N, N);
damping = zeros(N, N);
staticPerLambda = zeros(N, 1);
aspect = cfg.aspectAB;
pressureSign = readField(cfg.aero, "pressureSign", -1.0);

for ix = 1:nx
    xi = xq(ix);
    sinM = sin(modeM*pi*xi);
    cosM = cos(modeM*pi*xi);
    for iy = 1:ny
        eta = yq(iy);
        local = evaluateYangLocalFlowProfile(profile, xi, eta);
        sinQ = sin(modeQ*pi*eta);
        cosQ = cos(modeQ*pi*eta);
        phi = sinM.*sinQ;
        dXi = modeM*pi.*cosM.*sinQ;
        dEta = modeQ*pi.*sinM.*cosQ;
        dFlow = cos(local.flowAngle)*dXi ...
            + aspect*sin(local.flowAngle)*dEta;
        weight = 4.0*wx(ix)*wy(iy);
        slope = slope + weight*local.slopeRatio ...
            *(phi*dFlow.');
        damping = damping + weight*local.dampingRatio ...
            *(phi*phi.');
        staticPerLambda = staticPerLambda ...
            + weight*pressureSign ...
            *local.staticSlopeEquivalent ...
            /profile.referenceHOverA*phi;
    end
end

aerodynamic.slope = slope;
aerodynamic.damping = damping;
aerodynamic.staticPerLambda = staticPerLambda;
aerodynamic.profileQualification = readField( ...
    profile, "qualification", "未指定的局部平均流");
end

function value = readField(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
