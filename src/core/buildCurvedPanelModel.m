function model = buildCurvedPanelModel(cfg)
%BUILDCURVEDPANELMODEL Assemble the ShellPy-aligned three-parameter panel model.
% 保留三参数广义位移 q=[u1,u2,w]，其余尽量对标 ShellPy 的
% Sanders-Koiter 三参数分支：
%   1) Pinho 中面几何和三维 Christoffel 符号；
%   2) Sanders-Koiter 线性膜应变/曲率变化；
%   3) 完整 Green-Lagrange 二次膜应变；
%   4) 曲坐标度量质量矩阵和 shifter 厚度修正；
%   5) Dowell 一阶活塞/准定常气动力接口。

basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
dofs = dofMap(basis.count);
ndof = numel(dofs.all);
abd0 = makeABD(cfg.material);
cfg = normalizeAeroFlow(cfg);

[xq, wx] = gaussLegendre(cfg.quad.nx, 0.0, cfg.domain.a);
[yq, wy] = gaussLegendre(cfg.quad.ny, 0.0, cfg.domain.b);

M = zeros(ndof, ndof);
Ks = zeros(ndof, ndof);
Ka = zeros(ndof, ndof);
Ca = zeros(ndof, ndof);
Fcurv = zeros(ndof, 1);
Qp = zeros(ndof, 1);
QT = zeros(ndof, 1);

qp = repmat(emptyQuadraturePoint(), cfg.quad.nx * cfg.quad.ny, 1);
iq = 0;

for ix = 1:cfg.quad.nx
    for iy = 1:cfg.quad.ny
        iq = iq + 1;
        xi1 = xq(ix);
        xi2 = yq(iy);

        geom = pinhoGeometryAt(cfg.surface, xi1, xi2, cfg.domain);
        vals = evalSineBasis(basis, xi1, xi2);
        weight = wx(ix) * wy(iy) * geom.sqrtA;

        % ShellPy Sanders-Koiter 线性运动学和每个自由度的协变导数缓存。
        [Bm, Bk, kin] = strainMatricesAt(vals, geom, dofs, ndof);
        abd = localShellABD(abd0, geom);

        qp(iq).xi = [xi1; xi2];
        qp(iq).weight = weight;
        qp(iq).geom = geom;
        qp(iq).vals = vals;
        qp(iq).Bm = Bm;
        qp(iq).Bk = Bk;
        qp(iq).abd = abd;
        qp(iq).kin = kin;
        qp(iq).vkSlopeModes = transverseSlopeModes(vals, dofs, ndof);

        % ShellPy 对标质量矩阵：使用 g^{ij}、厚度零/一/二阶惯性矩和 KL 转动项。
        [W0, W1, W2] = densityThicknessMoments(cfg.material, geom);
        M = M + weight * massContribution(kin, geom.gConExt, W0, W1, W2);

        % 结构线性刚度：N/M = [A B; B' D] [gamma; rho]。
        Ks = Ks + weight * ( ...
            Bm.' * abd.A * Bm + Bm.' * abd.B * Bk + ...
            Bk.' * abd.B.' * Bm + Bk.' * abd.D * Bk);

        if cfg.aero.enabled
            xiNormalized = xi1/cfg.domain.a;
            etaNormalized = xi2/cfg.domain.b;
            [kaLocal, caLocal, fLocal] = aeroTermsAt( ...
                vals, geom, cfg.aero, xiNormalized, etaNormalized);
            Ka(dofs.w, dofs.w) = Ka(dofs.w, dofs.w) + weight * kaLocal;
            Ca(dofs.w, dofs.w) = Ca(dofs.w, dofs.w) + weight * caLocal;
            Fcurv(dofs.w) = Fcurv(dofs.w) + weight * fLocal;
        end

        if isfield(cfg.loads, "pressure") && cfg.loads.pressure ~= 0
            Qp(dofs.w) = Qp(dofs.w) + weight * cfg.loads.pressure * vals.phi;
        end

        if isfield(cfg.loads, "thermalResultants") && any(cfg.loads.thermalResultants ~= 0)
            NT = cfg.loads.thermalResultants(:);
            if numel(NT) ~= 3
                error("buildCurvedPanelModel:thermal", "thermalResultants must have 3 entries.");
            end
            QT = QT + weight * (Bm.' * NT);
        end
    end
end

Ks = 0.5 * (Ks + Ks.');
M = 0.5 * (M + M.');
Cs = structuralDampingMatrix(M, Ks, cfg.structural);

model.cfg = cfg;
model.basis = basis;
model.dofs = dofs;
model.ndof = ndof;
model.nMode = basis.count;
model.abd = abd0;
model.qp = qp;
model.M = M;
model.Ks = Ks;
model.Cs = Cs;
model.Ka = Ka;
model.Ca = Ca;
model.Fcurv = Fcurv;
model.Qp = Qp;
model.QT = QT;
model.Fstatic = Fcurv + Qp + QT;

if shouldPrecomputeNonlinearTensors(cfg, ndof)
    model.nl = precomputeNonlinearTensors(model);
else
    model.nl.enabled = false;
    model.nl.reason = "disabled-or-too-many-dofs";
end
end

function cfg = normalizeAeroFlow(cfg)
%NORMALIZEAEROFLOW 用显式 Mach、声速和密度闭合来流量。
if ~isfield(cfg, "aero") || ~cfg.aero.enabled
    return;
end

if isfield(cfg.aero, "soundSpeed") && ~isempty(cfg.aero.soundSpeed)
    if cfg.aero.soundSpeed <= 0
        error("buildCurvedPanelModel:soundSpeed", "cfg.aero.soundSpeed must be positive.");
    end
    cfg.aero.UInf = cfg.aero.Mach * cfg.aero.soundSpeed;
end

if ~isfield(cfg.aero, "dynamicPressure") || isempty(cfg.aero.dynamicPressure)
    cfg.aero.dynamicPressure = 0.5 * cfg.aero.rhoInf * cfg.aero.UInf^2;
end

if ~isfield(cfg.aero, "model") || isempty(cfg.aero.model)
    cfg.aero.model = "curvatureModified";
end
modelName = lower(string(cfg.aero.model));
if modelName ~= "curvaturemodified" && modelName ~= "yanglocalpiston"
    error("buildCurvedPanelModel:aeroModel", ...
        "Unsupported aerodynamic model '%s'.", cfg.aero.model);
end
if modelName == "yanglocalpiston" ...
        && (~isfield(cfg.aero, "localFlow") ...
        || isempty(cfg.aero.localFlow))
    error("buildCurvedPanelModel:localFlow", ...
        "yangLocalPiston requires cfg.aero.localFlow.");
end

% Azzouz 使用 g_a=sqrt(lambda*Ca) 直接规定无量纲气动阻尼。
% 令 t0=sqrt(rho*h*a^4/D)，则物理压力阻尼系数 c_p 满足
% g_a=c_p*a^4/(D*t0)。pressureSign=-1 时 dampingPressureGain<0，
% 移到方程左端后得到正的气动阻尼矩阵。
if isfield(cfg.aero, "nondimDampingParameter") ...
        && ~isempty(cfg.aero.nondimDampingParameter)
    CaNondim = cfg.aero.nondimDampingParameter;
    validateattributes(CaNondim, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});
    if cfg.aero.Mach <= 1.0
        error("buildCurvedPanelModel:mach", ...
            "Nondimensional piston aerodynamics requires Mach > 1.");
    end
    abdRef = makeABD(cfg.material);
    Dref = abdRef.D(1, 1);
    beta = sqrt(cfg.aero.Mach^2 - 1.0);
    lambda = 2.0 * cfg.aero.dynamicPressure * cfg.domain.a^3 / (Dref * beta);
    timeScale = sqrt(cfg.material.rho * cfg.material.h * cfg.domain.a^4 / Dref);
    nondimDamping = sqrt(max(lambda, 0.0) * CaNondim);
    dampingPressure = nondimDamping * Dref * timeScale / cfg.domain.a^4;
    cfg.aero.nondimDynamicPressure = lambda;
    cfg.aero.dampingPressureGain = cfg.aero.pressureSign * dampingPressure;
end
end

function qp = emptyQuadraturePoint()
%EMPTYQUADRATUREPOINT 积分点缓存模板。
qp = struct("xi", [], "weight", [], "geom", [], "vals", [], ...
    "Bm", [], "Bk", [], "abd", [], "kin", [], "vkSlopeModes", []);
end

function slopeModes = transverseSlopeModes(vals, dofs, ndof)
%TRANSVERSESLOPEMODES Cartesian planform slopes used by Marguerre-vK.
% Azzouz's moderate-rotation strain retains only products of transverse
% displacement slopes in the nonlinear membrane strain.
slopeModes = zeros(2, ndof);
slopeModes(1, dofs.w) = vals.w.d1(:).';
slopeModes(2, dofs.w) = vals.w.d2(:).';
end

function abd = localShellABD(abd0, geom)
%LOCALSHELLABD ShellPy 风格的局部壳坐标 ABD。
% 若用户传入自定义 ABD，则认为它已经是目标工程 Voigt 记号下的积分结果。
if isfield(abd0, "usesCustomABD") && abd0.usesCustomABD
    abd = abd0;
    return;
end

Qshell = shellFramePlaneStressQ(abd0.Q, geom);
[I0, I1, I2] = shifterThicknessMoments(abd0.h, geom);

abd.A = I0 * Qshell;
abd.B = I1 * Qshell;
abd.D = I2 * Qshell;
abd.full = [abd.A, abd.B; abd.B.', abd.D];
abd.Q = Qshell;
abd.h = abd0.h;
abd.usesCustomABD = false;
end

function Qshell = shellFramePlaneStressQ(Qlocal, geom)
%SHELLFRAMEPLANESTRESSQ 对标 ShellPy 的 T' * C_material * T。
T = planeStressTransformationVoigt(geom);
Qshell = T.' * Qlocal * T;
Qshell = 0.5 * (Qshell + Qshell.');
end

function T = planeStressTransformationVoigt(geom)
%PLANESTRESSTRANSFORMATIONVOIGT 曲坐标壳应变到局部材料应变的 Voigt 变换。
% ShellPy 使用 e1=normalize(a1), e2=normalize(a^2)，再与倒基 a^alpha 点乘。
a1 = geom.R1;
a2 = geom.R2;
aCon = geom.aCon;
ar1 = aCon(1, 1) * a1 + aCon(1, 2) * a2;
ar2 = aCon(2, 1) * a1 + aCon(2, 2) * a2;

e1 = a1 / norm(a1);
e2 = ar2 / norm(ar2);
T2 = [dot(e1, ar1), dot(e1, ar2); dot(e2, ar1), dot(e2, ar2)];

T = zeros(3, 3);
for j = 1:3
    E = zeros(2, 2);
    if j == 1
        E(1, 1) = 1.0;
    elseif j == 2
        E(2, 2) = 1.0;
    else
        E(1, 2) = 0.5;
        E(2, 1) = 0.5;
    end
    Em = T2 * E * T2.';
    T(:, j) = [Em(1, 1); Em(2, 2); Em(1, 2) + Em(2, 1)];
end
end

function [I0, I1, I2] = shifterThicknessMoments(h, geom)
%SHIFTERTHICKNESSMOMENTS int z^k det(I+zK) dz, k=0,1,2。
traceK = geom.shellpyTraceCurvature;
detK = geom.shellpyGaussianCurvature;
I0 = h + detK * h^3 / 12.0;
I1 = traceK * h^3 / 12.0;
I2 = h^3 / 12.0 + detK * h^5 / 80.0;
end

function [W0, W1, W2] = densityThicknessMoments(material, geom)
%DENSITYTHICKNESSMOMENTS ShellPy 质量矩阵中的厚度惯性矩。
[I0, I1, I2] = shifterThicknessMoments(material.h, geom);
rho = material.rho;
W0 = rho * I0;
W1 = rho * I1;
W2 = rho * I2;
end

function Mloc = massContribution(kin, gConExt, W0, W1, W2)
%MASSCONTRIBUTION int rho g^{ij}(u_i+z mu_i)(u_j+z mu_j) det(A) dz。
U = kin.uModes;
Mu = kin.muModes;
Mloc = W0 * (U.' * gConExt * U) ...
    + W1 * (U.' * gConExt * Mu + Mu.' * gConExt * U) ...
    + W2 * (Mu.' * gConExt * Mu);
end

function [dFlow, zFlow] = flowDerivatives(vals, geom, flowAngle)
%FLOWDERIVATIVES 沿来流方向的 w 导数和初始曲面斜率。
c = cos(flowAngle);
s = sin(flowAngle);
dFlow = c * vals.d1 + s * vals.d2;
zFlow = c * geom.R1(3) + s * geom.R2(3);
end

function [Ka, Ca, Fcurv] = aeroTermsAt( ...
        vals, geom, aero, xiNormalized, etaNormalized)
modelName = lower(string(aero.model));
if modelName == "yanglocalpiston"
    local = evaluateYangLocalFlowProfile( ...
        aero.localFlow, xiNormalized, etaNormalized);
    [dFlow, zFlow] = flowDerivatives( ...
        vals, geom, local.flowAngle);
else
    local = struct();
    [dFlow, zFlow] = flowDerivatives( ...
        vals, geom, aero.flowAngle);
end
%AEROTERMSAT Dowell 一阶活塞/准定常气动力局部矩阵。
if ~isfield(aero, "dynamicPressure") || isempty(aero.dynamicPressure)
    qInf = 0.5 * aero.rhoInf * aero.UInf^2;
else
    qInf = aero.dynamicPressure;
end

if aero.Mach <= 1.0
    error("buildCurvedPanelModel:mach", "Dowell piston aerodynamic model requires Mach > 1.");
end

beta = sqrt(aero.Mach^2 - 1.0);
slopeGain = aero.pressureSign * 2.0 * qInf / beta;
if isfield(aero, "includeDamping") && aero.includeDamping ...
        && isfield(aero, "dampingPressureGain") ...
        && ~isempty(aero.dampingPressureGain)
    dampingGain = aero.dampingPressureGain;
elseif isfield(aero, "includeDamping") && aero.includeDamping
    if modelName == "yanglocalpiston"
        % Yang et al., Eq. (5), uses the local 1/V_l coefficient.
        dampingGain = slopeGain/aero.UInf;
    else
        pistonFactor = (aero.Mach^2 - 2.0) ...
            /(aero.Mach^2 - 1.0);
        dampingGain = slopeGain*pistonFactor/aero.UInf;
    end
else
    dampingGain = 0.0;
end

if modelName == "yanglocalpiston"
    staticPressure = slopeGain*local.staticSlopeEquivalent;
    slopeGain = slopeGain*local.slopeRatio;
    dampingGain = dampingGain*local.dampingRatio;
else
    staticPressure = slopeGain*zFlow;
end

QaK = slopeGain*(vals.phi*dFlow.');
QaC = dampingGain*(vals.phi*vals.phi.');
QaF = staticPressure*vals.phi;

Ka = -QaK;
Ca = -QaC;
Fcurv = QaF;
end

function C = structuralDampingMatrix(M, K, structural)
%STRUCTURALDAMPINGMATRIX Rayleigh 阻尼矩阵。
zeta = structural.zeta;
if zeta <= 0 || lower(string(structural.damping)) == "none"
    C = zeros(size(M));
    return;
end

omega = naturalFrequencies(M, K);
if isempty(omega)
    C = zeros(size(M));
    return;
end

if numel(omega) == 1
    alpha = 0.0;
    beta = 2.0 * zeta / omega(1);
else
    w1 = omega(1);
    w2 = omega(min(3, numel(omega)));
    coeff = [1.0 / (2.0 * w1), w1 / 2.0; ...
             1.0 / (2.0 * w2), w2 / 2.0] \ [zeta; zeta];
    alpha = coeff(1);
    beta = coeff(2);
end

C = alpha * M + beta * K;
C = 0.5 * (C + C.');
end

function omega = naturalFrequencies(M, K)
%NATURALFREQUENCIES 线性保守系统固有圆频率。
try
    lam = eig(0.5 * (K + K.'), 0.5 * (M + M.'));
catch
    omega = [];
    return;
end
lam = real(lam);
lam = lam(isfinite(lam) & lam > 0);
omega = sqrt(sort(lam));
end

function tf = shouldPrecomputeNonlinearTensors(cfg, ndof)
%SHOULDPRECOMPUTENONLINEARTENSORS 完整三参数张量预积分的内存开关。
tf = true;
if isfield(cfg, "nonlinear")
    if isfield(cfg.nonlinear, "precomputeTensors") && ~cfg.nonlinear.precomputeTensors
        tf = false;
    end
    maxDofs = 45;
    if isfield(cfg.nonlinear, "maxTensorDofs") && ~isempty(cfg.nonlinear.maxTensorDofs)
        maxDofs = cfg.nonlinear.maxTensorDofs;
    elseif isfield(cfg.nonlinear, "maxTensorModes") && ~isempty(cfg.nonlinear.maxTensorModes)
        maxDofs = 3 * cfg.nonlinear.maxTensorModes;
    end
    if ndof > maxDofs
        tf = false;
    end
end
end
