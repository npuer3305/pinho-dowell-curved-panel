function model = buildCurvedPanelModel(cfg)
%BUILDCURVEDPANELMODEL Assemble the reduced Pinho-Dowell curved panel model.
% 根据配置 cfg 组装最终降阶模型：
% M qdd + (Cs+Ca) qd + (Ks+Ka) q + f_nl(q) = Fcurv + Qp + QT。

% Ritz 基、自由度映射和 ABD 本构。
basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain);
dofs = dofMap(basis.count);
ndof = numel(dofs.all);
abd = makeABD(cfg.material);

% 参数域 Gauss 积分点。实际面积权重还需乘 Pinho 几何的 sqrt(a)。
[xq, wx] = gaussLegendre(cfg.quad.nx, 0.0, cfg.domain.a);
[yq, wy] = gaussLegendre(cfg.quad.ny, 0.0, cfg.domain.b);

% 预分配广义质量、结构刚度、气动刚度/阻尼和外载荷向量。
M = zeros(ndof, ndof);
Ks = zeros(ndof, ndof);
Ka = zeros(ndof, ndof);
Ca = zeros(ndof, ndof);
Fcurv = zeros(ndof, 1);
Qp = zeros(ndof, 1);
QT = zeros(ndof, 1);

qp = repmat(emptyQuadraturePoint(), cfg.quad.nx * cfg.quad.ny, 1);
iq = 0;

% 对参数域每个积分点执行：几何 -> 基函数 -> 应变矩阵 -> 能量/虚功积分。
for ix = 1:cfg.quad.nx
    for iy = 1:cfg.quad.ny
        iq = iq + 1;
        xi1 = xq(ix);
        xi2 = yq(iy);
        % Pinho 几何量：a_{alpha beta}、b_{alpha beta}、Gamma、sqrt(a)。
        geom = pinhoGeometryAt(cfg.surface, xi1, xi2, cfg.domain);
        vals = evalSineBasis(basis, xi1, xi2);
        weight = wx(ix) * wy(iy) * geom.sqrtA;

        % Bm 是线性膜应变矩阵，Bk 是弯曲曲率矩阵。
        [Bm, Bk] = strainMatricesAt(vals, geom, dofs, ndof);
        massShape = displacementShapeMatrix(vals, dofs, ndof);

        % 保存积分点数据，非线性内力会在时域积分中反复调用。
        qp(iq).xi = [xi1; xi2];
        qp(iq).weight = weight;
        qp(iq).geom = geom;
        qp(iq).vals = vals;
        qp(iq).Bm = Bm;
        qp(iq).Bk = Bk;

        % 质量矩阵：三个位移分量都按 rho*h 参与动能。
        rhoh = cfg.material.rho * cfg.material.h;
        M = M + weight * rhoh * (massShape.' * massShape);

        % 结构线性刚度：由 ABD 势能二次项积分得到。
        Ks = Ks + weight * ( ...
            Bm.' * abd.A * Bm + Bm.' * abd.B * Bk + ...
            Bk.' * abd.B.' * Bm + Bk.' * abd.D * Bk);

        if cfg.aero.enabled
            % Dowell 气动只作用于横向位移 w，自由度块为 dofs.w。
            [dFlow, zFlow] = flowDerivatives(vals, geom, cfg.aero.flowAngle);
            [kaLocal, caLocal, fLocal] = aeroTermsAt(vals, dFlow, zFlow, cfg.aero);
            Ka(dofs.w, dofs.w) = Ka(dofs.w, dofs.w) + weight * kaLocal;
            Ca(dofs.w, dofs.w) = Ca(dofs.w, dofs.w) + weight * caLocal;
            Fcurv(dofs.w) = Fcurv(dofs.w) + weight * fLocal;
        end

        if isfield(cfg.loads, "pressure") && cfg.loads.pressure ~= 0
            % 均布横向压力的虚功：int p * delta w dOmega。
            Qp(dofs.w) = Qp(dofs.w) + weight * cfg.loads.pressure * vals.phi;
        end

        if isfield(cfg.loads, "thermalResultants") && any(cfg.loads.thermalResultants ~= 0)
            % 等效热膜力通过 Bm' * NT 转化为广义热载荷。
            NT = cfg.loads.thermalResultants(:);
            if numel(NT) ~= 3
                error("buildCurvedPanelModel:thermal", "thermalResultants must have 3 entries.");
            end
            QT = QT + weight * (Bm.' * NT);
        end
    end
end

% 数值积分和有限差分会带来极小非对称项，这里显式对称化保守矩阵。
Ks = 0.5 * (Ks + Ks.');
M = 0.5 * (M + M.');

% 结构阻尼矩阵，目前使用 Rayleigh 形式。
Cs = structuralDampingMatrix(M, Ks, cfg.structural);

% 将所有矩阵、载荷和积分点缓存打包进 model，供响应和后处理使用。
model.cfg = cfg;
model.basis = basis;
model.dofs = dofs;
model.ndof = ndof;
model.nMode = basis.count;
model.abd = abd;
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

if shouldPrecomputeNonlinearTensors(cfg, basis.count)
    model.nl = precomputeNonlinearTensors(model);
else
    model.nl.enabled = false;
    model.nl.reason = "disabled-or-too-many-modes";
end
end

function qp = emptyQuadraturePoint()
%EMPTYQUADRATUREPOINT 积分点缓存模板。
qp = struct("xi", [], "weight", [], "geom", [], "vals", [], "Bm", [], "Bk", []);
end

function S = displacementShapeMatrix(vals, dofs, ndof)
%DISPLACEMENTSHAPEMATRIX 位移插值矩阵，用于质量矩阵积分。
S = zeros(3, ndof);
S(1, dofs.u) = vals.phi.';
S(2, dofs.v) = vals.phi.';
S(3, dofs.w) = vals.phi.';
end

function [dFlow, zFlow] = flowDerivatives(vals, geom, flowAngle)
%FLOWDERIVATIVES 计算沿来流方向的基函数导数和初始曲面斜率。
c = cos(flowAngle);
s = sin(flowAngle);
dFlow = c * vals.d1 + s * vals.d2;
% zFlow = partial z0 / partial s，是 Dowell 曲板中的静气动载荷来源。
zFlow = c * geom.R1(3) + s * geom.R2(3);
end

function [Ka, Ca, Fcurv] = aeroTermsAt(vals, dFlow, zFlow, aero)
%AEROTERMSAT 单个积分点的一阶活塞气动矩阵和曲率静载。
if ~isfield(aero, "dynamicPressure") || isempty(aero.dynamicPressure)
    % 未指定动压时由来流密度和速度计算。
    qInf = 0.5 * aero.rhoInf * aero.UInf^2;
else
    qInf = aero.dynamicPressure;
end

beta = sqrt(aero.Mach^2 - 1.0);
% slopeGain 对应 2*q_inf/sqrt(M^2-1)，pressureSign 处理方向约定。
slopeGain = aero.pressureSign * 2.0 * qInf / beta;
if isfield(aero, "includeDamping") && aero.includeDamping
    % 一阶活塞气动阻尼系数，来自 Dowell 准定常气动力的速度项。
    pistonFactor = (aero.Mach^2 - 2.0) / (aero.Mach^2 - 1.0);
    dampingGain = slopeGain * pistonFactor / aero.UInf;
else
    dampingGain = 0.0;
end

% Qa = QaK*q + QaC*qd + QaF；组装时移到方程左端，因此 Ka=-QaK、Ca=-QaC。
QaK = slopeGain * (vals.phi * dFlow.');
QaC = dampingGain * (vals.phi * vals.phi.');
QaF = slopeGain * vals.phi * zFlow;

Ka = -QaK;
Ca = -QaC;
Fcurv = QaF;
end

function C = structuralDampingMatrix(M, K, structural)
%STRUCTURALDAMPINGMATRIX 通过目标阻尼比构造 Rayleigh 阻尼矩阵。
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
    % 只有一个正频率时只保留刚度比例阻尼项。
    alpha = 0.0;
    beta = 2.0 * zeta / omega(1);
else
    % 用第 1 个和第 3 个正频率拟合同一阻尼比，避免只贴合最低频。
    w1 = omega(1);
    w2 = omega(min(3, numel(omega)));
    coeff = [1.0 / (2.0 * w1), w1 / 2.0; 1.0 / (2.0 * w2), w2 / 2.0] \ [zeta; zeta];
    alpha = coeff(1);
    beta = coeff(2);
end

C = alpha * M + beta * K;
C = 0.5 * (C + C.');
end

function omega = naturalFrequencies(M, K)
%NATURALFREQUENCIES 求线性保守系统的正固有圆频率。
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

function tf = shouldPrecomputeNonlinearTensors(cfg, nMode)
%SHOULDPRECOMPUTENONLINEARTENSORS 判断是否启用非线性张量预计算。
tf = true;
if isfield(cfg, "nonlinear")
    if isfield(cfg.nonlinear, "precomputeTensors") && ~cfg.nonlinear.precomputeTensors
        tf = false;
    end
    if isfield(cfg.nonlinear, "maxTensorModes") && nMode > cfg.nonlinear.maxTensorModes
        tf = false;
    end
end
end
