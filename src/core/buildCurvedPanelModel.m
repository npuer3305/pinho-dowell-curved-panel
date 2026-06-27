function model = buildCurvedPanelModel(cfg)
%BUILDCURVEDPANELMODEL Assemble the reduced Pinho-Dowell curved panel model.

basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain);
dofs = dofMap(basis.count);
ndof = numel(dofs.all);
abd = makeABD(cfg.material);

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

        [Bm, Bk] = strainMatricesAt(vals, geom, dofs, ndof);
        massShape = displacementShapeMatrix(vals, dofs, ndof);

        qp(iq).xi = [xi1; xi2];
        qp(iq).weight = weight;
        qp(iq).geom = geom;
        qp(iq).vals = vals;
        qp(iq).Bm = Bm;
        qp(iq).Bk = Bk;

        rhoh = cfg.material.rho * cfg.material.h;
        M = M + weight * rhoh * (massShape.' * massShape);

        Ks = Ks + weight * ( ...
            Bm.' * abd.A * Bm + Bm.' * abd.B * Bk + ...
            Bk.' * abd.B.' * Bm + Bk.' * abd.D * Bk);

        if cfg.aero.enabled
            [dFlow, zFlow] = flowDerivatives(vals, geom, cfg.aero.flowAngle);
            [kaLocal, caLocal, fLocal] = aeroTermsAt(vals, dFlow, zFlow, cfg.aero);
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
end

function qp = emptyQuadraturePoint()
qp = struct("xi", [], "weight", [], "geom", [], "vals", [], "Bm", [], "Bk", []);
end

function S = displacementShapeMatrix(vals, dofs, ndof)
S = zeros(3, ndof);
S(1, dofs.u) = vals.phi.';
S(2, dofs.v) = vals.phi.';
S(3, dofs.w) = vals.phi.';
end

function [dFlow, zFlow] = flowDerivatives(vals, geom, flowAngle)
c = cos(flowAngle);
s = sin(flowAngle);
dFlow = c * vals.d1 + s * vals.d2;
zFlow = c * geom.R1(3) + s * geom.R2(3);
end

function [Ka, Ca, Fcurv] = aeroTermsAt(vals, dFlow, zFlow, aero)
if ~isfield(aero, "dynamicPressure") || isempty(aero.dynamicPressure)
    qInf = 0.5 * aero.rhoInf * aero.UInf^2;
else
    qInf = aero.dynamicPressure;
end

beta = sqrt(aero.Mach^2 - 1.0);
slopeGain = aero.pressureSign * 2.0 * qInf / beta;
if isfield(aero, "includeDamping") && aero.includeDamping
    pistonFactor = (aero.Mach^2 - 2.0) / (aero.Mach^2 - 1.0);
    dampingGain = slopeGain * pistonFactor / aero.UInf;
else
    dampingGain = 0.0;
end

QaK = slopeGain * (vals.phi * dFlow.');
QaC = dampingGain * (vals.phi * vals.phi.');
QaF = slopeGain * vals.phi * zFlow;

Ka = -QaK;
Ca = -QaC;
Fcurv = QaF;
end

function C = structuralDampingMatrix(M, K, structural)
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
    coeff = [1.0 / (2.0 * w1), w1 / 2.0; 1.0 / (2.0 * w2), w2 / 2.0] \ [zeta; zeta];
    alpha = coeff(1);
    beta = coeff(2);
end

C = alpha * M + beta * K;
C = 0.5 * (C + C.');
end

function omega = naturalFrequencies(M, K)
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
