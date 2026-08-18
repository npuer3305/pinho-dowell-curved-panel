function fint = internalForceQuadrature(model, q)
%INTERNALFORCEQUADRATURE ShellPy 对标的逐积分点非线性内力。
% Nonlinear membrane kinematics are selected by
% cfg.nonlinear.kinematics:
%   fullGreenLagrange     - all three displacement-gradient components;
%   marguerreVonKarman    - transverse-slope products only (Azzouz).
q = q(:);
fint = zeros(model.ndof, 1);
kinematics = nonlinearKinematics(model);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    abd = qp.abd;

    if kinematics == "marguerrevonkarman"
        slope = qp.vkSlopeModes * q;
        [enl, Gnl] = vonKarmanStrainAndGradient( ...
            qp.vkSlopeModes, slope, model.ndof);
    else
        dcu = totalCovariantGradient(qp.kin.dcuModes, q);
        [enl, Gnl] = nonlinearMembraneStrainAndGradient( ...
            qp.kin.dcuModes, dcu, qp.geom.gConExt);
    end

    eps0 = qp.Bm * q + enl;
    rho = qp.Bk * q;

    N = abd.A * eps0 + abd.B * rho;
    Mb = abd.B.' * eps0 + abd.D * rho;
    Bt = qp.Bm + Gnl;

    fint = fint + qp.weight * (Bt.' * N + qp.Bk.' * Mb);
end
end

function kinematics = nonlinearKinematics(model)
kinematics = "fullgreenlagrange";
if isfield(model.cfg, "nonlinear") ...
        && isfield(model.cfg.nonlinear, "kinematics") ...
        && ~isempty(model.cfg.nonlinear.kinematics)
    kinematics = lower(string(model.cfg.nonlinear.kinematics));
end
if ~ismember(kinematics, ["fullgreenlagrange", "marguerrevonkarman"])
    error("internalForceQuadrature:kinematics", ...
        "Unknown nonlinear kinematics '%s'.", kinematics);
end
end

function [enl, Gnl] = vonKarmanStrainAndGradient(slopeModes, slope, ndof)
%VONKARMANSTRAINANDGRADIENT 1/2 grad(w) tensor grad(w).
wx = slope(1);
wy = slope(2);
enl = [0.5*wx^2; 0.5*wy^2; wx*wy];
Gnl = zeros(3, ndof);
Gnl(1, :) = wx * slopeModes(1, :);
Gnl(2, :) = wy * slopeModes(2, :);
Gnl(3, :) = wy * slopeModes(1, :) + wx * slopeModes(2, :);
end

function dcu = totalCovariantGradient(dcuModes, q)
%TOTALCOVARIANTGRADIENT 叠加 q_j 对应的 u_{i|alpha}。
dcu = zeros(3, 2);
for j = 1:numel(q)
    dcu = dcu + dcuModes(:, :, j) * q(j);
end
end

function [enl, Gnl] = nonlinearMembraneStrainAndGradient(dcuModes, dcu, gConExt)
%NONLINEARMEMBRANESTRAINANDGRADIENT 二次膜应变及其对 q 的导数。
ndof = size(dcuModes, 3);
eTensor = zeros(2, 2);
GnlTensor = zeros(2, 2, ndof);

for alpha = 1:2
    for beta = 1:2
        value = 0.0;
        for p = 1:3
            for i = 1:3
                value = value + 0.5 * gConExt(p, i) * dcu(i, alpha) * dcu(p, beta);
            end
        end
        eTensor(alpha, beta) = value;

        for j = 1:ndof
            d = dcuModes(:, :, j);
            dValue = 0.0;
            for p = 1:3
                for i = 1:3
                    dValue = dValue + 0.5 * gConExt(p, i) * ( ...
                        d(i, alpha) * dcu(p, beta) + dcu(i, alpha) * d(p, beta));
                end
            end
            GnlTensor(alpha, beta, j) = dValue;
        end
    end
end

enl = tensor2Voigt2D(eTensor);
Gnl = zeros(3, ndof);
for j = 1:ndof
    Gnl(:, j) = tensor2Voigt2D(GnlTensor(:, :, j));
end
end

function v = tensor2Voigt2D(t)
%TENSOR2VOIGT2D 工程剪应变记号 [11;22;12+21]。
v = [t(1, 1); t(2, 2); t(1, 2) + t(2, 1)];
end
