function Kt = internalTangent(model, q)
%INTERNALTANGENT 非线性结构内力的一致切线。
% 该实现区分了相同的 Sanders-Koiter 应变能
% internalForceQuadrature使用，包括膜的几何刚度。

q = q(:);
if numel(q) ~= model.ndof
    error("internalTangent:qSize", "q 必须包含 model.ndof 条目。");
end

if isfield(model, "formulation") ...
        && string(model.formulation) == "azzouz-fsdt-ritz"
    Kt = internalTangentFSDT(model, q);
    return;
end

if isfield(model, "nl") && isfield(model.nl, "enabled") && model.nl.enabled
    Kt = tangentFromPrecomputedTensors(model, q);
    Kt = 0.5 * (Kt + Kt.');
    return;
end

ndof = model.ndof;
Kt = zeros(ndof, ndof);
kinematics = nonlinearKinematics(model);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    abd = qp.abd;
    gCon = qp.geom.gConExt;
    dcuModes = qp.kin.dcuModes;

    if kinematics == "marguerrevonkarman"
        slope = qp.vkSlopeModes * q;
        [enl, Gnl] = vonKarmanStrainAndGradient( ...
            qp.vkSlopeModes, slope, ndof);
    else
        dcu = zeros(3, 2);
        for j = 1:ndof
            dcu = dcu + dcuModes(:, :, j) * q(j);
        end
        [enl, Gnl] = nonlinearStrainAndGradient(dcuModes, dcu, gCon);
    end

    eps0 = qp.Bm * q + enl;
    rho = qp.Bk * q;
    N = abd.A * eps0 + abd.B * rho;

    Bt = qp.Bm + Gnl;
    Kmaterial = Bt.' * abd.A * Bt ...
        + Bt.' * abd.B * qp.Bk ...
        + qp.Bk.' * abd.B.' * Bt ...
        + qp.Bk.' * abd.D * qp.Bk;

    % 矢量化几何刚度。  与
    % Ntensor=[N11 N12;N12 N22]，Hessian 收缩为
    % Kij=sum_ab N_ab * (d_i,alpha' g^ d_j,beta)。
    Ntensor = [N(1), N(3); N(3), N(2)];
    if kinematics == "marguerrevonkarman"
        S1 = qp.vkSlopeModes(1, :);
        S2 = qp.vkSlopeModes(2, :);
        Kgeometric = Ntensor(1, 1) * (S1.' * S1) ...
            + Ntensor(1, 2) * (S1.' * S2) ...
            + Ntensor(2, 1) * (S2.' * S1) ...
            + Ntensor(2, 2) * (S2.' * S2);
    else
        D1 = reshape(dcuModes(:, 1, :), 3, ndof);
        D2 = reshape(dcuModes(:, 2, :), 3, ndof);
        Kgeometric = Ntensor(1, 1) * (D1.' * gCon * D1) ...
            + Ntensor(1, 2) * (D1.' * gCon * D2) ...
            + Ntensor(2, 1) * (D2.' * gCon * D1) ...
            + Ntensor(2, 2) * (D2.' * gCon * D2);
    end

    Kt = Kt + qp.weight * (Kmaterial + Kgeometric);
end

% 结构切线是能量 Hessian 矩阵。消除舍入不对称性。
Kt = 0.5 * (Kt + Kt.');
end

function kinematics = nonlinearKinematics(model)
kinematics = "fullgreenlagrange";
if isfield(model.cfg, "nonlinear") ...
        && isfield(model.cfg.nonlinear, "kinematics") ...
        && ~isempty(model.cfg.nonlinear.kinematics)
    kinematics = lower(string(model.cfg.nonlinear.kinematics));
end
if ~ismember(kinematics, ["fullgreenlagrange", "marguerrevonkarman"])
    error("internalTangent:kinematics", ...
        "未知的非线性运动学“%s”。", kinematics);
end
end

function [enl, Gnl] = vonKarmanStrainAndGradient(slopeModes, slope, ndof)
wx = slope(1);
wy = slope(2);
enl = [0.5*wx^2; 0.5*wy^2; wx*wy];
Gnl = zeros(3, ndof);
Gnl(1, :) = wx * slopeModes(1, :);
Gnl(2, :) = wy * slopeModes(2, :);
Gnl(3, :) = wy * slopeModes(1, :) + wx * slopeModes(2, :);
end

function Kt = tangentFromPrecomputedTensors(model, q)
%TANGENTFROMPRECOMPUTEDTENSORS 多项式力的精确导数。
ndof = model.ndof;
T2 = model.nl.T2;
T3 = model.nl.T3;
Kt = model.Ks;

for j = 1:ndof
    for b = 1:ndof
        Kt(:, j) = Kt(:, j) ...
            + (T2(:, j, b) + T2(:, b, j)) * q(b);
    end
    for b = 1:ndof
        for c = 1:ndof
            Kt(:, j) = Kt(:, j) + ( ...
                T3(:, j, b, c) + T3(:, b, j, c) + T3(:, b, c, j)) ...
                * q(b) * q(c);
        end
    end
end
end

function [enl, Gnl] = nonlinearStrainAndGradient(dcuModes, dcu, gCon)
%NONLINEARSTRAINANDGRADIENT 格林-拉格朗日膜项和一阶导数。
ndof = size(dcuModes, 3);
eTensor = 0.5 * dcu.' * gCon * dcu;
enl = tensor2Voigt2D(eTensor);
Gnl = zeros(3, ndof);

for j = 1:ndof
    dj = dcuModes(:, :, j);
    derivative = 0.5 * (dj.' * gCon * dcu + dcu.' * gCon * dj);
    Gnl(:, j) = tensor2Voigt2D(derivative);
end
end

function v = tensor2Voigt2D(t)
v = [t(1, 1); t(2, 2); t(1, 2) + t(2, 1)];
end
