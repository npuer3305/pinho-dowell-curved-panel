function Kt = internalTangent(model, q)
%INTERNALTANGENT Consistent tangent of the nonlinear structural internal force.
% The implementation differentiates the same Sanders-Koiter strain energy
% used by internalForceQuadrature, including the membrane geometric stiffness.

q = q(:);
if numel(q) ~= model.ndof
    error("internalTangent:qSize", "q must contain model.ndof entries.");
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

    % Vectorized geometric stiffness.  With
    % Ntensor=[N11 N12;N12 N22], the Hessian contraction is
    % Kij=sum_ab N_ab * (d_i,alpha' g^ d_j,beta).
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

% The structural tangent is an energy Hessian. Remove round-off asymmetry.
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
        "Unknown nonlinear kinematics '%s'.", kinematics);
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
%TANGENTFROMPRECOMPUTEDTENSORS Exact derivative of the polynomial force.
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
%NONLINEARSTRAINANDGRADIENT Green-Lagrange membrane term and first derivative.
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
