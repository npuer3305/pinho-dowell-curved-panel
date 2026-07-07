function fint = internalForceQuadrature(model, q)
%INTERNALFORCEQUADRATURE ShellPy 对标的逐积分点非线性内力。
% 非线性膜应变采用完整三参数 Green-Lagrange 二次项：
% gamma_nl_ab = 1/2 g^{pi} u_{i|a} u_{p|b}。
q = q(:);
fint = zeros(model.ndof, 1);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    abd = qp.abd;

    dcu = totalCovariantGradient(qp.kin.dcuModes, q);
    [enl, Gnl] = nonlinearMembraneStrainAndGradient(qp.kin.dcuModes, dcu, qp.geom.gConExt);

    eps0 = qp.Bm * q + enl;
    rho = qp.Bk * q;

    N = abd.A * eps0 + abd.B * rho;
    Mb = abd.B.' * eps0 + abd.D * rho;
    Bt = qp.Bm + Gnl;

    fint = fint + qp.weight * (Bt.' * N + qp.Bk.' * Mb);
end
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
