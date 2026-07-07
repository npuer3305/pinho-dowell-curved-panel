function nl = precomputeNonlinearTensors(model)
%PRECOMPUTENONLINEARTENSORS 预积分完整三参数 Green-Lagrange 非线性内力张量。
% 对标 ShellPy 的思路：积分点上的几何、基函数和本构先固定，响应时只做
% 张量收缩：
%   f_int(q)=Ks*q + T2*(q,q) + T3*(q,q,q)。

ndof = model.ndof;
T2 = zeros(ndof, ndof, ndof);
T3 = zeros(ndof, ndof, ndof, ndof);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    abd = qp.abd;
    weight = qp.weight;
    dcuModes = qp.kin.dcuModes;
    gConExt = qp.geom.gConExt;

    nLinear = abd.A * qp.Bm + abd.B * qp.Bk;
    lEnl = qp.Bm.' * abd.A + qp.Bk.' * abd.B.';

    E2 = zeros(3, ndof, ndof);
    D1 = zeros(3, ndof, ndof);

    for a = 1:ndof
        da = dcuModes(:, :, a);
        for b = 1:ndof
            db = dcuModes(:, :, b);
            E2(:, a, b) = quadraticStrainCoeff(da, db, gConExt);
            D1(:, a, b) = nonlinearGradientCoeff(da, db, gConExt);
        end
    end

    for a = 1:ndof
        for b = 1:ndof
            eab = E2(:, a, b);
            T2(:, a, b) = T2(:, a, b) + weight * (lEnl * eab);
        end
    end

    for j = 1:ndof
        for a = 1:ndof
            dja = D1(:, j, a);
            for b = 1:ndof
                T2(j, a, b) = T2(j, a, b) + weight * (dja.' * nLinear(:, b));
            end
        end
    end

    AE2 = zeros(3, ndof, ndof);
    for b = 1:ndof
        for c = 1:ndof
            AE2(:, b, c) = abd.A * E2(:, b, c);
        end
    end

    for j = 1:ndof
        for a = 1:ndof
            dja = D1(:, j, a);
            for b = 1:ndof
                for c = 1:ndof
                    T3(j, a, b, c) = T3(j, a, b, c) + weight * (dja.' * AE2(:, b, c));
                end
            end
        end
    end
end

nl.enabled = true;
nl.kind = "shellpy-green-lagrange-three-parameter-tensors";
nl.T2 = T2;
nl.T3 = T3;
nl.ndof = ndof;
end

function e = quadraticStrainCoeff(da, db, gConExt)
%QUADRATICSTRAINCOEFF 1/2 g^{pi} da_i,a db_p,b 的 Voigt 系数。
tensor = zeros(2, 2);
for alpha = 1:2
    for beta = 1:2
        value = 0.0;
        for p = 1:3
            for i = 1:3
                value = value + 0.5 * gConExt(p, i) * da(i, alpha) * db(p, beta);
            end
        end
        tensor(alpha, beta) = value;
    end
end
e = tensor2Voigt2D(tensor);
end

function d = nonlinearGradientCoeff(dv, da, gConExt)
%NONLINEARGRADIENTCOEFF delta gamma_nl 对虚位移 dv 和当前项 da 的线性系数。
tensor = zeros(2, 2);
for alpha = 1:2
    for beta = 1:2
        value = 0.0;
        for p = 1:3
            for i = 1:3
                value = value + 0.5 * gConExt(p, i) * ( ...
                    dv(i, alpha) * da(p, beta) + da(i, alpha) * dv(p, beta));
            end
        end
        tensor(alpha, beta) = value;
    end
end
d = tensor2Voigt2D(tensor);
end

function v = tensor2Voigt2D(t)
%TENSOR2VOIGT2D 工程剪应变记号 [11;22;12+21]。
v = [t(1, 1); t(2, 2); t(1, 2) + t(2, 1)];
end
