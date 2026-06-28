function nl = precomputeNonlinearTensors(model)
%PRECOMPUTENONLINEARTENSORS Pre-integrate von Karman nonlinear force tensors.
% 将积分点循环提前压缩为
%   f_int(q) = Ks*q + Tww*(w,w) + Twq*(w,q) + Twww*(w,w,w)
% 其中 w 为横向位移 Ritz 系数。

nMode = model.nMode;
ndof = model.ndof;
dofs = model.dofs;
abd = model.abd;

Tww = zeros(ndof, nMode, nMode);
Twq = zeros(nMode, nMode, ndof);
Twww = zeros(nMode, nMode, nMode, nMode);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    vals = qp.vals;
    d1 = vals.d1(:);
    d2 = vals.d2(:);
    weight = qp.weight;

    nLinear = abd.A * qp.Bm + abd.B * qp.Bk;
    lEnl = qp.Bm.' * abd.A + qp.Bk.' * abd.B.';

    for b = 1:nMode
        for c = 1:nMode
            ebc = nonlinearStrainCoeff(d1, d2, b, c);
            Tww(:, b, c) = Tww(:, b, c) + weight * (lEnl * ebc);

            nNlin = abd.A * ebc;
            for a = 1:nMode
                Twww(:, a, b, c) = Twww(:, a, b, c) ...
                    + weight * nonlinearVirtualWork(d1, d2, a, nNlin);
            end
        end
    end

    for a = 1:nMode
        for j = 1:ndof
            Twq(:, a, j) = Twq(:, a, j) ...
                + weight * nonlinearVirtualWork(d1, d2, a, nLinear(:, j));
        end
    end
end

nl.enabled = true;
nl.kind = "preintegrated-von-karman-tensors";
nl.Tww = Tww;
nl.Twq = Twq;
nl.Twww = Twww;
nl.nMode = nMode;
nl.ndof = ndof;
nl.wDofs = dofs.w;
end

function ebc = nonlinearStrainCoeff(d1, d2, b, c)
%NONLINEARSTRAINCOEFF e_nl 中 w_b*w_c 的系数。
ebc = [ ...
    0.5 * d1(b) * d1(c); ...
    0.5 * d2(b) * d2(c); ...
    d1(b) * d2(c)];
end

function fw = nonlinearVirtualWork(d1, d2, a, nColumn)
%NONLINEARVIRTUALWORK G_nl(w_a)' * N 的横向力系数。
fw = d1 * (d1(a) * nColumn(1) + d2(a) * nColumn(3)) ...
   + d2 * (d2(a) * nColumn(2) + d1(a) * nColumn(3));
end
