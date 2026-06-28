function fint = internalForceQuadrature(model, q)
%INTERNALFORCEQUADRATURE Original Gauss-point evaluation of nonlinear force.
% 未加速的参考实现，用于验证张量预计算结果。

q = q(:);
fint = zeros(model.ndof, 1);
dofs = model.dofs;
abd = model.abd;

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    vals = qp.vals;

    w1 = vals.d1.' * q(dofs.w);
    w2 = vals.d2.' * q(dofs.w);

    enl = [0.5 * w1^2; 0.5 * w2^2; w1 * w2];
    Gnl = zeros(3, model.ndof);
    Gnl(1, dofs.w) = w1 * vals.d1.';
    Gnl(2, dofs.w) = w2 * vals.d2.';
    Gnl(3, dofs.w) = w2 * vals.d1.' + w1 * vals.d2.';

    eps0 = qp.Bm * q + enl;
    kap = qp.Bk * q;

    N = abd.A * eps0 + abd.B * kap;
    Mb = abd.B.' * eps0 + abd.D * kap;
    Bt = qp.Bm + Gnl;

    fint = fint + qp.weight * (Bt.' * N + qp.Bk.' * Mb);
end
end
