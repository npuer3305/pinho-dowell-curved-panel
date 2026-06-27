function fint = internalForce(model, q)
%INTERNALFORCE Structural internal force including von Karman terms.
% 由当前广义坐标 q 计算结构内力 f_int(q)，包含线性和 von Karman 非线性。

q = q(:);
fint = zeros(model.ndof, 1);
dofs = model.dofs;
abd = model.abd;

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    vals = qp.vals;

    % 横向位移梯度 w_,1 和 w_,2，是 von Karman 非线性应变的来源。
    w1 = vals.d1.' * q(dofs.w);
    w2 = vals.d2.' * q(dofs.w);

    % 非线性膜应变：[1/2 w1^2; 1/2 w2^2; w1*w2]。
    enl = [0.5 * w1^2; 0.5 * w2^2; w1 * w2];
    % Gnl 是非线性膜应变对广义坐标的导数，用于虚功。
    Gnl = zeros(3, model.ndof);
    Gnl(1, dofs.w) = w1 * vals.d1.';
    Gnl(2, dofs.w) = w2 * vals.d2.';
    Gnl(3, dofs.w) = w2 * vals.d1.' + w1 * vals.d2.';

    % 总膜应变和弯曲曲率。
    eps0 = qp.Bm * q + enl;
    kap = qp.Bk * q;

    % ABD 本构：膜力 N 和弯矩 M。
    N = abd.A * eps0 + abd.B * kap;
    Mb = abd.B.' * eps0 + abd.D * kap;
    % 总膜应变变分矩阵 = 线性部分 + 非线性部分。
    Bt = qp.Bm + Gnl;

    fint = fint + qp.weight * (Bt.' * N + qp.Bk.' * Mb);
end
end
