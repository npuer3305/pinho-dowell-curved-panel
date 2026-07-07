function dispOut = evaluateDisplacementAt(model, xi1, xi2, q)
%EVALUATEDISPLACEMENTAT Reconstruct [u1; u2; w] at one point.
% 将 Ritz 广义坐标恢复为指定参数点的物理位移。

vals = evalSineBasis(model.basis, xi1, xi2);
dofs = model.dofs;

if size(q, 1) ~= model.ndof && size(q, 2) == model.ndof
    % 允许输入每行一个时刻的 q，内部统一转成 ndof x nt。
    q = q.';
end

u = vals.u.phi(:).' * q(dofs.u, :);
v = vals.v.phi(:).' * q(dofs.v, :);
w = vals.w.phi(:).' * q(dofs.w, :);
dispOut = [u; v; w];
end
