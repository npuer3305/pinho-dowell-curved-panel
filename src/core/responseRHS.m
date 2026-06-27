function dydt = responseRHS(t, y, model, forceFun)
%RESPONSERHS First-order state-space form for time integration.
% ODE 右端：y=[q; qd]，返回 [qd; qdd]。

if nargin < 4
    forceFun = [];
end

n = model.ndof;
q = y(1:n);
qd = y(n+1:2*n);

% Fstatic 包含固有曲率静气动载荷、静压和热载荷。
fext = model.Fstatic;
if ~isempty(forceFun)
    % forceFun 可添加随时间变化的外载，例如脉冲、扫频或随机载荷。
    fext = fext + forceFun(t, q, qd, model);
end

% 内力使用完整非线性形式；左端另显式保留气动刚度/阻尼。
fint = internalForce(model, q);
qdd = model.M \ (fext - (model.Cs + model.Ca) * qd - model.Ka * q - fint);

dydt = [qd; qdd];
end
