function dydt = responseRHS(t, y, model, forceFun)
%RESPONSERHS First-order state-space form for time integration.

if nargin < 4
    forceFun = [];
end

n = model.ndof;
q = y(1:n);
qd = y(n+1:2*n);

fext = model.Fstatic;
if ~isempty(forceFun)
    fext = fext + forceFun(t, q, qd, model);
end

fint = internalForce(model, q);
qdd = model.M \ (fext - (model.Cs + model.Ca) * qd - model.Ka * q - fint);

dydt = [qd; qdd];
end
