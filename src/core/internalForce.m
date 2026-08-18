function fint = internalForce(model, q)
%INTERNALFORCE Structural internal force including Green-Lagrange terms.
% 优先使用 ShellPy 对标的预积分张量；若自由度过多或用户关闭预计算，则回退
% 到逐 Gauss 点积分。
q = q(:);

if isfield(model, "formulation") ...
        && string(model.formulation) == "azzouz-fsdt-ritz"
    fint = internalForceFSDT(model, q);
    return;
end

if isfield(model, "nl") && isfield(model.nl, "enabled") && model.nl.enabled
    fint = internalForcePrecomputed(model, q);
else
    fint = internalForceQuadrature(model, q);
end
end

function fint = internalForcePrecomputed(model, q)
%INTERNALFORCEPRECOMPUTED f=Ks*q+T2*(q,q)+T3*(q,q,q)。
nl = model.nl;
ndof = nl.ndof;

Q2 = q * q.';
Q3 = reshape(q, ndof, 1, 1) ...
   .* reshape(q, 1, ndof, 1) ...
   .* reshape(q, 1, 1, ndof);

fint = model.Ks * q;
fint = fint + reshape(nl.T2, ndof, []) * Q2(:);
fint = fint + reshape(nl.T3, ndof, []) * Q3(:);
end
