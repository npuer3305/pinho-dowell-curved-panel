function fint = internalForce(model, q)
%INTERNALFORCE Structural internal force including von Karman terms.
% 优先使用预积分张量；若未启用，则退回原 Gauss 点循环。

q = q(:);

if isfield(model, "nl") && isfield(model.nl, "enabled") && model.nl.enabled
    fint = internalForcePrecomputed(model, q);
else
    fint = internalForceQuadrature(model, q);
end
end

function fint = internalForcePrecomputed(model, q)
%INTERNALFORCEPRECOMPUTED Tensor contraction form of nonlinear force.
nl = model.nl;
qw = q(nl.wDofs);

ww = kron(qw, qw);
wq = kron(q, qw);
www = kron(qw, ww);

fint = model.Ks * q;
fint = fint + reshape(nl.Tww, nl.ndof, []) * ww;
fint(nl.wDofs) = fint(nl.wDofs) + reshape(nl.Twq, nl.nMode, []) * wq;
fint(nl.wDofs) = fint(nl.wDofs) + reshape(nl.Twww, nl.nMode, []) * www;
end
