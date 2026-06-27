function fnl = nonlinearForce(model, q)
%NONLINEARFORCE Nonlinear remainder f_int(q) - Ks*q.

fnl = internalForce(model, q) - model.Ks * q(:);
end
