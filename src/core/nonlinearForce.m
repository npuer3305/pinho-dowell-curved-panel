function fnl = nonlinearForce(model, q)
%NONLINEARFORCE Nonlinear remainder f_int(q) - Ks*q.
% 该函数常用于诊断非线性贡献或写论文中的 f_nl(q) 项。

fnl = internalForce(model, q) - model.Ks * q(:);
end
