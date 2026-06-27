function A = linearStateMatrix(model)
%LINEARSTATEMATRIX Linearized first-order system matrix about q = 0.

n = model.ndof;
Z = zeros(n, n);
I = eye(n);
K = model.Ks + model.Ka;
C = model.Cs + model.Ca;
A = [Z, I; -(model.M \ K), -(model.M \ C)];
end
