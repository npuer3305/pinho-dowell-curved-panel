function A = linearStateMatrix(model)
%LINEARSTATEMATRIX Linearized first-order system matrix about q = 0.
% 将二阶线性化方程写成一阶状态矩阵，用于特征值稳定性分析。

n = model.ndof;
Z = zeros(n, n);
I = eye(n);
% 线性化总刚度和总阻尼包含结构项与气动项。
K = model.Ks + model.Ka;
C = model.Cs + model.Ca;
A = [Z, I; -(model.M \ K), -(model.M \ C)];
end
