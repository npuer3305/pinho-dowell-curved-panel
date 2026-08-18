function A = linearStateMatrix(model)
%LINEARSTATEMATRIX 关于 q = 0 的线性化一阶系统矩阵。
% 将二阶线性化方程写成一阶状态矩阵，用于特征值稳定性分析。
[A, ~, ~] = linearStateMatrixAt(model, zeros(model.ndof, 1));
end
