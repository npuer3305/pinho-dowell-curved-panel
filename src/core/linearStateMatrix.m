function A = linearStateMatrix(model)
%LINEARSTATEMATRIX Linearized first-order system matrix about q = 0.
% 将二阶线性化方程写成一阶状态矩阵，用于特征值稳定性分析。
[A, ~, ~] = linearStateMatrixAt(model, zeros(model.ndof, 1));
end
