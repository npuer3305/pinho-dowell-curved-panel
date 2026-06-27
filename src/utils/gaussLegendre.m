function [x, w] = gaussLegendre(n, xmin, xmax)
%GAUSSLEGENDRE n-point Gauss-Legendre rule mapped to [xmin, xmax].
% 返回积分点 x 和权重 w，用于参数域面积积分。

if n < 1 || fix(n) ~= n
    error("gaussLegendre:n", "n must be a positive integer.");
end

% 单点积分的特殊情况，避免后面特征值法产生空矩阵。
if n == 1
    x = 0.5 * (xmin + xmax);
    w = xmax - xmin;
    return;
end

k = (1:n-1).';
beta = k ./ sqrt(4.0 * k.^2 - 1.0);
J = diag(beta, 1) + diag(beta, -1);
% Golub-Welsch 方法：Jacobi 矩阵特征值为标准区间积分点。
[V, D] = eig(J);
[x0, idx] = sort(diag(D));
V = V(:, idx);
w0 = 2.0 * (V(1, :).').^2;

% 将 [-1,1] 上的积分规则映射到 [xmin,xmax]。
x = 0.5 * ((xmax - xmin) * x0 + xmin + xmax);
w = 0.5 * (xmax - xmin) * w0;
end
