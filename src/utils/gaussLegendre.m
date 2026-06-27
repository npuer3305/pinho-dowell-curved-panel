function [x, w] = gaussLegendre(n, xmin, xmax)
%GAUSSLEGENDRE n-point Gauss-Legendre rule mapped to [xmin, xmax].

if n < 1 || fix(n) ~= n
    error("gaussLegendre:n", "n must be a positive integer.");
end

if n == 1
    x = 0.5 * (xmin + xmax);
    w = xmax - xmin;
    return;
end

k = (1:n-1).';
beta = k ./ sqrt(4.0 * k.^2 - 1.0);
J = diag(beta, 1) + diag(beta, -1);
[V, D] = eig(J);
[x0, idx] = sort(diag(D));
V = V(:, idx);
w0 = 2.0 * (V(1, :).').^2;

x = 0.5 * ((xmax - xmin) * x0 + xmin + xmax);
w = 0.5 * (xmax - xmin) * w0;
end
