function dydt = modalResponseRHS(~, y, reduced)
%MODALRESPONSERHS Shifted cubic modal equations for explicit integration.

r = reduced.ndof;
x = y(1:r);
xd = y(r+1:2*r);

X2 = x * x.';
X3 = reshape(x, r, 1, 1) ...
    .* reshape(x, 1, r, 1) ...
    .* reshape(x, 1, 1, r);

restoring = reduced.r0 + reduced.K * x + reduced.C * xd;
restoring = restoring + reshape(reduced.T2, r, []) * X2(:);
restoring = restoring + reshape(reduced.T3, r, []) * X3(:);
xdd = -(reduced.M \ restoring);

dydt = [xd; xdd];
end
