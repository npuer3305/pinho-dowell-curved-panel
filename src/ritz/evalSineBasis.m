function val = evalSineBasis(basis, xi1, xi2)
%EVALSINEBASIS Legacy wrapper for the current enriched cosine Ritz basis.
% 历史函数名保留以兼容旧代码；当前默认返回 ShellPy enriched cosine 基。
% 输出包含：
%   val.u / val.v / val.w : 三个位移场各自的基函数值和导数；
%   val.phi,d1,d2,...     : w 场别名，供气动力和压力载荷使用。

if ~isfield(basis, "kind") || lower(string(basis.kind)) == "sine"
    val = evalOriginalSineBasis(basis, xi1, xi2);
    return;
end
if lower(string(basis.kind)) == "navier"
    val = evalNavierBasis(basis, xi1, xi2);
    return;
end

val.u = evalFieldBasis(basis, "u", xi1, xi2);
val.v = evalFieldBasis(basis, "v", xi1, xi2);
val.w = evalFieldBasis(basis, "w", xi1, xi2);
if isfield(basis.field, "thetaX")
    val.thetaX = evalFieldBasis(basis, "thetaX", xi1, xi2);
    val.thetaY = evalFieldBasis(basis, "thetaY", xi1, xi2);
end

% w 场别名：Dowell 气动力只作用在横向位移上。
val.phi = val.w.phi;
val.d1 = val.w.d1;
val.d2 = val.w.d2;
val.d11 = val.w.d11;
val.d22 = val.w.d22;
val.d12 = val.w.d12;
end

function val = evalNavierBasis(basis, xi1, xi2)
%EVALNAVIERBASIS Field-specific Navier functions for the Azzouz benchmark.
% u only vanishes at xi1=0,a; v only vanishes at xi2=0,b; w vanishes
% on all four edges.  All three 2-D shape functions are dimensionless,
% so their generalized coordinates have a common displacement unit.
m = basis.m;
n = basis.n;

kxm = m * pi / basis.a;
kxn = (m - 1) * pi / basis.a;
kyn = n * pi / basis.b;
ky0 = (n - 1) * pi / basis.b;

val.u = separableField( ...
    sin(kxm * xi1), kxm .* cos(kxm * xi1), -(kxm.^2) .* sin(kxm * xi1), ...
    cos(ky0 * xi2), -ky0 .* sin(ky0 * xi2), -(ky0.^2) .* cos(ky0 * xi2));

val.v = separableField( ...
    cos(kxn * xi1), -kxn .* sin(kxn * xi1), -(kxn.^2) .* cos(kxn * xi1), ...
    sin(kyn * xi2), kyn .* cos(kyn * xi2), -(kyn.^2) .* sin(kyn * xi2));

val.w = separableField( ...
    sin(kxm * xi1), kxm .* cos(kxm * xi1), -(kxm.^2) .* sin(kxm * xi1), ...
    sin(kyn * xi2), kyn .* cos(kyn * xi2), -(kyn.^2) .* sin(kyn * xi2));

% In FSDT, thetaX accompanies w_,x and thetaY accompanies w_,y.  Use the
% derivative-compatible Navier families with the SAME positive (m,n)
% indices as w.  Reusing the in-plane u/v sets is incorrect here because
% their free-edge zero-wave shift leaves the highest w wave without a
% shear-compatible rotation and creates a truncation-edge shear mode.
val.thetaX = separableField( ...
    cos(kxm * xi1), -kxm .* sin(kxm * xi1), -(kxm.^2) .* cos(kxm * xi1), ...
    sin(kyn * xi2), kyn .* cos(kyn * xi2), -(kyn.^2) .* sin(kyn * xi2));
val.thetaY = separableField( ...
    sin(kxm * xi1), kxm .* cos(kxm * xi1), -(kxm.^2) .* sin(kxm * xi1), ...
    cos(kyn * xi2), -kyn .* sin(kyn * xi2), -(kyn.^2) .* cos(kyn * xi2));

val.phi = val.w.phi;
val.d1 = val.w.d1;
val.d2 = val.w.d2;
val.d11 = val.w.d11;
val.d22 = val.w.d22;
val.d12 = val.w.d12;
end

function f = separableField(x0, x1, x2, y0, y1, y2)
%SEPARABLEFIELD Tensor-product field values and first/second derivatives.
f.phi = x0 .* y0;
f.d1 = x1 .* y0;
f.d2 = x0 .* y1;
f.d11 = x2 .* y0;
f.d22 = x0 .* y2;
f.d12 = x1 .* y1;
end

function f = evalFieldBasis(basis, fieldName, xi1, xi2)
%EVALFIELDBASIS Tensor-product enriched cosine values for one displacement field.
field = basis.field.(fieldName);
[x0, x1, x2] = evalOneDirection(basis.m, xi1, basis.edges.xi1, field.bc.xi1, field.family);
[y0, y1, y2] = evalOneDirection(basis.n, xi2, basis.edges.xi2, field.bc.xi2, field.family);

f.phi = x0 .* y0;
f.d1 = x1 .* y0;
f.d2 = x0 .* y1;
f.d11 = x2 .* y0;
f.d22 = x0 .* y2;
f.d12 = x1 .* y1;
end

function [f0, f1, f2] = evalOneDirection(indices, x, edge, bc, family)
%EVALONEDIRECTION Evaluate 1D C0/C1 enriched cosine functions.
n = numel(indices);
f0 = zeros(n, 1);
f1 = zeros(n, 1);
f2 = zeros(n, 1);
for k = 1:n
    if family == "C0"
        [f0(k), f1(k), f2(k)] = enrichedC0(indices(k) - 1, x, edge, bc);
    elseif family == "C1"
        [f0(k), f1(k), f2(k)] = enrichedC1(indices(k) - 1, x, edge, bc);
    else
        error("evalSineBasis:family", "Unknown Ritz family '%s'.", family);
    end
end
end

function [f0, f1, f2] = enrichedC0(k0, x, edge, bc)
%ENRICHEDC0 ShellPy _generate_set_C0 for F/S boundary conditions.
a = edge(1);
b = edge(2);
L = b - a;
eta = (2.0 * x - (a + b)) / L;
scale = 2.0 / L;

[FcL0, FcL1, FcL2] = polyEvalWithDerivatives(conv([3, 1], [1, -1]) / 4.0, eta, scale);
[FcR0, FcR1, FcR2] = polyEvalWithDerivatives(conv([3, -1], [1, 1]) / 4.0, eta, scale);

cursor = 0;
if bc(1) == "F"
    if k0 == cursor
        f0 = FcL0; f1 = FcL1; f2 = FcL2; return;
    end
    cursor = cursor + 1;
elseif bc(1) ~= "S"
    error("evalSineBasis:C0BC", "C0 enriched cosine supports only F or S boundaries.");
end

if bc(2) == "F"
    if k0 == cursor
        f0 = FcR0; f1 = FcR1; f2 = FcR2; return;
    end
    cursor = cursor + 1;
elseif bc(2) ~= "S"
    error("evalSineBasis:C0BC", "C0 enriched cosine supports only F or S boundaries.");
end

j = 3 + (k0 - cursor);
omega = pi / 2.0 * (j - 3);
theta = omega * (eta + 1.0);
sgn = (-1.0) ^ j;
f0 = cos(theta) - FcL0 + sgn * FcR0;
f1 = -omega * sin(theta) * scale - FcL1 + sgn * FcR1;
f2 = -omega^2 * cos(theta) * scale^2 - FcL2 + sgn * FcR2;
end

function [f0, f1, f2] = enrichedC1(k0, x, edge, bc)
%ENRICHEDC1 ShellPy _generate_set_C1 for F/S/FC/C boundary conditions.
a = edge(1);
b = edge(2);
L = b - a;
eta = (2.0 * x - (a + b)) / L;
scale = 2.0 / L;

polys = c1Polynomials(L);
F = zeros(4, 3);
for i = 1:4
    [F(i, 1), F(i, 2), F(i, 3)] = polyEvalWithDerivatives(polys{i}, eta, scale);
end

cursor = 0;
[hit, f0, f1, f2, cursor] = c1BoundaryTerm(k0, cursor, bc(1), F(1, :), F(2, :));
if hit, return; end
[hit, f0, f1, f2, cursor] = c1BoundaryTerm(k0, cursor, bc(2), F(3, :), F(4, :));
if hit, return; end

j = 5 + (k0 - cursor);
omega = pi / 2.0 * (j - 5);
theta = omega * (eta + 1.0);
sgn = (-1.0) ^ j;
f0 = cos(theta) - F(1, 1) + sgn * F(3, 1);
f1 = -omega * sin(theta) * scale - F(1, 2) + sgn * F(3, 2);
f2 = -omega^2 * cos(theta) * scale^2 - F(1, 3) + sgn * F(3, 3);
end

function [hit, f0, f1, f2, cursor] = c1BoundaryTerm(k0, cursor, bc, valueTerm, slopeTerm)
%C1BOUNDARYTERM Return ShellPy C1 enrichment functions in boundary order.
hit = false;
f0 = []; f1 = []; f2 = [];
if bc == "F"
    if k0 == cursor
        [f0, f1, f2] = unpack(valueTerm); hit = true; return;
    end
    cursor = cursor + 1;
    if k0 == cursor
        [f0, f1, f2] = unpack(slopeTerm); hit = true; return;
    end
    cursor = cursor + 1;
elseif bc == "S"
    if k0 == cursor
        [f0, f1, f2] = unpack(slopeTerm); hit = true; return;
    end
    cursor = cursor + 1;
elseif bc == "FC"
    if k0 == cursor
        [f0, f1, f2] = unpack(valueTerm); hit = true; return;
    end
    cursor = cursor + 1;
elseif bc ~= "C"
    error("evalSineBasis:C1BC", "C1 enriched cosine supports F, S, FC or C boundaries.");
end
end

function polys = c1Polynomials(L)
%C1POLYNOMIALS Polynomial coefficients in descending powers of eta.
polys = cell(4, 1);
polys{1} = -conv(conv([3, 1], [5, 7]), [1, -2, 1]) / 16.0;
% Pinho et al. (2026), Eq. (23): left slope enrichment carries a minus.
polys{2} = -L * conv(conv([1, 1], [5, 1]), [1, -2, 1]) / 32.0;
polys{3} = -conv(conv([3, -1], [5, -7]), [1, 2, 1]) / 16.0;
polys{4} = L * conv(conv([1, -1], [5, -1]), [1, 2, 1]) / 32.0;
end

function [f0, f1, f2] = polyEvalWithDerivatives(coeff, eta, scale)
%POLYEVALWITHDERIVATIVES Evaluate p, dp/dx and d2p/dx2.
f0 = polyval(coeff, eta);
d1 = polyder(coeff);
d2 = polyder(d1);
f1 = polyval(d1, eta) * scale;
f2 = polyval(d2, eta) * scale^2;
end

function [a, b, c] = unpack(v)
%UNPACK Small helper for returning a [value, first, second] row.
a = v(1); b = v(2); c = v(3);
end

function val = evalOriginalSineBasis(basis, xi1, xi2)
%EVALORIGINALSINEBASIS Fallback for legacy saved basis structs.
kx = basis.m * pi / basis.a;
ky = basis.n * pi / basis.b;

sx = sin(kx * xi1);
cx = cos(kx * xi1);
sy = sin(ky * xi2);
cy = cos(ky * xi2);

one.phi = sx .* sy;
one.d1 = kx .* cx .* sy;
one.d2 = ky .* sx .* cy;
one.d11 = -(kx.^2) .* one.phi;
one.d22 = -(ky.^2) .* one.phi;
one.d12 = (kx .* ky) .* cx .* cy;

val.u = one;
val.v = one;
val.w = one;
val.phi = one.phi;
val.d1 = one.d1;
val.d2 = one.d2;
val.d11 = one.d11;
val.d22 = one.d22;
val.d12 = one.d12;
end
