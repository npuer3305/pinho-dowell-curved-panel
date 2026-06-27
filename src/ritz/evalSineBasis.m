function val = evalSineBasis(basis, xi1, xi2)
%EVALSINEBASIS Evaluate basis values and derivatives at one point.
% 在单个积分点计算 phi 及一阶、二阶导数。

% kx、ky 是参数域中的波数。
kx = basis.m * pi / basis.a;
ky = basis.n * pi / basis.b;

sx = sin(kx * xi1);
cx = cos(kx * xi1);
sy = sin(ky * xi2);
cy = cos(ky * xi2);

% phi = sin(kx xi1) sin(ky xi2)，以下导数用于应变和气动项。
val.phi = sx .* sy;
val.d1 = kx .* cx .* sy;
val.d2 = ky .* sx .* cy;
val.d11 = -(kx.^2) .* val.phi;
val.d22 = -(ky.^2) .* val.phi;
val.d12 = (kx .* ky) .* cx .* cy;
end
