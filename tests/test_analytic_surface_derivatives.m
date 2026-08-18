%TEST_ANALYTIC_SURFACE_DERIVATIVES Exact built-in geometry derivatives.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

domain.a = 0.3048;
domain.b = 0.271;
x = 0.37*domain.a;
y = 0.63*domain.b;

surface.kind = "parabolic";
surface.Hx = -5.0e-3;
surface.Hy = 2.0e-3;
surface.Hxy = 1.2e-3;
d = finiteSurfaceDerivatives(surface, x, y, domain);
kx = 8.0*surface.Hx/domain.a^2;
ky = 8.0*surface.Hy/domain.b^2;
kxy = 4.0*surface.Hxy/(domain.a*domain.b);
assert(abs(d.R11(3)-kx) < 1.0e-14);
assert(abs(d.R22(3)-ky) < 1.0e-14);
assert(abs(d.R12(3)-kxy) < 1.0e-14);

surface.kind = "cylindrical";
surface.radius = -2.3;
d = finiteSurfaceDerivatives(surface, x, y, domain);
x0 = x-0.5*domain.a;
root = sqrt(surface.radius^2-x0^2);
assert(abs(d.R1(3)-sign(surface.radius)*x0/root) < 1.0e-14);
assert(abs(d.R11(3)-sign(surface.radius)*surface.radius^2/root^3) < 1.0e-14);
assert(all(d.R2 == [0;1;0]));

surface.kind = "cylindricalCrossflow";
surface.radius = 1.7;
d = finiteSurfaceDerivatives(surface, x, y, domain);
y0 = y-0.5*domain.b;
root = sqrt(surface.radius^2-y0^2);
assert(all(d.R1 == [1;0;0]));
assert(abs(d.R2(3)-y0/root) < 1.0e-14);
assert(abs(d.R22(3)-surface.radius^2/root^3) < 1.0e-14);
assert(d.R11(3) == 0.0);
assert(d.R12(3) == 0.0);

surface.kind = "cylindrical";
surface.axis = "xi2";
dAxis = finiteSurfaceDerivatives(surface, x, y, domain);
assert(norm(dAxis.R-d.R, inf) < 1.0e-14);
assert(norm(dAxis.R2-d.R2, inf) < 1.0e-14);
assert(norm(dAxis.R22-d.R22, inf) < 1.0e-14);

fprintf("test_analytic_surface_derivatives passed.\n");
