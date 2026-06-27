function [Bm, Bk] = strainMatricesAt(vals, geom, dofs, ndof)
%STRAINMATRICESAT Linear shallow-shell membrane and bending matrices.

phi = vals.phi.';
d1 = vals.d1.';
d2 = vals.d2.';
d11 = vals.d11.';
d22 = vals.d22.';
d12 = vals.d12.';

G = geom.Gamma;
b = geom.bCov;

Bm = zeros(3, ndof);
Bk = zeros(3, ndof);

% eps11 = u1|1 - b11*w
Bm(1, dofs.u) = d1 - G(1, 1, 1) * phi;
Bm(1, dofs.v) = -G(2, 1, 1) * phi;
Bm(1, dofs.w) = -b(1, 1) * phi;

% eps22 = u2|2 - b22*w
Bm(2, dofs.u) = -G(1, 2, 2) * phi;
Bm(2, dofs.v) = d2 - G(2, 2, 2) * phi;
Bm(2, dofs.w) = -b(2, 2) * phi;

% gamma12 = u1|2 + u2|1 - 2*b12*w
Bm(3, dofs.u) = d2 - G(1, 1, 2) * phi - G(1, 2, 1) * phi;
Bm(3, dofs.v) = d1 - G(2, 1, 2) * phi - G(2, 2, 1) * phi;
Bm(3, dofs.w) = -2.0 * b(1, 2) * phi;

% kap = - Hessian(w), with engineering twist 2*kap12.
h11 = d11 - G(1, 1, 1) * d1 - G(2, 1, 1) * d2;
h22 = d22 - G(1, 2, 2) * d1 - G(2, 2, 2) * d2;
h12 = d12 - G(1, 1, 2) * d1 - G(2, 1, 2) * d2;

Bk(1, dofs.w) = -h11;
Bk(2, dofs.w) = -h22;
Bk(3, dofs.w) = -2.0 * h12;
end
