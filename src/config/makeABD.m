function abd = makeABD(material)
%MAKEABD Build membrane-bending constitutive blocks in engineering Voigt form.
%
% Strain vector convention:
%   eps = [eps11; eps22; gamma12]
%   kap = [kap11; kap22; 2*kap12]

if isfield(material, "ABD") && ~isempty(material.ABD)
    ABD = material.ABD;
    validateattributes(ABD, {'numeric'}, {'size', [6, 6]});
    abd.A = ABD(1:3, 1:3);
    abd.B = ABD(1:3, 4:6);
    abd.D = ABD(4:6, 4:6);
    abd.full = ABD;
    return;
end

E = material.E;
nu = material.nu;
h = material.h;

Q = E / (1.0 - nu^2) * [ ...
    1.0, nu, 0.0; ...
    nu, 1.0, 0.0; ...
    0.0, 0.0, 0.5 * (1.0 - nu)];

abd.A = h * Q;
abd.B = zeros(3, 3);
abd.D = h^3 / 12.0 * Q;
abd.full = [abd.A, abd.B; abd.B.', abd.D];
end
