function der = finiteSurfaceDerivatives(surface, xi1, xi2, domain)
%FINITESURFACEDERIVATIVES Central differences of R and its first/second derivatives.

rel = getFieldOr(surface, "fdStep", 1.0e-5);
h1 = max(rel * domain.a, 1.0e-8);
h2 = max(rel * domain.b, 1.0e-8);

R00 = surfacePoint(surface, xi1, xi2, domain);
Rp1 = surfacePoint(surface, xi1 + h1, xi2, domain);
Rm1 = surfacePoint(surface, xi1 - h1, xi2, domain);
Rp2 = surfacePoint(surface, xi1, xi2 + h2, domain);
Rm2 = surfacePoint(surface, xi1, xi2 - h2, domain);
Rpp = surfacePoint(surface, xi1 + h1, xi2 + h2, domain);
Rpm = surfacePoint(surface, xi1 + h1, xi2 - h2, domain);
Rmp = surfacePoint(surface, xi1 - h1, xi2 + h2, domain);
Rmm = surfacePoint(surface, xi1 - h1, xi2 - h2, domain);

der.R = R00;
der.R1 = (Rp1 - Rm1) / (2.0 * h1);
der.R2 = (Rp2 - Rm2) / (2.0 * h2);
der.R11 = (Rp1 - 2.0 * R00 + Rm1) / h1^2;
der.R22 = (Rp2 - 2.0 * R00 + Rm2) / h2^2;
der.R12 = (Rpp - Rpm - Rmp + Rmm) / (4.0 * h1 * h2);
end

function value = getFieldOr(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
