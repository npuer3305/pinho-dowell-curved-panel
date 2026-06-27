function dispOut = evaluateDisplacementAt(model, xi1, xi2, q)
%EVALUATEDISPLACEMENTAT Reconstruct [u1; u2; w] at one point.

vals = evalSineBasis(model.basis, xi1, xi2);
phi = vals.phi(:).';
dofs = model.dofs;

if size(q, 1) ~= model.ndof && size(q, 2) == model.ndof
    q = q.';
end

u = phi * q(dofs.u, :);
v = phi * q(dofs.v, :);
w = phi * q(dofs.w, :);
dispOut = [u; v; w];
end
