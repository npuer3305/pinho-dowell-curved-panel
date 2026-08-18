function audit = auditNestedRitzModels(coarse, fine)
%AUDITNESTEDRITZMODELS Verify matrix nesting between two Ritz assemblies.
% The models must use the same formulation, geometry, material, loading,
% and quadrature rule.  The fine (m,n) set must contain every coarse pair.

coarseFields = dynamicFields(coarse);
fineFields = dynamicFields(fine);
if ~isequal(coarseFields, fineFields)
    error("auditNestedRitzModels:fields", ...
        "Coarse and fine models do not contain the same dynamic fields.");
end

modeMap = zeros(coarse.nMode, 1);
for mode = 1:coarse.nMode
    match = find(fine.basis.m == coarse.basis.m(mode) ...
        & fine.basis.n == coarse.basis.n(mode));
    if numel(match) ~= 1
        error("auditNestedRitzModels:notNested", ...
            "Fine basis does not uniquely contain coarse mode (%d,%d).", ...
            coarse.basis.m(mode), coarse.basis.n(mode));
    end
    modeMap(mode) = match;
end

dofMap = zeros(coarse.ndof, 1);
for field = coarseFields
    coarseIds = coarse.dofs.(field);
    fineIds = fine.dofs.(field);
    dofMap(coarseIds) = fineIds(modeMap);
end

audit.coarseOrder = [max(coarse.basis.m), max(coarse.basis.n)];
audit.fineOrder = [max(fine.basis.m), max(fine.basis.n)];
audit.modeMap = modeMap;
audit.dofMap = dofMap;
audit.massRelativeError = relativeSubmatrixError( ...
    coarse.M, fine.M(dofMap, dofMap));
audit.structuralStiffnessRelativeError = relativeSubmatrixError( ...
    coarse.Ks, fine.Ks(dofMap, dofMap));
audit.aerodynamicStiffnessRelativeError = relativeSubmatrixError( ...
    coarse.Ka, fine.Ka(dofMap, dofMap));
audit.aerodynamicDampingRelativeError = relativeSubmatrixError( ...
    coarse.Ca, fine.Ca(dofMap, dofMap));
audit.maximumRelativeError = max([ ...
    audit.massRelativeError, ...
    audit.structuralStiffnessRelativeError, ...
    audit.aerodynamicStiffnessRelativeError, ...
    audit.aerodynamicDampingRelativeError]);
end

function fields = dynamicFields(model)
fields = ["u", "v", "w"];
if isfield(model.dofs, "thetaX")
    fields = [fields, "thetaX", "thetaY"];
end
end

function value = relativeSubmatrixError(reference, candidate)
value = norm(candidate-reference, "fro") ...
    / max(norm(reference, "fro"), realmin);
end
