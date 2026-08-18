function audit = auditNestedRitzModels(coarse, fine)
%AUDITNESTEDRITZMODELS 验证两个Ritz 组件之间的矩阵嵌套。
% 模型必须使用相同的配方、几何形状、材料、载荷、
% 和求积法则。  fine (m,n) 集必须包含每个粗对。

coarseFields = dynamicFields(coarse);
fineFields = dynamicFields(fine);
if ~isequal(coarseFields, fineFields)
    error("auditNestedRitzModels:fields", ...
        "粗略模型和精细模型不包含相同的动态场。");
end

modeMap = zeros(coarse.nMode, 1);
for mode = 1:coarse.nMode
    match = find(fine.basis.m == coarse.basis.m(mode) ...
        & fine.basis.n == coarse.basis.n(mode));
    if numel(match) ~= 1
        error("auditNestedRitzModels:notNested", ...
            "高阶基函数并不唯一包含低阶模态（%d，%d）。", ...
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
