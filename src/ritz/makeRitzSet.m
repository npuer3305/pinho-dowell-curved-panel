function basis = makeRitzSet(mMax, nMax, domain, ritz)
%MAKERITZSET Build an enriched cosine Ritz basis on a rectangular domain.
% 对标 ShellPy EnrichedCosineExpansion：
%   u1/u2 使用 C0 enriched cosine 集；
%   w     使用 C1 enriched cosine 集。
% 每个场仍使用相同的 (mMax,nMax) 阶数，保持原有三参数 dofMap 接口。
if nargin < 4
    ritz = struct();
end
if mMax < 1 || nMax < 1
    error("makeRitzSet:orders", "mMax and nMax must be positive.");
end
% 当前主模型固定采用 ShellPy 风格 enriched cosine 基，避免误把旧正弦基混入结果。
if isfield(ritz, "basis") && ~isempty(ritz.basis)
    basisKind = lower(string(ritz.basis));
    if basisKind ~= "enrichedcosine"
        error("makeRitzSet:basis", "Current model expects cfg.ritz.basis = 'enrichedCosine'.");
    end
end

[mGrid, nGrid] = ndgrid(1:mMax, 1:nMax);

basis.kind = "enrichedCosine";
basis.m = mGrid(:);
basis.n = nGrid(:);
basis.count = numel(basis.m);
basis.a = domain.a;
basis.b = domain.b;
basis.edges.xi1 = [0.0, domain.a];
basis.edges.xi2 = [0.0, domain.b];

basis.field.u.family = "C0";
basis.field.v.family = "C0";
basis.field.w.family = "C1";

basis.field.u.bc.xi1 = readBoundary(ritz, "u", "xi1", ["S", "S"]);
basis.field.u.bc.xi2 = readBoundary(ritz, "u", "xi2", ["S", "S"]);
basis.field.v.bc.xi1 = readBoundary(ritz, "v", "xi1", ["S", "S"]);
basis.field.v.bc.xi2 = readBoundary(ritz, "v", "xi2", ["S", "S"]);
basis.field.w.bc.xi1 = readBoundary(ritz, "w", "xi1", ["S", "S"]);
basis.field.w.bc.xi2 = readBoundary(ritz, "w", "xi2", ["S", "S"]);
end

function bc = readBoundary(ritz, fieldName, direction, defaultValue)
%READBOUNDARY Read cfg.ritz.boundary.<field>.<direction>.
bc = defaultValue;
if isfield(ritz, "boundary") && isfield(ritz.boundary, fieldName)
    fieldBc = ritz.boundary.(fieldName);
    if isfield(fieldBc, direction) && ~isempty(fieldBc.(direction))
        bc = string(fieldBc.(direction));
    end
end
bc = string(bc);
if numel(bc) ~= 2
    error("makeRitzSet:boundary", "Boundary condition must have two entries.");
end
bc = reshape(bc, 1, 2);
end
