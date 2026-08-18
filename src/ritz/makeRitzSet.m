function basis = makeRitzSet(mMax, nMax, domain, ritz)
%MAKERITZSET Build a Ritz basis on a rectangular parameter domain.
% 对标 ShellPy EnrichedCosineExpansion：
%   u1/u2 使用 C0 enriched cosine 集；
%   w     使用 C1 enriched cosine 集。
% 对 Azzouz/Dowell 型四边简支且面内不可移动算例，也支持 Navier 集：
%   u = sin(m*pi*x/a) cos((n-1)*pi*y/b)
%   v = cos((m-1)*pi*x/a) sin(n*pi*y/b)
%   w = sin(m*pi*x/a) sin(n*pi*y/b)
% 每个场仍使用相同的 (mMax,nMax) 阶数，保持原有三参数 dofMap 接口。
if nargin < 4
    ritz = struct();
end
if mMax < 1 || nMax < 1
    error("makeRitzSet:orders", "mMax and nMax must be positive.");
end
% 默认采用 ShellPy 风格 enriched cosine；Azzouz 基准采用 Navier 基。
basisKind = "enrichedcosine";
if isfield(ritz, "basis") && ~isempty(ritz.basis)
    basisKind = lower(string(ritz.basis));
    if ~ismember(basisKind, ["enrichedcosine", "navier", "sine"])
        error("makeRitzSet:basis", ...
            "cfg.ritz.basis must be 'enrichedCosine', 'navier', or legacy 'sine'.");
    end
end

[mGrid, nGrid] = ndgrid(1:mMax, 1:nMax);

if basisKind == "enrichedcosine"
    basis.kind = "enrichedCosine";
elseif basisKind == "navier"
    basis.kind = "navier";
else
    basis.kind = "sine";
end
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
basis.field.thetaX.family = "C0";
basis.field.thetaY.family = "C0";

basis.field.u.bc.xi1 = readBoundary(ritz, "u", "xi1", ["S", "S"]);
basis.field.u.bc.xi2 = readBoundary(ritz, "u", "xi2", ["S", "S"]);
basis.field.v.bc.xi1 = readBoundary(ritz, "v", "xi1", ["S", "S"]);
basis.field.v.bc.xi2 = readBoundary(ritz, "v", "xi2", ["S", "S"]);
basis.field.w.bc.xi1 = readBoundary(ritz, "w", "xi1", ["S", "S"]);
basis.field.w.bc.xi2 = readBoundary(ritz, "w", "xi2", ["S", "S"]);
basis.field.thetaX.bc.xi1 = readBoundary(ritz, "thetaX", "xi1", ["F", "F"]);
basis.field.thetaX.bc.xi2 = readBoundary(ritz, "thetaX", "xi2", ["F", "F"]);
basis.field.thetaY.bc.xi1 = readBoundary(ritz, "thetaY", "xi1", ["F", "F"]);
basis.field.thetaY.bc.xi2 = readBoundary(ritz, "thetaY", "xi2", ["F", "F"]);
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
