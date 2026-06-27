function basis = makeRitzSet(mMax, nMax, domain)
%MAKERITZSET Tensor-product sine Ritz basis for a rectangular parameter domain.
% 生成正弦 Ritz 基的模态编号。第一版用该基保证简支边界下易验证。

if mMax < 1 || nMax < 1
    error("makeRitzSet:orders", "mMax and nMax must be positive.");
end

% ndgrid 生成所有 (m,n) 组合，后续每一项对应一个广义坐标。
[mGrid, nGrid] = ndgrid(1:mMax, 1:nMax);
basis.m = mGrid(:);
basis.n = nGrid(:);
basis.count = numel(basis.m);
basis.a = domain.a;
basis.b = domain.b;
end
