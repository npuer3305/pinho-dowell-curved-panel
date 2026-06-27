function sweep = sweepDynamicPressure(cfg, qGrid)
%SWEEPDYNAMICPRESSURE Rebuild models and track max real linear eigenvalue.
% 对一组动压逐点重建气动矩阵，并记录线性化状态矩阵的最大实部。

qGrid = qGrid(:);
growth = zeros(size(qGrid));
freq = zeros(size(qGrid));

for i = 1:numel(qGrid)
    % 每个动压都会改变 Ka、Ca 和 Fcurv，因此重新组装模型。
    cfg.aero.enabled = true;
    cfg.aero.dynamicPressure = qGrid(i);
    model = buildCurvedPanelModel(cfg);
    A = linearStateMatrix(model);
    lam = eig(A);
    [growth(i), idx] = max(real(lam));
    freq(i) = abs(imag(lam(idx))) / (2.0 * pi);
end

% growth > 0 表示线性扰动增长；frequencyHz 是对应特征值的频率。
sweep.q = qGrid;
sweep.growth = growth;
sweep.frequencyHz = freq;

% 取扫描网格中第一个非负增长率作为粗略颤振动压估计。
idx = find(growth >= 0, 1, "first");
if isempty(idx)
    sweep.flutterDynamicPressure = NaN;
else
    sweep.flutterDynamicPressure = qGrid(idx);
end
end
