function sweep = sweepDynamicPressure(cfg, qGrid)
%SWEEPDYNAMICPRESSURE Rebuild models and track max real linear eigenvalue.

qGrid = qGrid(:);
growth = zeros(size(qGrid));
freq = zeros(size(qGrid));

for i = 1:numel(qGrid)
    cfg.aero.enabled = true;
    cfg.aero.dynamicPressure = qGrid(i);
    model = buildCurvedPanelModel(cfg);
    A = linearStateMatrix(model);
    lam = eig(A);
    [growth(i), idx] = max(real(lam));
    freq(i) = abs(imag(lam(idx))) / (2.0 * pi);
end

sweep.q = qGrid;
sweep.growth = growth;
sweep.frequencyHz = freq;

idx = find(growth >= 0, 1, "first");
if isempty(idx)
    sweep.flutterDynamicPressure = NaN;
else
    sweep.flutterDynamicPressure = qGrid(idx);
end
end
