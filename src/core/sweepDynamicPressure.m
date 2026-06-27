function sweep = sweepDynamicPressure(cfg, qGrid)
%SWEEPDYNAMICPRESSURE Rebuild models and track max real linear eigenvalue.
% 对一组动压逐点重建气动矩阵，并记录线性化状态矩阵的最大实部。

qGrid = qGrid(:);
growth = zeros(size(qGrid));
freq = zeros(size(qGrid));
machGrid = dynamicPressureToMach(cfg, qGrid);
nondimQGrid = dowellNondimDynamicPressure(cfg, qGrid, machGrid);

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
sweep.mach = machGrid;
sweep.nondimDynamicPressure = nondimQGrid;

% 取扫描网格中第一个非负增长率作为粗略颤振动压估计。
idx = find(growth >= 0, 1, "first");
if isempty(idx)
    sweep.flutterDynamicPressure = NaN;
    sweep.flutterMach = NaN;
    sweep.flutterNondimDynamicPressure = NaN;
else
    sweep.flutterDynamicPressure = qGrid(idx);
    sweep.flutterMach = machGrid(idx);
    sweep.flutterNondimDynamicPressure = nondimQGrid(idx);
end
end

function mach = dynamicPressureToMach(cfg, qGrid)
%DYNAMICPRESSURETOMACH 由动压反算马赫数。
% 这里假设 rho_inf 和参考声速 a_ref=UInf/Mach 在扫描中保持不变。
if cfg.aero.rhoInf <= 0 || cfg.aero.UInf <= 0 || cfg.aero.Mach <= 0
    mach = NaN(size(qGrid));
    return;
end

aRef = cfg.aero.UInf / cfg.aero.Mach;
uGrid = sqrt(max(2.0 * qGrid / cfg.aero.rhoInf, 0.0));
mach = uGrid / aRef;
end

function lambda = dowellNondimDynamicPressure(cfg, qGrid, machGrid)
%DOWELLNONDIMDYNAMICPRESSURE 计算 Dowell 无量纲动压 lambda。
% lambda = 2*q*a^3/(D*sqrt(M^2-1))，D 取流向弯曲刚度 D11。
abd = makeABD(cfg.material);
Dref = abd.D(1, 1);
lambda = NaN(size(qGrid));

valid = Dref > 0 & machGrid > 1.0;
beta = sqrt(machGrid(valid).^2 - 1.0);
lambda(valid) = 2.0 * qGrid(valid) * cfg.domain.a^3 ./ (Dref * beta);
end
