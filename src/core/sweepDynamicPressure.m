function sweep = sweepDynamicPressure(cfg, qGrid)
%SWEEPDYNAMICPRESSURE Rebuild models and track max real linear eigenvalue.
% 对一组物理动压逐点重建气动力矩阵，并记录线性化状态矩阵最大实部。
% 扫描时用显式 rhoInf 与 soundSpeed 更新 Mach 与 UInf。
qGrid = qGrid(:);
growth = zeros(size(qGrid));
freq = zeros(size(qGrid));
machGrid = dynamicPressureToMach(cfg, qGrid);
nondimQGrid = dowellNondimDynamicPressure(cfg, qGrid, machGrid);

for i = 1:numel(qGrid)
    cfg.aero.enabled = true;
    cfg.aero.dynamicPressure = qGrid(i);

    if isfinite(machGrid(i)) && machGrid(i) > 1.0
        cfg.aero.Mach = machGrid(i);
        cfg.aero.UInf = cfg.aero.Mach * cfg.aero.soundSpeed;
    else
        growth(i) = NaN;
        freq(i) = NaN;
        continue;
    end

    model = buildCurvedPanelModel(cfg);
    A = linearStateMatrix(model);
    lam = eig(A);
    [growth(i), idx] = max(real(lam));
    freq(i) = abs(imag(lam(idx))) / (2.0 * pi);
end

sweep.q = qGrid;
sweep.growth = growth;
sweep.frequencyHz = freq;
sweep.mach = machGrid;
sweep.nondimDynamicPressure = nondimQGrid;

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
%DYNAMICPRESSURETOMACH 由 q=0.5*rho_inf*(Mach*a_sound)^2 计算 Mach。
% rho_inf 与 a_sound 必须显式给出，不在这里反算。
if cfg.aero.rhoInf <= 0 || ~isfield(cfg.aero, "soundSpeed") || ...
        isempty(cfg.aero.soundSpeed) || cfg.aero.soundSpeed <= 0
    mach = NaN(size(qGrid));
    return;
end

uGrid = sqrt(max(2.0 * qGrid / cfg.aero.rhoInf, 0.0));
mach = uGrid / cfg.aero.soundSpeed;
end

function lambda = dowellNondimDynamicPressure(cfg, qGrid, machGrid)
%DOWELLNONDIMDYNAMICPRESSURE Dowell 无量纲动压 lambda。
% lambda = 2*q*a^3/(D*sqrt(M^2-1))，D 取流向弯曲刚度 D11。
abd = makeABD(cfg.material);
Dref = abd.D(1, 1);
lambda = NaN(size(qGrid));

valid = Dref > 0 & machGrid > 1.0;
beta = sqrt(machGrid(valid).^2 - 1.0);
lambda(valid) = 2.0 * qGrid(valid) * cfg.domain.a^3 ./ (Dref * beta);
end
