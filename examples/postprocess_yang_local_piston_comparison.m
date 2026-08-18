%% 后处理Yang本地活塞两种模型比较
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
outputDir = fullfile(projectRoot, "results", ...
    "yang_local_piston_comparison");
summary = readtable(fullfile(outputDir, ...
    "first_onset_summary.csv"), 'TextType', 'string');

keys = unique(summary(:, {'H_over_h','structuralModel'}), "rows");
effect = table();
for i = 1:height(keys)
    rows = summary.H_over_h == keys.H_over_h(i) ...
        & summary.structuralModel == keys.structuralModel(i);
    baseline = summary(rows ...
        & summary.aerodynamicModel == "curvatureModified", :);
    yang = summary(rows ...
        & summary.aerodynamicModel == "yangLocalPiston", :);
    if height(baseline) ~= 1 || height(yang) ~= 1
        error("postprocess_yang_local_piston_comparison:rows", ...
            "预计每个空气动力学模型一排。");
    end
    onsetChange = yang.firstOnsetLambda-baseline.firstOnsetLambda;
    onsetChangePercent = 100.0*onsetChange/baseline.firstOnsetLambda;
    if abs(onsetChangePercent) <= 1.0
        interpretation = "差异在 1% 以内，可忽略";
    elseif onsetChange < 0.0
        interpretation = "Yang 模型的临界值更低，结果更保守";
    else
        interpretation = "Yang 模型给出的第一颤振区间起点更高";
    end
    one = table(keys.H_over_h(i), keys.structuralModel(i), ...
        baseline.firstOnsetLambda, yang.firstOnsetLambda, ...
        onsetChange, onsetChangePercent, ...
        baseline.firstRestabilizationLambda, ...
        yang.firstRestabilizationLambda, ...
        baseline.unstableWindowCount, yang.unstableWindowCount, ...
        interpretation, 'VariableNames', {'H_over_h', ...
        'structuralModel','curvatureModifiedFirstOnset', ...
        'yangFirstOnset','onsetChange','onsetChangePercent', ...
        'curvatureModifiedFirstRestabilization', ...
        'yangFirstRestabilization','curvatureModifiedWindowCount', ...
        'yangWindowCount','interpretation'});
    effect = [effect; one]; %#ok<AGROW>
end

writetable(effect, fullfile(outputDir, ...
    "aerodynamic_model_effect.csv"));
disp(effect);

figure('Color', 'w');
tiledlayout(2, 1, 'TileSpacing', 'compact');
curvatures = [0.1, 1.0, 5.0, 10.0];
nexttile;
hold on;
for curvature = curvatures
    flow = readtable(fullfile(outputDir, ...
        "local_flow_H_" + curvatureTag(curvature) + ".csv"));
    referencePressure = 2.0*flow.localDynamicPressure( ...
        round(height(flow)/2))/(1.4*2.0^2);
    % 中间点具有自由流切线状态
    % 对称切楔形轮廓。
    plot(flow.xi, flow.localPressure/referencePressure, ...
        'LineWidth', 1.2, 'DisplayName', "H/h=" + curvature);
end
ylabel('p_l/p_\infty');
grid on;
legend('Location', 'best');
nexttile;
hold on;
for curvature = curvatures
    flow = readtable(fullfile(outputDir, ...
        "local_flow_H_" + curvatureTag(curvature) + ".csv"));
    plot(flow.xi, flow.localMach, 'LineWidth', 1.2, ...
        'DisplayName', "H/h=" + curvature);
end
xlabel('x/a');
ylabel('M_l');
grid on;
exportgraphics(gcf, fullfile(outputDir, ...
    "local_mean_flow_profiles.png"), 'Resolution', 180);
close(gcf);

function tag = curvatureTag(curvature)
tag = replace(sprintf("%.1f", curvature), ".", "p");
end
