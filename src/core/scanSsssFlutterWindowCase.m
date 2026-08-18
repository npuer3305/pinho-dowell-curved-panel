function result = scanSsssFlutterWindowCase(HOverH, outputDir, options)
%SCANSSSSFLUTTERWINDOWCASE Scan one curvature with both formulations.
% Keeping one curvature per MATLAB process avoids retaining several large
% quadrature caches when a complete H/h sweep is run.

if nargin < 2
    outputDir = "";
end
if nargin < 3
    options = struct();
end
validateattributes(HOverH, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 8;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 8.0*HOverH;
dowellCfg.gammaY = 0.0;
dowellCfg.muOverM = 0.01;
dowellCfg.acceptanceArithmetic = "critical";
dowellModel = buildPinhoDowellRitzModel(dowellCfg);
dowell = scanPinhoDowellFlutterWindows(dowellModel, options);

pinhoCfg = pinhoFlutterPanelConfig("SSSS", HOverH, 100.0, 6, 4);
pinhoCfg.quad.nx = 18;
pinhoCfg.quad.ny = 14;
pinhoModel = buildCurvedPanelModel(pinhoCfg);
pinho = scanPinhoFlutterWindows(pinhoModel, options);

result.HOverH = HOverH;
result.dowell = dowell;
result.pinho = pinho;
result.summary = [
    tagWindows("Dowell-Airy", HOverH, dowell.windows);
    tagWindows("Pinho-enriched", HOverH, pinho.windows)
];

if strlength(string(outputDir)) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    writeOne(outputDir, "Dowell_Airy", HOverH, dowell);
    writeOne(outputDir, "Pinho_enriched", HOverH, pinho);
    tag = strrep(sprintf("%.1f", HOverH), ".", "p");
    writetable(result.summary, ...
        fullfile(outputDir, "summary_H_" + tag + ".csv"));
end
end

function rows = tagWindows(modelName, curvature, windows)
n = height(windows);
prefix = table(repmat(string(modelName), n, 1), ...
    repmat(curvature, n, 1), ...
    'VariableNames', {'model','H_over_h'});
rows = [prefix, windows];
end

function writeOne(outputDir, modelName, curvature, result)
tag = strrep(sprintf("%.1f", curvature), ".", "p");
base = modelName + "_H_" + tag;
writetable(result.windows, fullfile(outputDir, base + "_windows.csv"));
writetable(result.transitions, fullfile(outputDir, base + "_transitions.csv"));
writetable(result.scan, fullfile(outputDir, base + "_scan.csv"));
end
