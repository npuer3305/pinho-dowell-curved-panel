function settings = massConditioningSettings(model, options)
%MASSCONDITIONINGSETTINGS 合并默认、模型和呼叫站点设置。
% 调用站点覆盖可以作为选项提供。massConditioning
% 或者当显式调用此帮助器时直接作为选项字段。

if nargin < 1
    model = struct();
end
if nargin < 2
    options = struct();
end

settings.enabled = true;
settings.relativeRankTolerance = 1.0e-10;
settings.rankPolicy = "truncate";
settings.minimumRetainedRank = 1;
settings.report = false;

if isfield(model, "cfg") && isfield(model.cfg, "numerics") ...
        && isfield(model.cfg.numerics, "massConditioning")
    settings = mergeFields(settings, model.cfg.numerics.massConditioning);
end
if isfield(options, "massConditioning") ...
        && isstruct(options.massConditioning)
    settings = mergeFields(settings, options.massConditioning);
end

settings.enabled = logical(settings.enabled);
settings.report = logical(settings.report);
settings.rankPolicy = lower(string(settings.rankPolicy));
validateattributes(settings.relativeRankTolerance, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative', '<', 1.0});
validateattributes(settings.minimumRetainedRank, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
if ~ismember(settings.rankPolicy, ["truncate", "error"])
    error("massConditioningSettings:rankPolicy", ...
        "rankPolicy 必须取 'truncate'（截断）或 'error'（报错）。");
end
end

function target = mergeFields(target, source)
names = fieldnames(source);
for k = 1:numel(names)
    target.(names{k}) = source.(names{k});
end
end
