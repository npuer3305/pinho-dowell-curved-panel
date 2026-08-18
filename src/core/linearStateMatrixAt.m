function [A, K, C, reduction, pencil] = linearStateMatrixAt(model, qEquilibrium, options)
%LINEARSTATEMATRIXAT 关于静态平衡的线性化状态矩阵。

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
if nargin < 3
    options = struct();
end

inplaneInertia = lower(string(readOption(options, ...
    "inplaneInertia", "retain")));
if inplaneInertia == "neglect"
    reduction = condensePinhoInplaneDynamics(model, qEquilibrium);
    M = reduction.M;
    K = reduction.K;
    C = reduction.C;
elseif inplaneInertia == "retain"
    reduction.applied = false;
    reduction.kind = "full-three-field-dynamics";
    reduction.inplaneDofs = [model.dofs.u(:); model.dofs.v(:)];
    reduction.dynamicDofs = model.dofs.all(:);
    reduction.staticMap = [];
    reduction.transform = eye(model.ndof);
    M = model.M;
    K = internalTangent(model, qEquilibrium) + model.Ka;
    C = model.Cs + model.Ca;
else
    error("linearStateMatrixAt:inplaneInertia", ...
        "inplaneInertia 必须取 'retain' 或 'neglect'。");
end

% 在面内准静态凝聚后施加可选的横向空间约束。逻辑掩码用于选择
% 父 Ritz 坐标；transverseBasis 将最终模态坐标映射到父横向
% Ritz 空间，例如质量归一化的干态振型。
transverseModeMask = readOption(options, "transverseModeMask", []);
transverseBasis = readOption(options, "transverseBasis", []);
if ~isempty(transverseModeMask) && ~isempty(transverseBasis)
    error("linearStateMatrixAt:transverseProjectionConflict", ...
        "transverseModeMask 与 transverseBasis 不能同时使用。");
end
if ~isempty(transverseModeMask) || ~isempty(transverseBasis)
    if inplaneInertia ~= "neglect"
        error("linearStateMatrixAt:transverseProjectionInertia", ...
            "横向投影要求 inplaneInertia='neglect'。");
    end
    if isfield(model.dofs, "thetaX")
        error("linearStateMatrixAt:transverseProjectionFSDT", ...
            "横向投影目前仅支持三位移场曲板模型。");
    end
end
if ~isempty(transverseModeMask)
    transverseModeMask = logical(transverseModeMask(:));
    if numel(transverseModeMask) ~= model.nMode ...
            || ~any(transverseModeMask)
        error("linearStateMatrixAt:transverseModeMask", ...
            "transverseModeMask 必须从 model.nMode 个模态中至少选择一个。");
    end
    selector = eye(model.nMode);
    selector = selector(:, transverseModeMask);
    M = selector.' * M * selector;
    K = selector.' * K * selector;
    C = selector.' * C * selector;
    reduction.transform = reduction.transform * selector;
    reduction.dynamicDofs = reduction.dynamicDofs(transverseModeMask);
    reduction.transverseModeMask = transverseModeMask;
    reduction.transverseModeRestrictionApplied = true;
    reduction.transverseBasis = selector;
    reduction.transverseBasisProjectionApplied = false;
elseif ~isempty(transverseBasis)
    validateattributes(transverseBasis, {'numeric'}, ...
        {'2d', 'real', 'finite', 'nonempty'});
    if size(transverseBasis, 1) ~= model.nMode ...
            || size(transverseBasis, 2) > model.nMode
        error("linearStateMatrixAt:transverseBasisSize", ...
            ["transverseBasis 必须有 model.nMode 行，且列数不得超过 " ...
             "model.nMode。"]);
    end
    if rank(transverseBasis) < size(transverseBasis, 2)
        error("linearStateMatrixAt:transverseBasisRank", ...
            "transverseBasis 列必须是线性无关的。");
    end
    M = transverseBasis.'*M*transverseBasis;
    K = transverseBasis.'*K*transverseBasis;
    C = transverseBasis.'*C*transverseBasis;
    reduction.transform = reduction.transform*transverseBasis;
    reduction.dynamicDofs = [];
    reduction.transverseModeMask = true(model.nMode, 1);
    reduction.transverseModeRestrictionApplied = false;
    reduction.transverseBasis = transverseBasis;
    reduction.transverseBasisProjectionApplied = true;
else
    reduction.transverseModeMask = true(model.nMode, 1);
    reduction.transverseModeRestrictionApplied = false;
    reduction.transverseBasis = eye(model.nMode);
    reduction.transverseBasisProjectionApplied = false;
end

% 富集 C0/C1 坐标同时包含位移型和斜率型函数，二者物理尺度不同。
% 在构造一阶状态矩阵之前，先在质量内积下调理动力学子空间。
% reduction.transform 始终把当前动力学坐标映射回原始完整的
% u/v/w(/theta) Ritz 坐标。
unconditioned.M = M;
unconditioned.K = K;
unconditioned.C = C;
unconditioned.transform = reduction.transform;
settings = massConditioningSettings(model, options);
conditioned = conditionDynamicSystem( ...
    M, K, C, reduction.transform, settings);
M = conditioned.M;
K = conditioned.K;
C = conditioned.C;

reduction.unconditioned = unconditioned;
reduction.coordinateTransform = conditioned.coordinateTransform;
reduction.transform = conditioned.transform;
reduction.massConditioning = conditioned.diagnostics;
reduction.M = M;
reduction.K = K;
reduction.C = C;
n = size(M, 1);
Z = zeros(n, n);
I = eye(n);
pencil.A = [Z, I; -K, -C];
pencil.B = [I, Z; Z, M];

% 为只请求 A 的调用方保留传统标准状态矩阵输出；稳定性求解器则直接
% 使用广义矩阵束和 QZ 算法，避免显式计算 M^{-1}K 与 M^{-1}C。
if reduction.massConditioning.enabled
    A = pencil.A;
else
    A = pencil.B \ pencil.A;
end
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
