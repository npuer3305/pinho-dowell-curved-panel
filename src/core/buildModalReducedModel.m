function reduced = buildModalReducedModel(model, qEquilibrium, modeCount, options)
%BUILDMODALREDUCEDMODEL Project the shifted nonlinear system onto dry modes.
% The nonlinear coefficients are assembled directly at quadrature points
% after projection.  Consequently arbitrary enriched-cosine boundary
% conditions do not require an ndof^4 full tensor.

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
if nargin < 3 || isempty(modeCount)
    modeCount = min(8, model.ndof);
end
if nargin < 4
    options = struct();
end

qEquilibrium = qEquilibrium(:);
validateattributes(modeCount, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
modeCount = min(modeCount, model.ndof);
modeFamily = lower(string(readOption(options, "modeFamily", "transverse")));
transverseTolerance = readOption(options, "transverseTolerance", 1.0e-6);
eigenvalueTolerance = readOption(options, "eigenvalueTolerance", 1.0e-10);

% Use the conservative structural tangent to define real dry modes.
Kstructural = internalTangent(model, qEquilibrium);
settings = massConditioningSettings(model, options);
conditioned = conditionDynamicSystem( ...
    model.M, Kstructural, zeros(model.ndof), eye(model.ndof), settings);
[conditionedVectors, values] = eig( ...
    conditioned.K, conditioned.M, "vector");
vectors = conditioned.transform * conditionedVectors;
positiveFloor = eigenvalueTolerance * max(1.0, max(abs(real(values))));
valid = isfinite(values) & real(values) > positiveFloor ...
    & abs(imag(values)) < 1.0e-7 * max(1.0, abs(real(values)));
values = real(values(valid));
vectors = real(vectors(:, valid));

if modeFamily == "transverse"
    transverseRatio = sqrt(sum(vectors(model.dofs.w, :).^2, 1)) ...
        ./ max(sqrt(sum(vectors.^2, 1)), eps);
    keep = transverseRatio > transverseTolerance;
    values = values(keep);
    vectors = vectors(:, keep);
elseif modeFamily ~= "all"
    error("buildModalReducedModel:modeFamily", ...
        "options.modeFamily must be 'transverse' or 'all'.");
end

[values, order] = sort(values, "ascend");
vectors = vectors(:, order);
if numel(values) < modeCount
    error("buildModalReducedModel:modes", ...
        "Only %d positive real structural modes are available.", numel(values));
end
values = values(1:modeCount);
Phi = vectors(:, 1:modeCount);

% Joint mass normalization is more robust than normalizing columns alone.
massGram = 0.5 * (Phi.' * model.M * Phi + Phi.' * model.M.' * Phi);
normalizer = chol(massGram);
Phi = Phi / normalizer;
for k = 1:modeCount
    [~, pivot] = max(abs(Phi(model.dofs.w, k)));
    if ~isempty(pivot) && Phi(model.dofs.w(pivot), k) < 0.0
        Phi(:, k) = -Phi(:, k);
    end
end

[T2r, T3r] = assembleShiftedReducedTensors(model, qEquilibrium, Phi);
r = modeCount;

staticResidual = internalForce(model, qEquilibrium) ...
    + model.Ka * qEquilibrium - model.Fstatic;

reduced.source = model;
reduced.qEquilibrium = qEquilibrium;
reduced.Phi = Phi;
reduced.ndof = r;
reduced.M = Phi.' * model.M * Phi;
reduced.C = Phi.' * (model.Cs + model.Ca) * Phi;
reduced.K = Phi.' * (internalTangent(model, qEquilibrium) + model.Ka) * Phi;
reduced.r0 = Phi.' * staticResidual;
reduced.T2 = T2r;
reduced.T3 = T3r;
reduced.naturalFrequencyHz = sqrt(values) / (2.0 * pi);
reduced.modeFamily = modeFamily;
reduced.tensorAssembly = "direct-quadrature-after-projection";
reduced.massConditioning = conditioned.diagnostics;
end

function [T2, T3] = assembleShiftedReducedTensors(model, q0, Phi)
%ASSEMBLESHIFTEDREDUCEDTENSORS Exact cubic force in x, q=q0+Phi*x.
r = size(Phi, 2);
T2 = zeros(r, r, r);
T3 = zeros(r, r, r, r);

for iq = 1:numel(model.qp)
    qp = model.qp(iq);
    weight = qp.weight;
    gCon = qp.geom.gConExt;
    dcuModes = qp.kin.dcuModes;

    d0 = combineGradient(dcuModes, q0);
    modalGradients = zeros(3, 2, r);
    for a = 1:r
        modalGradients(:, :, a) = combineGradient(dcuModes, Phi(:, a));
    end

    [~, G0] = shiftedStrainTerms(d0, modalGradients, gCon);
    L = qp.Bm * Phi + G0;
    R = qp.Bk * Phi;
    nLinear = qp.abd.A * L + qp.abd.B * R;
    leftQuadratic = L.' * qp.abd.A + R.' * qp.abd.B.';

    E2 = zeros(3, r, r);
    D1 = zeros(3, r, r);
    for a = 1:r
        da = modalGradients(:, :, a);
        for b = 1:r
            db = modalGradients(:, :, b);
            E2(:, a, b) = quadraticStrainCoefficient(da, db, gCon);
            D1(:, a, b) = nonlinearGradientCoefficient(da, db, gCon);
        end
    end

    for a = 1:r
        for b = 1:r
            eab = E2(:, a, b);
            T2(:, a, b) = T2(:, a, b) ...
                + weight * (leftQuadratic * eab);
        end
    end

    for j = 1:r
        for a = 1:r
            dja = D1(:, j, a);
            for b = 1:r
                T2(j, a, b) = T2(j, a, b) ...
                    + weight * (dja.' * nLinear(:, b));
            end
        end
    end

    AE2 = zeros(3, r, r);
    for b = 1:r
        for c = 1:r
            AE2(:, b, c) = qp.abd.A * E2(:, b, c);
        end
    end
    for j = 1:r
        for a = 1:r
            dja = D1(:, j, a);
            for b = 1:r
                for c = 1:r
                    T3(j, a, b, c) = T3(j, a, b, c) ...
                        + weight * (dja.' * AE2(:, b, c));
                end
            end
        end
    end
end
end

function dcu = combineGradient(dcuModes, coefficients)
dcu = zeros(3, 2);
for j = 1:numel(coefficients)
    dcu = dcu + dcuModes(:, :, j) * coefficients(j);
end
end

function [enl, G] = shiftedStrainTerms(d0, modalGradients, gCon)
enl = tensor2Voigt(0.5 * d0.' * gCon * d0);
r = size(modalGradients, 3);
G = zeros(3, r);
for a = 1:r
    da = modalGradients(:, :, a);
    G(:, a) = tensor2Voigt( ...
        0.5 * (da.' * gCon * d0 + d0.' * gCon * da));
end
end

function value = quadraticStrainCoefficient(da, db, gCon)
value = tensor2Voigt(0.5 * da.' * gCon * db);
end

function value = nonlinearGradientCoefficient(dv, da, gCon)
value = tensor2Voigt( ...
    0.5 * (dv.' * gCon * da + da.' * gCon * dv));
end

function value = tensor2Voigt(tensor)
value = [tensor(1, 1); tensor(2, 2); ...
    tensor(1, 2) + tensor(2, 1)];
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
