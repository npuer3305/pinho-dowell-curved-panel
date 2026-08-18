function tests = test_rk4_fixed_step
%TEST_RK4_FIXED_STEP 验证固定步长经典四阶 Runge-Kutta 求解器。
tests = functiontests(localfunctions);
end

function testExponentialGrowth(testCase)
projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

dt = 1.0e-3;
[t, y] = rk4FixedStep(@(~, state) state, [0.0, 0.1], 1.0, dt);

verifyEqual(testCase, diff(t), dt * ones(numel(t) - 1, 1), "AbsTol", 10 * eps);
verifyLessThan(testCase, abs(y(end) - exp(0.1)), 1.0e-12);
end

function testRejectsUnalignedEndTime(testCase)
projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

verifyError(testCase, ...
    @() rk4FixedStep(@(~, state) state, [0.0, 0.0105], 1.0, 1.0e-3), ...
    "rk4FixedStep:stepAlignment");
end
