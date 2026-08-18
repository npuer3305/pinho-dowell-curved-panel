%TEST_LITERATURE_BENCHMARK_MAPPING Geometry and boundary translations.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

spec.boundaryModel = "Hashimoto_SSSS";
spec.aOverB = 1.0;
spec.aOverH = 1000.0;
spec.HOverH = 5.0;
spec.Mach = 3.0;
spec.dampingParameter = 0.1;
spec.dowellInplaneCondition = "free";
bench = literatureFlutterBenchmarkConfig(spec);

assert(all(bench.pinho.ritz.boundary.u.xi1 == ["F", "F"]));
assert(all(bench.pinho.ritz.boundary.u.xi2 == ["S", "S"]));
assert(all(bench.pinho.ritz.boundary.v.xi1 == ["S", "S"]));
assert(all(bench.pinho.ritz.boundary.v.xi2 == ["F", "F"]));
assert(string(bench.pinho.surface.axis) == "xi2");
assert(abs(bench.geometry.rise/bench.geometry.h-5.0) < 1.0e-13);
expectedGamma = bench.geometry.a^2 ...
    /(bench.geometry.radius*bench.geometry.h);
assert(abs(bench.dowell.gammaY-expectedGamma) < 1.0e-12);
assert(string(bench.dowell.inplaneCondition) == "free");

spec.boundaryModel = "Ganapathi_SSSS";
spec.aOverB = 2.0;
spec.aOverH = 200.0;
spec.HOverH = 6.35083269;
spec.dampingParameter = 0.0;
spec.dowellInplaneCondition = "restrained";
bench = literatureFlutterBenchmarkConfig(spec);
assert(all(bench.pinho.ritz.boundary.u.xi1 == ["S", "S"]));
assert(all(bench.pinho.ritz.boundary.u.xi2 == ["S", "S"]));
assert(all(bench.pinho.ritz.boundary.v.xi1 == ["S", "S"]));
assert(all(bench.pinho.ritz.boundary.v.xi2 == ["S", "S"]));

fprintf("test_literature_benchmark_mapping passed.\n");
