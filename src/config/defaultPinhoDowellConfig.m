function cfg = defaultPinhoDowellConfig()
%DEFAULTPINHODOWELLCONFIG 无量纲薄曲板 Ritz 基准配置。
% 结构离散遵循 Pinho 等（2026）的式 (9)–(20) 和式 (47)–(55)，
% 并针对简支浅曲板加入 Dowell 基准所需的非线性相容关系与
% 活塞气动力扩展。

cfg.nu = 0.30;
cfg.streamwiseModes = 6;
cfg.spanwiseModes = 1;
cfg.aspectAB = 1.0;

cfg.gammaX = 24.0;
cfg.gammaY = 24.0;
cfg.lambda = 800.0;
cfg.muOverM = 0.10;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
cfg.aero.model = "curvatureModified";
cfg.aero.localFlow = [];
cfg.aero.pressureSign = -1.0;
% "response" 保留单一 q 模态响应基准的标量缩并顺序；
% "critical" 使用适合多 q 模态的张量装配顺序。
cfg.acceptanceArithmetic = "response";

cfg.time.dtau = 1.0e-3;
cfg.time.tauTotal = 40.0;
cfg.time.recordEvery = 10;
cfg.time.divergenceLimit = 40.0;

cfg.initial.displacement = [];
cfg.initial.velocity = [];
cfg.initial.perturbation = [];

cfg.probe.x = 0.75;
cfg.probe.y = 0.50;
end
