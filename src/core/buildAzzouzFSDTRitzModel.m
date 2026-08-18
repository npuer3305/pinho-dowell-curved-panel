function model = buildAzzouzFSDTRitzModel(cfg)
%BUILDAZZOUZFSDTRITZMODEL Five-parameter Marguerre-vK/FSDT Ritz model.
% This optional branch keeps Pinho's enriched global basis and switchable
% boundaries while matching the Azzouz structural assumptions:
% explicit u,v,w and two normal rotations, transverse shear, Marguerre
% initial-geometry strain, and von Karman transverse-slope nonlinearity.

basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
nMode = basis.count;
dofs.u = (1:nMode).';
dofs.v = nMode + (1:nMode).';
dofs.w = 2*nMode + (1:nMode).';
dofs.thetaX = 3*nMode + (1:nMode).';
dofs.thetaY = 4*nMode + (1:nMode).';
dofs.all = (1:5*nMode).';
ndof = numel(dofs.all);

cfg = normalizeAzzouzAero(cfg);
abd = makeABD(cfg.material);
E = cfg.material.E;
nu = cfg.material.nu;
h = cfg.material.h;
G = E/(2.0*(1.0+nu));
kappaS = readField(cfg.material, "shearCorrection", 5.0/6.0);
A = E*h/(1.0-nu^2) * [1,nu,0;nu,1,0;0,0,(1.0-nu)/2.0];
D = E*h^3/(12.0*(1.0-nu^2)) ...
    * [1,nu,0;nu,1,0;0,0,(1.0-nu)/2.0];
As = kappaS*G*h*eye(2);

[xq, wx] = gaussLegendre(cfg.quad.nx, 0.0, cfg.domain.a);
[yq, wy] = gaussLegendre(cfg.quad.ny, 0.0, cfg.domain.b);

M = zeros(ndof);
Ks = zeros(ndof);
Ka = zeros(ndof);
Ca = zeros(ndof);
Fcurv = zeros(ndof, 1);
qp = repmat(emptyPoint(), cfg.quad.nx*cfg.quad.ny, 1);
iq = 0;

rhoH = cfg.material.rho*h;
rhoI = cfg.material.rho*h^3/12.0;
[slopeGain, dampingGain] = aerodynamicGains(cfg);

for ix = 1:cfg.quad.nx
    for iy = 1:cfg.quad.ny
        iq = iq+1;
        x = xq(ix);
        y = yq(iy);
        vals = evalSineBasis(basis, x, y);
        geometry = finiteSurfaceDerivatives(cfg.surface, x, y, cfg.domain);
        w01 = geometry.R1(3);
        w02 = geometry.R2(3);
        weight = wx(ix)*wy(iy);

        Bm = zeros(3, ndof);
        Bb = zeros(3, ndof);
        Bs = zeros(2, ndof);
        slopeModes = zeros(2, ndof);

        Bm(1, dofs.u) = vals.u.d1;
        Bm(3, dofs.u) = vals.u.d2;
        Bm(2, dofs.v) = vals.v.d2;
        Bm(3, dofs.v) = vals.v.d1;
        Bm(1, dofs.w) = w01*vals.w.d1;
        Bm(2, dofs.w) = w02*vals.w.d2;
        Bm(3, dofs.w) = w01*vals.w.d2+w02*vals.w.d1;

        Bb(1, dofs.thetaX) = vals.thetaX.d1;
        Bb(3, dofs.thetaX) = vals.thetaX.d2;
        Bb(2, dofs.thetaY) = vals.thetaY.d2;
        Bb(3, dofs.thetaY) = vals.thetaY.d1;

        Bs(1, dofs.w) = vals.w.d1;
        Bs(2, dofs.w) = vals.w.d2;
        Bs(1, dofs.thetaX) = vals.thetaX.phi;
        Bs(2, dofs.thetaY) = vals.thetaY.phi;

        slopeModes(1, dofs.w) = vals.w.d1;
        slopeModes(2, dofs.w) = vals.w.d2;

        Ks = Ks + weight*(Bm.'*A*Bm + Bb.'*D*Bb + Bs.'*As*Bs);
        M = M + weight*massAt(vals, dofs, ndof, rhoH, rhoI);

        if cfg.aero.enabled
            phi = vals.w.phi;
            dFlow = cos(cfg.aero.flowAngle)*vals.w.d1 ...
                + sin(cfg.aero.flowAngle)*vals.w.d2;
            w0Flow = cos(cfg.aero.flowAngle)*w01 ...
                + sin(cfg.aero.flowAngle)*w02;
            Ka(dofs.w, dofs.w) = Ka(dofs.w, dofs.w) ...
                - weight*slopeGain*(phi*dFlow.');
            Ca(dofs.w, dofs.w) = Ca(dofs.w, dofs.w) ...
                - weight*dampingGain*(phi*phi.');
            Fcurv(dofs.w) = Fcurv(dofs.w) ...
                + weight*slopeGain*phi*w0Flow;
        end

        qp(iq).weight = weight;
        qp(iq).Bm = Bm;
        qp(iq).Bb = Bb;
        qp(iq).Bs = Bs;
        qp(iq).slopeModes = slopeModes;
    end
end

model.formulation = "azzouz-fsdt-ritz";
model.cfg = cfg;
model.basis = basis;
model.dofs = dofs;
model.ndof = ndof;
model.nMode = nMode;
model.abd = abd;
model.fsd.A = A;
model.fsd.D = D;
model.fsd.As = As;
model.qp = qp;
model.M = 0.5*(M+M.');
model.Ks = 0.5*(Ks+Ks.');
model.Cs = zeros(ndof);
model.Ka = Ka;
model.Ca = Ca;
model.Fcurv = Fcurv;
model.Qp = zeros(ndof, 1);
model.QT = zeros(ndof, 1);
model.Fstatic = Fcurv;
model.nl.enabled = false;
model.nl.reason = "fsdt-direct-quadrature";
end

function point = emptyPoint()
point = struct("weight", [], "Bm", [], "Bb", [], "Bs", [], ...
    "slopeModes", []);
end

function local = massAt(vals, dofs, ndof, rhoH, rhoI)
local = zeros(ndof);
fields = {"u","v","w"};
fieldDofs = {dofs.u,dofs.v,dofs.w};
for k = 1:3
    phi = vals.(fields{k}).phi;
    ids = fieldDofs{k};
    local(ids, ids) = local(ids, ids)+rhoH*(phi*phi.');
end
phi = vals.thetaX.phi;
local(dofs.thetaX, dofs.thetaX) = rhoI*(phi*phi.');
phi = vals.thetaY.phi;
local(dofs.thetaY, dofs.thetaY) = rhoI*(phi*phi.');
end

function cfg = normalizeAzzouzAero(cfg)
if ~cfg.aero.enabled
    return;
end
if isfield(cfg.aero, "nondimDampingParameter") ...
        && ~isempty(cfg.aero.nondimDampingParameter)
    abd = makeABD(cfg.material);
    beta = sqrt(cfg.aero.Mach^2-1.0);
    lambda = 2.0*cfg.aero.dynamicPressure*cfg.domain.a^3 ...
        /(abd.D(1,1)*beta);
    t0 = sqrt(cfg.material.rho*cfg.material.h*cfg.domain.a^4 ...
        /abd.D(1,1));
    gain = sqrt(max(lambda,0.0)*cfg.aero.nondimDampingParameter) ...
        *abd.D(1,1)*t0/cfg.domain.a^4;
    cfg.aero.dampingPressureGain = cfg.aero.pressureSign*gain;
    cfg.aero.nondimDynamicPressure = lambda;
end
end

function [slopeGain, dampingGain] = aerodynamicGains(cfg)
if ~cfg.aero.enabled
    slopeGain = 0.0;
    dampingGain = 0.0;
    return;
end
beta = sqrt(cfg.aero.Mach^2-1.0);
slopeGain = cfg.aero.pressureSign ...
    *2.0*cfg.aero.dynamicPressure/beta;
if cfg.aero.includeDamping
    dampingGain = cfg.aero.dampingPressureGain;
else
    dampingGain = 0.0;
end
end

function value = readField(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
