function [Bm, Bk, kin] = strainMatricesAt(vals, geom, dofs, ndof)
%STRAINMATRICESAT ShellPy 对标的三参数 Sanders-Koiter 线性应变矩阵。
% Bm 对应膜应变 gamma=[gamma11; gamma22; 2*gamma12]；
% Bk 对应曲率变化 rho=[rho11; rho22; 2*rho12]。
% kin 缓存每个 Ritz 自由度的位移和一阶协变导数，用于完整二次 Green-Lagrange
% 非线性膜应变以及 ShellPy 风格质量矩阵。

nMode = numel(vals.phi);
Bm = zeros(3, ndof);
Bk = zeros(3, ndof);

kin.uModes = zeros(3, ndof);
kin.dcuModes = zeros(3, 2, ndof);
kin.muModes = zeros(3, ndof);

for local = 1:nMode
    col = dofs.u(local);
    modeData = modeDerivativeData(vals.u, local);
    [Bm(:, col), Bk(:, col), kin.uModes(:, col), kin.dcuModes(:, :, col), kin.muModes(:, col)] = ...
        oneDofKinematics(modeData, 1, geom);

    col = dofs.v(local);
    modeData = modeDerivativeData(vals.v, local);
    [Bm(:, col), Bk(:, col), kin.uModes(:, col), kin.dcuModes(:, :, col), kin.muModes(:, col)] = ...
        oneDofKinematics(modeData, 2, geom);

    col = dofs.w(local);
    modeData = modeDerivativeData(vals.w, local);
    [Bm(:, col), Bk(:, col), kin.uModes(:, col), kin.dcuModes(:, :, col), kin.muModes(:, col)] = ...
        oneDofKinematics(modeData, 3, geom);
end
end

function data = modeDerivativeData(fieldVals, local)
%MODEDERIVATIVEDATA 单个 Ritz 基函数及一、二阶导数。
data.phi = fieldVals.phi(local);
data.d1 = fieldVals.d1(local);
data.d2 = fieldVals.d2(local);
data.d11 = fieldVals.d11(local);
data.d22 = fieldVals.d22(local);
data.d12 = fieldVals.d12(local);
end

function [eps0, rho, u, dcu, mu] = oneDofKinematics(data, component, geom)
%ONEDOFKINEMATICS 与 ShellPy linear_sanders_koiter_strain_vector 对齐。
u = zeros(3, 1);
du = zeros(3, 2);
ddu = zeros(3, 2, 2);

u(component) = data.phi;
du(component, 1) = data.d1;
du(component, 2) = data.d2;
ddu(component, 1, 1) = data.d11;
ddu(component, 2, 2) = data.d22;
ddu(component, 1, 2) = data.d12;
ddu(component, 2, 1) = data.d12;

dcu = firstCovariantDerivative(u, du, geom.Cext);
ddcu = secondCovariantDerivative(u, du, ddu, dcu, geom.Cext, geom.dCext);

gamma = 0.5 * (dcu(1:2, :) + dcu(1:2, :).');

rhoTensor = zeros(2, 2);
for alpha = 1:2
    for beta = 1:2
        value = -ddcu(3, alpha, beta);
        for gammaIndex = 1:2
            value = value + geom.Cext(gammaIndex, alpha, beta) * dcu(3, gammaIndex);
        end
        rhoTensor(alpha, beta) = value;
    end
end

% Pinho et al. (2026), Eq. (10), Sanders-Koiter curvature change.
% 注意 K^sigma_alpha 已包含论文附录 A.4 的有符号曲率约定。
K = geom.curvatureMixed;
for alpha = 1:2
    for beta = 1:2
        corr = 0.0;
        for s = 1:2
            corr = corr + K(s, alpha)*dcu(s, beta) ...
                + K(s, beta)*dcu(s, alpha);
        end
        rhoTensor(alpha, beta) = rhoTensor(alpha, beta) + 0.5*corr;
    end
end

eps0 = tensor2Voigt2D(gamma);
rho = tensor2Voigt2D(rhoTensor);

% ShellPy 三参数质量矩阵中的转动/厚度方向线性项。
dcuContra = geom.gConExt * dcu;
mu = zeros(3, 1);
mu(1) = -dcuContra(3, 1);
mu(2) = -dcuContra(3, 2);
% Kirchhoff-Love/Sanders-Koiter 分支由论文式 (9) 给出
% v_alpha=-u3_|alpha，并按五参数极限同时取 v3=0。
mu(3) = 0.0;
end

function dcu = firstCovariantDerivative(u, du, C)
%FIRSTCOVARIANTDERIVATIVE u_{i|alpha}=u_{i,alpha}-C^j_{i alpha}u_j。
dcu = zeros(3, 2);
for i = 1:3
    for alpha = 1:2
        value = du(i, alpha);
        for j = 1:3
            value = value - C(j, i, alpha) * u(j);
        end
        dcu(i, alpha) = value;
    end
end
end

function ddcu = secondCovariantDerivative(u, du, ddu, dcu, C, dC)
%SECONDCOVARIANTDERIVATIVE ShellPy displacement_second_covariant_derivatives。
ddcu = zeros(3, 2, 2);
for i = 1:3
    for alpha = 1:2
        for beta = 1:2
            value = ddu(i, alpha, beta);
            for j = 1:3
                value = value ...
                    - C(j, i, alpha) * du(j, beta) ...
                    - dC(j, i, alpha, beta) * u(j) ...
                    - C(j, i, beta) * dcu(j, alpha);
            end
            ddcu(i, alpha, beta) = value;
        end
    end
end
end

function v = tensor2Voigt2D(t)
%TENSOR2VOIGT2D 工程剪应变/曲率记号 [11;22;12+21]。
v = [t(1, 1); t(2, 2); t(1, 2) + t(2, 1)];
end
