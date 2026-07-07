function abd = makeABD(material)
%MAKEABD Build membrane-bending constitutive blocks in engineering Voigt form.
% 根据材料输入生成 ABD 矩阵。第一版默认各向同性单层板，
% 也允许直接传入层合板/复合材料的 6x6 ABD 矩阵。
%
% Strain vector convention:
%   eps = [eps11; eps22; gamma12]
%   kap = [kap11; kap22; 2*kap12]

% 若用户已经提供 ABD，则直接拆分为 A、B、D 三个子块。
if isfield(material, "ABD") && ~isempty(material.ABD)
    ABD = material.ABD;
    validateattributes(ABD, {'numeric'}, {'size', [6, 6]});
    abd.A = ABD(1:3, 1:3);
    abd.B = ABD(1:3, 4:6);
    abd.D = ABD(4:6, 4:6);
    abd.full = ABD;
    abd.usesCustomABD = true;
    return;
end

E = material.E;
nu = material.nu;
h = material.h;

% 平面应力各向同性刚度矩阵，第三项对应工程剪应变 gamma12。
Q = E / (1.0 - nu^2) * [ ...
    1.0, nu, 0.0; ...
    nu, 1.0, 0.0; ...
    0.0, 0.0, 0.5 * (1.0 - nu)];

% 对称均质板的 B 矩阵为零；D 按 h^3/12 缩放。
abd.A = h * Q;
abd.B = zeros(3, 3);
abd.D = h^3 / 12.0 * Q;
abd.full = [abd.A, abd.B; abd.B.', abd.D];
abd.Q = Q;
abd.h = h;
abd.usesCustomABD = false;
end
