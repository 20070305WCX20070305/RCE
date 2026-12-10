function [Ts, F_up_surface, residual] = surfaceBalance(F_down_surface, S_surf, emis, sigma)
%SURFACEBALANCE 由地表能量平衡诊断地表温度
% -------------------------------------------------------------------------
% 输入：
%   F_down_surface  到达地表的向下长波通量，W/m^2
%   S_surf          地表吸收的太阳短波，W/m^2
%   emis            地表发射率，0<emis<=1
%   sigma           斯特藩-玻尔兹曼常数
%
% 输出：
%   Ts              地表温度，K
%   F_up_surface    地表向上长波通量（发射+反射），W/m^2
%   residual        能量平衡残差，W/m^2
%
% 公式（无地表热惯性）：
%   S_surf + F_down = emis*sigma*Ts^4 + (1-emis)*F_down
%   => Ts = [(S_surf + emis*F_down)/(emis*sigma)]^(1/4)
% -------------------------------------------------------------------------

    if nargin < 4
        error('surfaceBalance:notEnoughInputs', ...
            '需要 F_down_surface、S_surf、emis、sigma。');
    end
    if emis <= 0 || emis > 1
        error('surfaceBalance:badEmissivity', 'emis 应在 (0,1]。');
    end
    if F_down_surface < 0
        F_down_surface = 0;
    end
    if S_surf < 0
        S_surf = 0;
    end

    Ts = ((S_surf + emis * F_down_surface) / (emis * sigma))^(1/4);
    F_up_surface = emis * sigma * Ts^4 + (1 - emis) * F_down_surface;
    residual = S_surf + F_down_surface - F_up_surface;
end
