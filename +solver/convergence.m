function [ok, res] = convergence(T, T_old, Ts, Ts_old, F_toa_net, par)
%CONVERGENCE RCE 收敛判据
% -------------------------------------------------------------------------
% 输入：
%   F_toa_net  TOA 净通量 F_up(1)-F_down(1)，W/m^2
%
% 输出 res：
%   dT         本次迭代最大温度变化，K
%   dTs        地表温度变化，K
%   dF         TOA 净通量残差，W/m^2（平衡时目标为 0）
% -------------------------------------------------------------------------

    if nargin < 6
        error('convergence:notEnoughInputs', ...
            '需要 T、T_old、Ts、Ts_old、F_toa_net、par。');
    end
    if isempty(T_old)
        dT = Inf;
    else
        dT = max(abs(T - T_old));
    end
    dTs = abs(Ts - Ts_old);
    dF = abs(F_toa_net);

    res = struct('dT', dT, 'dTs', dTs, 'dF', dF);
    ok = dT < par.numerics.dT_tol ...
        && dTs < par.numerics.Ts_tol ...
        && dF < par.numerics.F_tol;
end
