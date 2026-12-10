function [dTdt, d, Ts] = tendency(T, par, p_lev, p_center)
%TENDENCY 给定温度剖面，返回辐射加热率和诊断地表温度
% -------------------------------------------------------------------------
% 说明：
%   先用地表温度 Te 计算向下长波（它不依赖 Ts），由地表能量平衡
%   得到 Ts，再用该 Ts 计算向上长波和总加热率。
% -------------------------------------------------------------------------

    T = reshape(T, 1, []);
    if any(~isfinite(T)) || any(T <= 0)
        error('tendency:badTemperature', '温度必须为有限正值。');
    end

    d0 = solver.diagnoseState(T, par.derived.Te, par, p_lev, p_center);
    [Ts, ~, ~] = solver.surfaceBalance( ...
        d0.F_lw_down(end), d0.F_sw_down(end), ...
        par.planet.emis, par.phys.sigma);

    d = solver.diagnoseState(T, Ts, par, p_lev, p_center);
    dTdt = d.dTdt;
end
