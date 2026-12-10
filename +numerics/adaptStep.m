function [dt, dTmax_prev] = adaptStep(dTmax, dt, dt_target, beta, dt_min, dt_max, dT_max_prev)
%ADAPTSTEP 根据本步最大温度变化调整下一步时间步长
% -------------------------------------------------------------------------
% 输入：
%   dTmax        本步各层最大温度变化，K
%   dt           当前步长，s
%   dt_target    单步目标最大温度变化，K
%   beta         幂律欠松弛指数
%   dt_min       步长下限，s
%   dt_max       步长上限，s
%   dT_max_prev  上一步的 dTmax（用于抑制突然增大）
%
% 输出：
%   dt           下一步建议步长，s
%   dTmax_prev   更新后的历史值
% -------------------------------------------------------------------------

    if nargin < 7
        dT_max_prev = Inf;
    end
    if dt_target <= 0 || dt_min <= 0 || dt_max < dt_min || beta <= 0
        error('adaptStep:badInput', '时间步参数不合法。');
    end

    dTmax = max(abs(dTmax), 1e-12);
    r = (dt_target / dTmax) ^ beta;

    % 单步内不做过大的放大或缩小
    r = min(max(r, 0.5), 2.0);

    if isfinite(dT_max_prev) && dT_max_prev > 0 && dTmax > 1.5 * dT_max_prev
        r = 0.5 * r;
    end

    dt = min(max(dt * r, dt_min), dt_max);
    dTmax_prev = dTmax;
end
