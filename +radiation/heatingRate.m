function heating_rate = heatingRate(F_up, F_down, p_lev, g, cp)
%HEATINGRATE 由净辐射通量计算各层加热率
% -------------------------------------------------------------------------
% 输入：
%   F_up     1×(N+1) 层界向上通量，W/m^2
%   F_down   1×(N+1) 层界向下通量，W/m^2
%   p_lev    1×(N+1) 层界气压，Pa，自顶向下递增
%   g        重力加速度，m/s^2
%   cp       定压比热，J/(kg K)
%
% 输出：
%   heating_rate 1×N 各层温度 Tendency，K/s
%
% 公式：
%   dT/dt = g/cp * [F_net(k+1)-F_net(k)] / (p_lev(k+1)-p_lev(k))
%   F_net = F_up - F_down
% -------------------------------------------------------------------------

    F_up = reshape(F_up, 1, []);
    F_down = reshape(F_down, 1, []);
    p_lev = reshape(p_lev, 1, []);

    N = numel(p_lev) - 1;
    if numel(F_up) ~= N + 1 || numel(F_down) ~= N + 1
        error('heatingRate:badFluxSize', ...
            'F_up/F_down 的长度必须为 numel(p_lev)。');
    end

    delta_p = diff(p_lev);
    if any(delta_p <= 0)
        error('heatingRate:badPressure', 'p_lev 必须严格单调递增。');
    end

    delta_F_net = (F_up(2:end) - F_up(1:end-1)) ...
                - (F_down(2:end) - F_down(1:end-1));
    heating_rate = (g / cp) .* (delta_F_net ./ delta_p);
end
