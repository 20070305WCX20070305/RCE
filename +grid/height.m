function [z_center, z_lev] = height(p_lev, T, Rs, g)
%HEIGHT 由气压和温度诊断层界/层中心高度
% -------------------------------------------------------------------------
% 输入：
%   p_lev  1×(N+1) 层界气压，自顶向下递增，Pa
%   T      1×N 层中心温度，或 1×(N+1) 层界温度，K
%   Rs     干空气比气体常数，J/(kg K)
%   g      重力加速度，m/s^2
%
% 输出：
%   z_center 1×N 层中心高度（相对地表，m）。与 p_center 一样按
%            自顶向下排列，因此数值随索引增大而减小。
%   z_lev    1×(N+1) 层界高度（相对地表，m），自顶向下排列。
%
% 公式：
%   dz(k) = Rs * T_layer(k) / g * ln(p_lev(k+1)/p_lev(k))
% -------------------------------------------------------------------------

    if nargin < 4
        error('height:notEnoughInputs', '需要 p_lev、T、Rs、g 四个输入。');
    end

    p_lev = reshape(p_lev, 1, []);
    T = reshape(T, 1, []);
    N = numel(p_lev) - 1;

    if numel(T) == N + 1
        T_layer = 0.5 * (T(1:end-1) + T(2:end));
    elseif numel(T) == N
        T_layer = T;
    else
        error('height:badTemperature', ...
            'T 的长度应为 N 或 N+1（N = numel(p_lev)-1）。');
    end

    if any(diff(p_lev) <= 0)
        error('height:badPressure', 'p_lev 必须严格单调递增。');
    end
    if any(T_layer <= 0)
        error('height:badTemperature', '温度必须为正值。');
    end

    dz = Rs * T_layer ./ g .* log(p_lev(2:end) ./ p_lev(1:end-1));
    z_lev = zeros(1, N + 1);
    for k = N:-1:1
        z_lev(k) = z_lev(k + 1) + dz(k);
    end
    z_center = 0.5 * (z_lev(1:end-1) + z_lev(2:end));
end
