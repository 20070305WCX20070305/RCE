function [F_up, F_down, S_abs] = shortwave(p_lev, Fabs, f_atm, profile)
%SHORTWAVE 简化的太阳短波吸收剖面
% -------------------------------------------------------------------------
% 输入：
%   p_lev   1×(N+1) 层界气压，Pa，自顶向下递增
%   Fabs    TOA 吸收太阳辐射，(1-alpha)*S0/4，W/m^2
%   f_atm   大气吸收占 Fabs 的比例，0<=f_atm<=1；其余到达地表
%   profile 可选，1×N 各层吸收权重；缺省按气层质量加权
%
% 输出：
%   F_up    1×(N+1) 向上短波通量（本文方案取 0）
%   F_down  1×(N+1) 向下短波通量，F_down(1)=Fabs
%   S_abs   1×N 各层吸收的短波，W/m^2
%
% 说明：
%   这是最简单的短波参数化：给定大气吸收比例，按给定权重分配
%   到各层，剩余部分作为地表吸收。后续可替换为分带短波方案。
% -------------------------------------------------------------------------

    p_lev = reshape(p_lev, 1, []);
    N = numel(p_lev) - 1;
    if N < 1
        error('shortwave:badPressure', 'p_lev 至少需要两个元素。');
    end
    if nargin < 3 || isempty(f_atm)
        f_atm = 0;
    end
    if nargin < 4
        profile = [];
    end
    if Fabs < 0 || f_atm < 0 || f_atm > 1
        error('shortwave:badInput', 'Fabs 应非负，f_atm 应在 [0,1]。');
    end

    if isempty(profile)
        dp = diff(p_lev);
        w = dp / sum(dp);
    else
        w = reshape(profile, 1, N);
        if any(w < 0)
            error('shortwave:badProfile', 'profile 不能为负。');
        end
        if sum(w) <= 0
            error('shortwave:badProfile', 'profile 之和必须为正。');
        end
        w = w / sum(w);
    end

    S_abs = f_atm * Fabs * w;
    F_down = zeros(1, N + 1);
    F_down(1) = Fabs;
    for k = 1:N
        F_down(k+1) = F_down(k) - S_abs(k);
    end
    % 消除舍入误差造成的微小负值
    F_down = max(F_down, 0);
    F_up = zeros(1, N + 1);
end
