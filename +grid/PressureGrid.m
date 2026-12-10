function [p_lev, p_center] = PressureGrid(ps, ptop, N, stretch)
%PRESSUREGRID 生成一维气压网格（层界与层中心）
% -------------------------------------------------------------------------
% 输入：
%   ps      地表气压，Pa
%   ptop    大气顶气压，Pa
%   N       层数
%   stretch 相邻层厚度比（>=1；=1 表示等间距）
%
% 输出：
%   p_lev     1×(N+1) 层界气压，自顶向下递增
%   p_center  1×N     层中心气压，取几何平均
%
% 说明：
%   层厚按几何级数排列：
%       dp(k) = dp1 * stretch^(k-1),  k=1..N
%   其中 dp1 由 sum(dp)=ps-ptop 确定。这样可以保证首层与后续层
%   使用同一个 stretch，不会出现旧版本首层厚度异常的问题。
% -------------------------------------------------------------------------

    if nargin < 4
        error('PressureGrid:notEnoughInputs', '需要 ps、ptop、N、stretch 四个输入。');
    end
    if ~isscalar(ps) || ~isscalar(ptop) || ~isscalar(N) || ~isscalar(stretch)
        error('PressureGrid:scalarInput', 'ps、ptop、N、stretch 均应为标量。');
    end
    if ~(ps > ptop) || ptop <= 0
        error('PressureGrid:pressureRange', '需满足 ps > ptop > 0。');
    end
    if N < 1 || N ~= fix(N)
        error('PressureGrid:badN', 'N 必须为正整数。');
    end
    if stretch < 1
        error('PressureGrid:badStretch', 'stretch 必须不小于 1。');
    end

    if stretch == 1
        p_lev = linspace(ptop, ps, N + 1);
    else
        % 首层厚度；几何级数求和
        dp1 = (ps - ptop) * (stretch - 1) / (stretch^N - 1);
        k = 1:N;
        p_lev = [ptop, ptop + dp1 * (stretch.^k - 1) / (stretch - 1)];
    end

    p_1 = p_lev(1:end-1);
    p_2 = p_lev(2:end);
    p_center = sqrt(p_1 .* p_2);
end
