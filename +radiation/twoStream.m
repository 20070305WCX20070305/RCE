function [F_up, F_down, F_up_band, F_down_band] = twoStream(tau, B, Ts, emis, sigma, beta, f_band)
%TWOSTREAM 长波双流辐射传输
% -------------------------------------------------------------------------
% 输入：
%   tau    nb×N 各层各带光学厚度
%   B      nb×N 各层各带黑体通量，W/m^2
%   Ts     地表温度，K
%   emis   地表发射率，0<emis<=1
%   sigma  斯特藩-玻尔兹曼常数
%   beta   双流扩散因子
%   f_band nb×1 各带发射权重；缺省时各带等分
%
% 输出：
%   F_up        1×(N+1) 总向上长波通量，W/m^2
%   F_down      1×(N+1) 总向下长波通量，W/m^2
%   F_up_band   nb×(N+1) 分带向上通量
%   F_down_band nb×(N+1) 分带向下通量
%
% 边界与递推：
%   F_down(:,1) = 0
%   F_down(:,k+1) = Trans(:,k).*F_down(:,k) + S(:,k)
%   F_up(:,N+1) = f_band*emis*sigma*Ts^4
%                 + (1-emis)*F_down(:,N+1)
%   F_up(:,k) = Trans(:,k).*F_up(:,k+1) + S(:,k)
%
% 索引 1 为大气顶，N+1 为地表。
% -------------------------------------------------------------------------

    if nargin < 7 || isempty(f_band)
        nb0 = size(B, 1);
        f_band = ones(nb0, 1) / nb0;
    end
    if emis <= 0 || emis > 1
        error('twoStream:badEmissivity', '地表发射率应在 (0,1]。');
    end
    if beta <= 0
        error('twoStream:badBeta', 'beta 必须为正。');
    end

    tau = reshape(tau, size(B));
    [nb, N] = size(B);
    f_band = reshape(f_band, [], 1);
    if numel(f_band) ~= nb
        error('twoStream:badFraction', 'f_band 长度必须等于辐射带数 nb。');
    end
    if any(f_band < 0) || sum(f_band) <= 0
        error('twoStream:badFraction', 'f_band 必须非负且和为正。');
    end
    if abs(sum(f_band) - 1) > 1e-9
        f_band = f_band / sum(f_band);
    end

    Trans = exp(-beta .* tau);
    S = (1 - Trans) .* B;

    % 向下长波：从大气顶向下递推
    F_down_band = zeros(nb, N + 1);
    for k = 1:N
        F_down_band(:, k+1) = Trans(:, k) .* F_down_band(:, k) + S(:, k);
    end

    % 地表边界：发射 + 反射向下长波
    E_surf = (emis * sigma * Ts^4) .* f_band;
    F_up_band = zeros(nb, N + 1);
    F_up_band(:, N+1) = E_surf + (1 - emis) .* F_down_band(:, N+1);

    % 向上长波：从地表向上递推
    for k = N:-1:1
        F_up_band(:, k) = Trans(:, k) .* F_up_band(:, k+1) + S(:, k);
    end

    F_up = sum(F_up_band, 1);
    F_down = sum(F_down_band, 1);
end
