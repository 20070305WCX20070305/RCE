function B = planckBand(T, sigma, f_band)
%PLANCKBAND 分带黑体半球通量
% -------------------------------------------------------------------------
% 输入：
%   T       1×N 温度，K
%   sigma   斯特藩-玻尔兹曼常数，W/(m^2 K^4)
%   f_band  1×nb 或 nb×1 各带发射权重，sum(f_band)=1
%
% 输出：
%   B       nb×N 分带黑体通量，W/m^2
%
% 说明：
%   若把各带相加，sum(B,1) = sigma*T.^4。
% -------------------------------------------------------------------------

    T = reshape(T, 1, []);
    f_band = reshape(f_band, [], 1);

    if isempty(T)
        B = zeros(numel(f_band), 0);
        return
    end
    if any(T <= 0)
        error('planckBand:badTemperature', '温度必须为正值。');
    end
    if any(f_band < 0)
        error('planckBand:badFraction', 'f_band 不能为负。');
    end

    B = sigma .* (f_band * T.^4);
end
