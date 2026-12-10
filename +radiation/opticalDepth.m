function tau = opticalDepth(p_lev, kappa, q, g)
%OPTICALDEPTH 由气压厚度和吸收体混合比计算光学厚度
% -------------------------------------------------------------------------
% 输入：
%   p_lev  1×(N+1) 层界气压，Pa，自顶向下递增
%   kappa  标量或 nb×1 质量吸收系数，m^2/kg
%   q      nb×N 吸收体质量混合比，kg/kg
%   g      重力加速度，m/s^2
%
% 输出：
%   tau    nb×N 各层各带光学厚度，无量纲
%
% 公式：
%   tau(i,k) = kappa(i) * q(i,k) * (p_lev(k+1)-p_lev(k)) / g
% -------------------------------------------------------------------------

    p_lev = reshape(p_lev, 1, []);
    N = numel(p_lev) - 1;
    if N < 1
        error('opticalDepth:badPressure', 'p_lev 至少需要两个元素。');
    end

    q = reshape(q, [], N);
    nb = size(q, 1);
    kappa = reshape(kappa, [], 1);
    if numel(kappa) ~= 1 && numel(kappa) ~= nb
        error('opticalDepth:badKappa', ...
            'kappa 必须是标量，或长度等于辐射带数 nb。');
    end
    if any(q(:) < 0)
        q = max(q, 0);
    end

    deltap = diff(p_lev);
    tau = kappa .* q .* (deltap ./ g);
    tau = max(tau, 0);
end
