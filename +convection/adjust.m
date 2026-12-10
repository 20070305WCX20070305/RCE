function [T, info] = adjust(T, p_center, p_lev, r, es, par)
%ADJUST 对流调整总入口（干对流或湿对流）
% -------------------------------------------------------------------------
% 输入：
%   T         1×N 层中心温度，K
%   p_center  1×N 层中心气压，Pa
%   p_lev     1×(N+1) 层界气压，Pa
%   r         1×N 当前混合比，kg/kg
%   es        1×N 当前饱和蒸气压，Pa
%   par       参数结构，需包含 planet / convection / derived
%
% 输出：
%   T         调整后的温度，1×N
%   info      诊断信息：iter、maxDelta、adjusted、mode
%
% 说明：
%   - 干对流：反复调用 d_adjust，直到层间位温差不超过 critical_point；
%   - 湿对流：调用 moistAdjust，用相当位温做分段调整；
%   - 两种方案均限制最大迭代次数，避免死循环。
% -------------------------------------------------------------------------

    if nargin < 6
        error('adjust:notEnoughInputs', '需要 T、p_center、p_lev、r、es、par。');
    end

    T = reshape(T, 1, []);
    p_center = reshape(p_center, 1, []);
    p_lev = reshape(p_lev, 1, []);
    r = reshape(r, 1, []);
    es = reshape(es, 1, []);

    c = par.convection;
    if ~isfield(c, 'maxIter') || isempty(c.maxIter)
        c.maxIter = 10;
    end
    maxIter = max(1, round(c.maxIter));
    criticalPoint = c.critical_point;

    info = struct('iter', 0, 'maxDelta', Inf, 'adjusted', false, 'mode', 'none');

    if isfield(c, 'moist') && c.moist
        [T, info] = moistAdjust(T, p_center, p_lev, par, maxIter, criticalPoint);
    else
        [T, info] = dryAdjustLoop(T, p_center, p_lev, r, es, par, maxIter, criticalPoint);
    end
end

% =========================================================================
% 干对流：反复调用单次调整
% =========================================================================

function [T, info] = dryAdjustLoop(T, p_center, p_lev, r, es, par, maxIter, criticalPoint)
    T0 = T;
    maxDelta = Inf;
    iter = 0;

    for iter = 1:maxIter
        T = convection.d_adjust(T, p_center, p_lev, r, es, ...
            par.planet.epsilon, par.planet.L, par.planet.cp, ...
            par.planet.Rs, par.planet.kappa, par.convection.Gamma_c, ...
            par.derived.p0, par.planet.g, criticalPoint);

        theta = thermo.PotentialTem(T, p_center, par.planet.kappa, par.derived.p0);
        maxDelta = max(theta(2:end) - theta(1:end-1));
        if maxDelta <= criticalPoint
            break
        end
    end

    info = struct();
    info.iter = iter;
    info.maxDelta = maxDelta;
    info.adjusted = any(abs(T - T0) > 1e-12);
    info.mode = 'dry';
end

% =========================================================================
% 湿对流：按相当位温分段调整
% =========================================================================

function [T, info] = moistAdjust(T, p_center, p_lev, par, maxIter, criticalPoint)
    T0 = T;
    maxDelta = Inf;
    iter = 0;

    dm = diff(p_lev) / par.planet.g;
    for iter = 1:maxIter
        T_before = T;
        [thetae, ~, ~] = thetaEProfile(T, p_center, par);
        delta = thetae(2:end) - thetae(1:end-1);
        maxDelta = max(delta);

        if maxDelta <= criticalPoint
            break
        end

        idx = find(delta > criticalPoint);
        segs = consecutiveSegments(idx);

        for s = 1:size(segs, 1)
            k1 = segs(s, 1);
            k2 = segs(s, 2) + 1;
            w = dm(k1:k2);
            target = sum(thetae(k1:k2) .* w) / sum(w);

            for k = k1:k2
                T(k) = solveThetaE(target, p_center(k), T(k), par);
            end
        end

        % 相当位温调整不严格等于焓守恒。这里加一个全层均匀
        % 温度修正，使柱质量加权 cp*T 在本次调整前后保持不变，
        % 避免对流过程凭空产生/删除能量。
        dE = sum((T_before - T) .* dm) / sum(dm);
        T = T + dE;
    end

    info = struct();
    info.iter = iter;
    info.maxDelta = maxDelta;
    info.adjusted = any(abs(T - T0) > 1e-12);
    info.mode = 'moist';
end

function [thetae, theta, r] = thetaEProfile(T, p, par)
    [es, ~] = thermo.satVaporPressure(T, par.planet.e0, par.planet.T0, ...
        par.planet.L, par.planet.Rv);
    [r, ~, ~] = thermo.mixRatio(p, es, par.planet.RH, par.planet.epsilon);
    theta = thermo.PotentialTem(T, p, par.planet.kappa, par.derived.p0);
    thetae = thermo.equPotentaiTem(theta, r, T, par.planet.L, par.planet.cp);
end

function T = solveThetaE(target, p, Tguess, par)
% 对给定气压求 T，使 theta_e(T,p,r(T)) = target。
    f = @(x) thetaEAtT(x, p, par) - target;

    lo = max(1, 0.6 * Tguess);
    hi = max(1.4 * Tguess, lo + 1);
    flo = f(lo);
    fhi = f(hi);

    % 扩张区间，保证异号
    for k = 1:30
        if flo <= 0 && fhi >= 0
            break
        end
        if flo > 0
            lo = max(1, 0.5 * lo);
            flo = f(lo);
        end
        if fhi < 0
            hi = 2 * hi;
            fhi = f(hi);
        end
    end
    if flo > 0 || fhi < 0
        error('adjust:thetaERoot', ...
            '无法为 theta_e=%.6g, p=%.6g 找到温度区间。', target, p);
    end

    T = numerics.dichotomy(f, lo, hi, 1e-6, 100);
end

function val = thetaEAtT(T, p, par)
    [es, ~] = thermo.satVaporPressure(T, par.planet.e0, par.planet.T0, ...
        par.planet.L, par.planet.Rv);
    [r, ~, ~] = thermo.mixRatio(p, es, par.planet.RH, par.planet.epsilon);
    theta = thermo.PotentialTem(T, p, par.planet.kappa, par.derived.p0);
    val = thermo.equPotentaiTem(theta, r, T, par.planet.L, par.planet.cp);
end

function segs = consecutiveSegments(idx)
    n = numel(idx);
    if n == 0
        segs = zeros(0, 2);
        return
    end
    segs = zeros(n, 2);
    k = 0;
    startIdx = 1;
    for i = 1:n
        if i == n || idx(i+1) ~= idx(i) + 1
            k = k + 1;
            segs(k, :) = [idx(startIdx), idx(i)];
            startIdx = i + 1;
        end
    end
    segs = segs(1:k, :);
end
