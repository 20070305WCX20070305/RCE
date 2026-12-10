function st = solveEquilibrium(par)
%SOLVEEQUILIBRIUM 一维辐射—对流平衡主求解器
% -------------------------------------------------------------------------
% 输入 par（由 solver.prepare 生成）：
%   phys, planet, derived, grid, radiation, convection, numerics
%
% 输出 st：
%   p_lev, p_center, z_center, z_lev, T, Ts, es, r, rs, vmr, q, tau, B,
%   F_lw_up, F_lw_down, F_sw_up, F_sw_down, F_up, F_down, S_abs,
%   OLR, F_toa, F_abs, converged, iter, residual, block_days, adjInfo
%
% 方法：
%   用 ode15s 在若干“时间块”内积分辐射加热方程，每个时间块结束后
%   做一次对流调整，并由地表能量平衡诊断 Ts。相比显式大步长，ode15s
%   能处理顶部薄层造成的刚性，适合这种一维辐射—对流问题。
% -------------------------------------------------------------------------

    if nargin < 1 || isempty(par)
        error('solveEquilibrium:notEnoughInputs', '需要 solver.prepare 生成的 par。');
    end

    N = par.grid.N;
    [p_lev, p_center] = grid.PressureGrid(par.grid.ps, par.grid.ptop, ...
        N, par.grid.stretch);
    p_lev = reshape(p_lev, 1, []);
    p_center = reshape(p_center, 1, []);

    % ---- 时间块与 ODE 选项 ----
    blockDays = get_opt(par.numerics, 'block_days', 10);
    maxBlocks = get_opt(par.numerics, 'maxBlocks', ...
        min(max(par.numerics.maxIter, 1), 200));
    relTol = get_opt(par.numerics, 'ode_reltol', 1e-4);
    absTol = get_opt(par.numerics, 'ode_abstol', 1e-4);
    if blockDays <= 0 || maxBlocks < 1
        error('solveEquilibrium:badNumerics', 'block_days/maxBlocks 不合法。');
    end
    opts = odeset('RelTol', relTol, 'AbsTol', absTol);

    % ---- 初值 ----
    initTs = get_opt(par.numerics, 'init_Ts', par.derived.Te);
    if initTs > 0 && abs(initTs - par.derived.Te) > 1e-9
        % 以 initTs 为地表温度的干绝热剖面，并与等温 Te 取较大值，
        % 避免顶层绝热温度过低。对流调整会把不稳定层拉回绝热/湿绝热。
        theta_s = initTs * (par.derived.p0 / par.grid.ps)^par.planet.kappa;
        T_adi = theta_s * (p_center / par.derived.p0).^par.planet.kappa;
        T = max(T_adi, par.derived.Te);
    else
        T = par.derived.Te * ones(1, N);
    end
    Ts = initTs;

    converged = false;
    iter = 0;
    res = struct('dT', Inf, 'dTs', Inf, 'dF', Inf);
    adjInfo = struct('iter', 0, 'maxDelta', Inf, 'adjusted', false, 'mode', 'none');
    diag = solver.diagnoseState(T, Ts, par, p_lev, p_center);

    hist = struct('iter', [], 'days', [], 'Ts', [], 'OLR', [], ...
        'Fnet', [], 'dT', [], 'dTs', [], 'dF', [], 'maxdTdt', [], ...
        'Ttop', [], 'Tbot', [], 'adjIter', []);

    for iter = 1:maxBlocks
        T_old = T;
        Ts_old = Ts;

        % ---- 1. 辐射时间积分 ----
        rhs = @(t, y) solver.tendency(reshape(y, 1, []), par, ...
            p_lev, p_center).';
        try
            [~, Tout] = ode15s(rhs, [0, blockDays * 86400], T(:), opts);
        catch err
            error('solveEquilibrium:odeFailed', ...
                'ode15s 在时间块 %d 失败：%s', iter, err.message);
        end
        T = reshape(Tout(end, :), 1, []);
        if any(~isfinite(T))
            error('solveEquilibrium:nonFiniteT', 'ode15s 返回了非有限温度。');
        end
        T = max(T, 1);

        % ---- 2. 对流调整 ----
        d0 = solver.diagnoseState(T, Ts, par, p_lev, p_center);
        [T, adjInfo] = convection.adjust(T, p_center, p_lev, ...
            d0.r, d0.es, par);

        % ---- 3. 地表能量平衡（Ts 诊断）----
        dTmp = solver.diagnoseState(T, Ts, par, p_lev, p_center);
        [Ts_new, ~, ~] = solver.surfaceBalance( ...
            dTmp.F_lw_down(end), dTmp.F_sw_down(end), ...
            par.planet.emis, par.phys.sigma);

        % ---- 4. 用新的 Ts 重算通量并检查收敛 ----
        diag = solver.diagnoseState(T, Ts_new, par, p_lev, p_center);
        [ok, res] = solver.convergence(T, T_old, Ts_new, Ts_old, ...
            diag.F_toa, par);
        Ts = Ts_new;

        hist.iter(end+1) = iter;
        hist.days(end+1) = iter * blockDays;
        hist.Ts(end+1) = Ts;
        hist.OLR(end+1) = diag.F_lw_up(1);
        hist.Fnet(end+1) = diag.F_toa;
        hist.dT(end+1) = res.dT;
        hist.dTs(end+1) = res.dTs;
        hist.dF(end+1) = res.dF;
        hist.maxdTdt(end+1) = max(abs(diag.dTdt));
        hist.Ttop(end+1) = T(1);
        hist.Tbot(end+1) = T(end);
        hist.adjIter(end+1) = adjInfo.iter;

        if ok
            converged = true;
            break
        end
    end

    if ~converged
        warning('solveEquilibrium:notConverged', ...
            '达到最大时间块数 %d 仍未完全收敛（dT=%.3e K, dTs=%.3e K, dF=%.3e W/m^2）。', ...
            maxBlocks, res.dT, res.dTs, res.dF);
    end

    % 最终诊断（确保输出与最终 T/Ts 一致）
    diag = solver.diagnoseState(T, Ts, par, p_lev, p_center);
    [z_center, z_lev] = grid.height(p_lev, T, par.planet.Rs, par.planet.g);

    % ---- 组装输出 ----
    st = struct();
    st.planet = par.name;
    st.p_lev = p_lev;
    st.p_center = p_center;
    st.z_center = z_center;
    st.z_lev = z_lev;
    st.T = T;
    st.Ts = Ts;
    st.es = diag.es;
    st.r = diag.r;
    st.rs = diag.rs;
    st.vmr = diag.vmr;
    st.q = diag.q;
    st.tau = diag.tau;
    st.B = diag.B;

    st.F_lw_up = diag.F_lw_up;
    st.F_lw_down = diag.F_lw_down;
    st.F_sw_up = diag.F_sw_up;
    st.F_sw_down = diag.F_sw_down;
    st.F_up = diag.F_up;
    st.F_down = diag.F_down;
    st.S_abs = diag.S_abs;

    st.OLR = diag.F_lw_up(1);
    st.F_toa = diag.F_toa;
    st.F_abs = par.derived.Fabs;
    st.Te = par.derived.Te;

    st.converged = converged;
    st.iter = iter;
    st.days = iter * blockDays;
    st.block_days = blockDays;
    st.residual = res;
    st.adjInfo = adjInfo;
    st.history = hist;
    st.par = par;
end

% =========================================================================
% 局部函数
% =========================================================================

function v = get_opt(s, name, default)
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = default;
    end
end
