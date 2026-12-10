function par = prepare(planetName, override)
%PREPARE 组装一维 RCE 求解器所需的参数结构
% -------------------------------------------------------------------------
% 用法：
%   par = solver.prepare('earth');
%   par = solver.prepare('earth', struct('radiation', struct('kappa', 0.1)));
%
% 输出 par 字段：
%   name, phys, planet, derived, grid, radiation, convection, numerics
% -------------------------------------------------------------------------

    if nargin < 1 || isempty(planetName)
        planetName = 'earth';
    end
    if nargin < 2 || isempty(override)
        override = struct();
    end
    planetName = lower(planetName);

    % 用 override 构造该行星的配置块，并同步到注册表，保证 constants
    % 使用的是覆盖后的 physical 参数。
    cft = config.default_config();
    blk = config.default_config(planetName, override);
    cft.(planetName) = blk;

    con = constants.constant_cauculation(cft, planetName);
    if con.state ~= 0
        error('prepare:constants', '常数计算状态异常（state=%d）。', con.state);
    end

    par = struct();
    par.name = planetName;
    par.phys = con.phys;
    par.planet = con.planet;
    par.derived = con.derived;
    par.grid = blk.grid;
    par.radiation = blk.radiation;
    par.convection = blk.convection;
    par.numerics = blk.numerics;

    % ---- 辐射字段缺省值 ----
    if ~isfield(par.radiation, 'sw_fatm') || isempty(par.radiation.sw_fatm)
        par.radiation.sw_fatm = 0;
    end
    if ~isfield(par.radiation, 'sw_profile')
        par.radiation.sw_profile = [];
    end
    if ~isfield(par.radiation, 'q_aborber') || isempty(par.radiation.q_aborber)
        par.radiation.q_aborber = 0;
    end
    if ~isfield(par.radiation, 'kappa') || isempty(par.radiation.kappa)
        par.radiation.kappa = 0;
    end

    par.radiation.fband = reshape(par.radiation.fband, 1, []);
    if numel(par.radiation.fband) ~= par.radiation.nb
        error('prepare:badFband', 'fband 长度必须等于 nb。');
    end
    if any(par.radiation.fband < 0) || abs(sum(par.radiation.fband) - 1) > 1e-9
        error('prepare:badFband', 'fband 必须非负且和为 1。');
    end
    if par.radiation.sw_fatm < 0 || par.radiation.sw_fatm > 1
        error('prepare:badSwFatm', 'sw_fatm 应在 [0,1]。');
    end

    % 零光学厚度时关闭大气短波吸收，避免“只加热不发射”的非物理累积
    if all(par.radiation.kappa(:) == 0)
        if par.radiation.sw_fatm > 0
            warning('prepare:zeroKappa', ...
                'kappa=0：已把 sw_fatm 置 0，避免大气短波能量无法辐射出去。');
        end
        par.radiation.sw_fatm = 0;
    end

    % ---- 数值字段缺省值 ----
    defaults = struct( ...
        'dt0', 600, 'dt_target', 0.3, 'beta', 1.66, ...
        'betaStep', 0.4, 'dtmin', 60, 'dtmax', 7200, ...
        'block_days', 10, 'maxBlocks', 200, ...
        'ode_reltol', 1e-4, 'ode_abstol', 1e-4, ...
        'dT_tol', 1e-3, 'F_tol', 1e-3, 'Ts_tol', 1e-3, ...
        'maxIter', 1e4, 'p0', 1e5);
    f = fieldnames(defaults);
    for k = 1:numel(f)
        if ~isfield(par.numerics, f{k}) || isempty(par.numerics.(f{k}))
            par.numerics.(f{k}) = defaults.(f{k});
        end
    end

    % 对流迭代次数至少给足，避免干/湿调整一次不够
    if ~isfield(par.convection, 'maxIter') || isempty(par.convection.maxIter)
        par.convection.maxIter = 10;
    end
    par.convection.maxIter = max(5, round(par.convection.maxIter));

    % 初值表面温度：可用 override 指定；否则按行星给一个粗略估计，
    % 以缩短深大气（特别是金星）的升温时间。
    if ~isfield(par.numerics, 'init_Ts') || isempty(par.numerics.init_Ts) ...
            || par.numerics.init_Ts <= 0
        switch planetName
            case 'earth', par.numerics.init_Ts = 288;
            case 'mars',  par.numerics.init_Ts = 220;
            case 'venus', par.numerics.init_Ts = 700;
            case 'titan', par.numerics.init_Ts = 100;
            otherwise,    par.numerics.init_Ts = par.derived.Te;
        end
    end
end
