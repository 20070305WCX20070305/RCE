function con = constant_cauculation(cft, name)
%CONSTANT_CAUCULATION 计算物理常数与行星派生量
% -------------------------------------------------------------------------
% 用法：
%   cft = config.default_config();          % 整张行星注册表
%   con = constants.constant_cauculation(cft, 'earth');
%
%   blk = config.default_config('earth');    % 单颗行星配置块
%   con = constants.constant_cauculation(blk, 'earth');   % 也支持
%
% 输出 con：
%   con.state     0 正常
%   con.phys      普适常数 c/h/kB/NA/R/sigma/G/pi
%   con.planet    行星独立量 + 派生量 g/Rs/Rv/epsilon/cv/kappa/Gamma_d
%   con.derived   Te/Fabs/p0/beta
% -------------------------------------------------------------------------

    if nargin < 2 || isempty(name)
        error('constant_cauculation:badName', '需要指定行星名称。');
    end
    name = lower(name);
    validNames = {'earth', 'mars', 'venus', 'titan'};
    if ~ismember(name, validNames)
        error('constant_cauculation:unknownPlanet', ...
            '无效的行星名称：%s', name);
    end

    % 兼容两种输入：整张注册表，或单颗行星配置块
    if isfield(cft, 'physical') && isfield(cft, 'grid')
        blk = cft;
    elseif isfield(cft, name)
        blk = cft.(name);
    else
        error('constant_cauculation:badConfig', ...
            '输入既不是单颗行星配置块，也不包含字段 %s。', name);
    end
    if ~isfield(blk, 'physical') || ~isfield(blk, 'numerics')
        error('constant_cauculation:badConfig', ...
            '配置块缺少 physical 或 numerics 字段。');
    end

    con = struct('state', 0);

    % 物理学常数部分
    con.phys = struct( ...
        'c',     299792458, ...
        'h',     6.62607015e-34, ...
        'kB',    1.380649e-23, ...
        'NA',    6.02214076e23, ...
        'G',     6.67430e-11, ...
        'pi',    pi);
    con.phys.R = con.phys.kB * con.phys.NA;
    con.phys.sigma = 2 * pi^5 * con.phys.kB^4 / ...
        (15 * con.phys.h^3 * con.phys.c^2);

    % 行星独立量与派生量
    con.planet = blk.physical;
    con.planet.g = con.phys.G * con.planet.Mp / con.planet.Rp^2;
    con.planet.Rv = con.phys.R / con.planet.Mv;
    con.planet.Rs = con.phys.R / con.planet.M;
    con.planet.epsilon = con.planet.Mv / con.planet.M;
    con.planet.cv = con.planet.cp - con.planet.Rs;
    con.planet.kappa = con.planet.Rs / con.planet.cp;
    con.planet.Gamma_d = con.planet.g / con.planet.cp;

    % 派生量
    con.derived.Te = ((1 - con.planet.alpha) * con.planet.S0 / ...
        (4 * con.phys.sigma))^(1/4);
    con.derived.Fabs = (1 - con.planet.alpha) * con.planet.S0 / 4;
    con.derived.p0 = blk.numerics.p0;
    con.derived.beta = blk.numerics.beta;
end
