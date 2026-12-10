function results = compare(planets, overrides, doPlot)
%COMPARE 比较多个行星/参数组的 RCE 结果
% -------------------------------------------------------------------------
% 用法：
%   compare                            % 默认 earth/mars/venus/titan
%   compare({'earth','mars'})          % 指定行星
%   compare({'earth','earth'}, {ov1,ov2})  % 同一行星不同参数
%
% overrides 为与 planets 等长的 cell，每个元素是 solver.prepare 的
% override 结构；省略时全部使用默认配置。
% -------------------------------------------------------------------------

    if nargin < 1 || isempty(planets)
        planets = {'earth', 'mars', 'venus', 'titan'};
    end
    if ischar(planets)
        planets = {planets};
    end
    n = numel(planets);
    if nargin < 2 || isempty(overrides)
        overrides = repmat({struct()}, 1, n);
    elseif isstruct(overrides)
        if numel(overrides) == 1
            overrides = repmat({overrides}, 1, n);
        else
            overrides = num2cell(overrides);
        end
    elseif ~iscell(overrides)
        overrides = {overrides};
    end
    if numel(overrides) ~= n
        error('compare:badOverrides', 'overrides 的长度必须与 planets 相同。');
    end
    if nargin < 3 || isempty(doPlot)
        doPlot = true;
    end

    results = cell(1, n);
    fprintf('\n%-8s %8s %8s %8s %8s %10s %8s\n', ...
        'planet', 'Ts(K)', 'Te(K)', 'OLR', 'Fnet', 'days', 'conv');
    fprintf('%s\n', repmat('-', 1, 66));

    for k = 1:n
        name = lower(planets{k});
        fprintf('running %s ...\n', name);
        try
            par = solver.prepare(name, overrides{k});
            st = solver.solveEquilibrium(par);
            results{k} = st;
            fprintf('%-8s %8.2f %8.2f %8.2f %8.3f %10.0f %8d\n', ...
                name, st.Ts, st.Te, st.OLR, st.F_toa, st.days, st.converged);
        catch err
            fprintf('%-8s FAILED: %s\n', name, err.message);
            results{k} = [];
        end
    end

    if doPlot && any(~cellfun(@isempty, results))
        io.plotComparison(results, fullfile(pwd, 'output', 'compare_profiles.png'));
    end
end
