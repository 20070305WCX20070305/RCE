function st = main(planetName, override, doPlot, doSave)
%MAIN 一维辐射—对流平衡模型入口
% -------------------------------------------------------------------------
% 用法：
%   main                       % 地球，默认配置
%   main('mars')               % 指定行星
%   main('earth', override)    % 局部覆盖配置
%   st = main(...)             % 返回结果结构
%
% override 是嵌套结构，例如：
%   ov = struct('radiation', struct('kappa', 0.05));
%   main('earth', ov);
% -------------------------------------------------------------------------

    if nargin < 1 || isempty(planetName)
        planetName = 'earth';
    end
    if nargin < 2 || isempty(override)
        override = struct();
    end
    if nargin < 3 || isempty(doPlot)
        doPlot = true;
    end
    if nargin < 4 || isempty(doSave)
        doSave = true;
    end

    fprintf('Preparing %s ...\n', lower(planetName));
    par = solver.prepare(planetName, override);

    fprintf('Solving RCE (block = %.1f day, max %d blocks) ...\n', ...
        par.numerics.block_days, par.numerics.maxBlocks);
    t0 = tic;
    st = solver.solveEquilibrium(par);
    elapsed = toc(t0);

    fprintf('\n===== %s RCE result =====\n', upper(st.planet));
    fprintf('converged : %d\n', st.converged);
    fprintf('blocks    : %d (%.0f days)\n', st.iter, st.days);
    fprintf('Ts        : %.2f K\n', st.Ts);
    fprintf('Te        : %.2f K\n', st.Te);
    fprintf('OLR       : %.2f W/m^2\n', st.OLR);
    fprintf('F_abs     : %.2f W/m^2\n', st.F_abs);
    fprintf('F_TOA,net : %.4f W/m^2\n', st.F_toa);
    fprintf('dT/dTs/dF : %.2e K / %.2e K / %.2e W/m^2\n', ...
        st.residual.dT, st.residual.dTs, st.residual.dF);
    fprintf('elapsed   : %.1f s\n', elapsed);

    if doSave
        files = io.saveResult(st, fullfile(pwd, 'output'), [st.planet '_rce']);
        fprintf('saved     : %s\n', files.mat);
        fprintf('saved     : %s\n', files.csv);
    end
    if doPlot
        figFile = fullfile(pwd, 'output', [st.planet '_profile.png']);
        io.plotProfile(st, figFile);
        fprintf('figure    : %s\n', figFile);
    end
end
