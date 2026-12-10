function fig = plotComparison(results, outFile)
%PLOTCOMPARISON 绘制多个 RCE 结果的温度剖面
% -------------------------------------------------------------------------
% 输入 results：cell，每个元素是 solver.solveEquilibrium 的输出结构。
% -------------------------------------------------------------------------

    if nargin < 2
        outFile = '';
    end
    results = results(~cellfun(@isempty, results));
    if isempty(results)
        error('plotComparison:empty', 'results 中没有可用结果。');
    end

    fig = figure('Color', 'w', 'Position', [100 100 900 650]);
    hold on;

    legendEntries = cell(1, numel(results));
    for k = 1:numel(results)
        st = results{k};
        if isempty(st)
            continue
        end
        plot(st.T, st.z_center / 1000, 'LineWidth', 1.8);
        legendEntries{k} = sprintf('%s (Ts=%.1f K)', st.planet, st.Ts);
    end
    xlabel('Temperature (K)');
    ylabel('Height (km)');
    title('RCE temperature profiles');
    grid on;
    legend(legendEntries, 'Location', 'best');

    if ~isempty(outFile)
        outDir = fileparts(outFile);
        if ~isempty(outDir) && ~exist(outDir, 'dir')
            mkdir(outDir);
        end
        exportgraphics(fig, outFile, 'Resolution', 150);
    end
end
