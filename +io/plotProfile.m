function fig = plotProfile(st, outFile)
%PLOTPROFILE 绘制温度、湿度和辐射通量剖面
% -------------------------------------------------------------------------
% 用法：
%   io.plotProfile(st)
%   io.plotProfile(st, 'output/earth_profile.png')
% -------------------------------------------------------------------------

    if nargin < 2
        outFile = '';
    end

    zkm = st.z_center / 1000;
    zlev = st.z_lev / 1000;

    fig = figure('Color', 'w', 'Position', [100 100 1100 760]);

    subplot(2, 2, 1);
    plot(st.T, zkm, 'LineWidth', 1.8); hold on;
    plot(st.Ts, 0, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
    yline(0, 'k--');
    xlabel('Temperature (K)');
    ylabel('Height (km)');
    title(sprintf('%s: T profile, Ts = %.1f K', st.planet, st.Ts));
    legend('T', 'T_s', 'Location', 'best');
    grid on;

    subplot(2, 2, 2);
    plot(st.r * 1000, zkm, 'LineWidth', 1.8); hold on;
    plot(st.rs * 1000, zkm, '--', 'LineWidth', 1.2);
    plot(st.q(1, :) * 1000, zkm, '-.', 'LineWidth', 1.2);
    xlabel('Mixing ratio (g/kg)');
    ylabel('Height (km)');
    title('Water/condensable and absorber profile');
    legend('r', 'r_s', 'q (band 1)', 'Location', 'best');
    grid on;

    subplot(2, 2, 3);
    plot(st.F_up, zlev, 'LineWidth', 1.8); hold on;
    plot(st.F_down, zlev, 'LineWidth', 1.8);
    xlabel('Flux (W/m^2)');
    ylabel('Height (km)');
    title('Upward / downward total flux');
    legend('F_{up}', 'F_{down}', 'Location', 'best');
    grid on;

    subplot(2, 2, 4);
    plot(st.F_lw_up, zlev, 'LineWidth', 1.8); hold on;
    plot(st.F_lw_down, zlev, 'LineWidth', 1.8);
    plot(st.F_sw_down, zlev, '--', 'LineWidth', 1.2);
    xlabel('Flux (W/m^2)');
    ylabel('Height (km)');
    title('Longwave and shortwave components');
    legend('LW up', 'LW down', 'SW down', 'Location', 'best');
    grid on;

    sgtitle(sprintf('%s RCE: Ts=%.2f K, OLR=%.2f W/m^2, F_{TOA}=%.3f W/m^2', ...
        st.planet, st.Ts, st.OLR, st.F_toa));

    if ~isempty(outFile)
        outDir = fileparts(outFile);
        if ~isempty(outDir) && ~exist(outDir, 'dir')
            mkdir(outDir);
        end
        exportgraphics(fig, outFile, 'Resolution', 150);
    end
end
