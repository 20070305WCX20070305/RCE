function files = saveResult(st, outDir, prefix)
%SAVERESULT 保存 RCE 结果到 .mat 和 CSV
% -------------------------------------------------------------------------
% 用法：
%   io.saveResult(st)                         % 默认 output/<planet>_rce
%   io.saveResult(st, 'output', 'earth_case')
%
% 输出 files：struct，包含 mat 和 csv 路径。
% -------------------------------------------------------------------------

    if nargin < 2 || isempty(outDir)
        outDir = fullfile(pwd, 'output');
    end
    if nargin < 3 || isempty(prefix)
        prefix = [st.planet '_rce'];
    end
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    matFile = fullfile(outDir, [prefix '.mat']);
    csvFile = fullfile(outDir, [prefix '_profile.csv']);

    save(matFile, 'st');

    % CSV：层中心剖面
    tableData = [ ...
        st.p_center(:), ...
        st.z_center(:), ...
        st.T(:), ...
        st.r(:), ...
        st.rs(:), ...
        st.q(1, :)', ...
        st.F_up(1:end-1)', ...
        st.F_down(1:end-1)'];
    header = {'p_Pa','z_m','T_K','r_kgkg','rs_kgkg','q_band1_kgkg','Fup_Wm2','Fdown_Wm2'};
    writecell(header, csvFile);
    writematrix(tableData, csvFile, 'WriteMode', 'append');

    files = struct('mat', matFile, 'csv', csvFile);
end
