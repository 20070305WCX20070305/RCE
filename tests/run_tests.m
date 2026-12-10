%RUN_TESTS 一维 RCE 模型的最小自动化测试
%   在仓库根目录运行：run('tests/run_tests.m')

root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));

fprintf('== test grid ==\n');
[p_lev, p_center] = grid.PressureGrid(1e5, 1, 40, 1.2);
assert(all(diff(p_lev) > 0), 'p_lev 必须单调递增');
assert(abs(p_lev(1) - 1) < 1e-12 && abs(p_lev(end) - 1e5) < 1e-9, ...
    'p_lev 端点错误');
dp = diff(p_lev);
assert(abs(dp(2) / dp(1) - 1.2) < 1e-10, '几何层厚比不等于 stretch');
assert(numel(p_center) == 40, 'p_center 长度错误');
fprintf('  passed\n');

fprintf('== test planckBand ==\n');
T = 250 * ones(1, 5);
fband = [0.8 0.2];
B = radiation.planckBand(T, 5.670374419e-8, fband);
assert(isequal(size(B), [2 5]), 'planckBand 输出应为 nb×N');
assert(max(abs(sum(B, 1) - 5.670374419e-8 * T.^4)) < 1e-12, ...
    '分带 Planck 通量之和应等于 sigma*T^4');
fprintf('  passed\n');

fprintf('== test twoStream ==\n');
tau0 = zeros(2, 5);
B0 = radiation.planckBand(T, 5.670374419e-8, fband);
[Fup, Fdn] = radiation.twoStream(tau0, B0, 300, 1, 5.670374419e-8, 1.66, fband);
assert(max(abs(Fdn)) < 1e-12, 'tau=0 时向下长波应为 0');
assert(abs(Fup(end) - 5.670374419e-8 * 300^4) < 1e-9, ...
    'tau=0 时地表向上通量应等于 sigma*Ts^4');
fprintf('  passed\n');

fprintf('== test shortwave ==\n');
[Fsu, Fsd, Sabs] = radiation.shortwave(p_lev, 240, 0.2);
assert(max(abs(Fsu)) < 1e-12, '短波向上通量应为 0');
assert(abs(Fsd(1) - 240) < 1e-12, 'TOA 向下短波应为 Fabs');
assert(abs(Fsd(end) - 192) < 1e-9, '地表短波应为 (1-f_atm)*Fabs');
assert(abs(sum(Sabs) - 48) < 1e-9, '大气吸收短波总量错误');
fprintf('  passed\n');

fprintf('== test height ==\n');
z = grid.height(p_lev, 250 * ones(1, 40), 287, 9.81);
assert(numel(z) == 40, 'height 输出长度错误');
assert(all(diff(z) < 0), 'height 应随索引增大而减小');
assert(z(end) > 0, '最低层高度应为正');
fprintf('  passed\n');

fprintf('== test dichotomy ==\n');
root = numerics.dichotomy(@(x) x.^3 - 2, 1, 2, 1e-8);
assert(abs(root - 2^(1/3)) < 1e-6, '二分法求根错误');
noRoot = false;
try
    numerics.dichotomy(@(x) x.^2 + 1, 1, 2, 1e-8);
catch
    noRoot = true;
end
assert(noRoot, '无根时 dichotomy 应报错');
fprintf('  passed\n');

fprintf('== test config/constants ==\n');
cft = config.default_config();
con = constants.constant_calculation(cft, 'earth');
assert(abs(con.derived.Te - 255.03) < 0.1, '地球 Te 计算错误');
assert(abs(con.derived.Fabs - 239.88) < 0.1, '地球 Fabs 计算错误');
fprintf('  passed\n');

fprintf('== test earth RCE ==\n');
par = solver.prepare('earth');
st = solver.solveEquilibrium(par);
assert(st.converged, '地球 RCE 未收敛');
assert(abs(st.Ts - 288) < 3, '地球 Ts 偏离标定值');
assert(abs(st.OLR - st.F_abs) < 0.01, '地球 OLR 未闭合');
assert(abs(st.F_toa) < 0.01, '地球 TOA 净通量未闭合');
fprintf('  Ts=%.2f K, OLR=%.2f W/m^2, Fnet=%.4f W/m^2\n', ...
    st.Ts, st.OLR, st.F_toa);
fprintf('  passed\n');

fprintf('\nAll tests passed.\n');
