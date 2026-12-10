function d = diagnoseState(T, Ts, par, p_lev, p_center)
%DIAGNOSESTATE 给定温度剖面和地表温度，诊断辐射、湿度和加热率
% -------------------------------------------------------------------------
% 输入：
%   T         1×N 层中心温度，K
%   Ts        地表温度，K
%   par       solver.prepare 生成的参数结构
%   p_lev     1×(N+1) 层界气压
%   p_center  1×N 层中心气压
%
% 输出 d：es, des_dT, r, rs, vmr, q, tau, B,
%         F_lw_up, F_lw_down, F_sw_up, F_sw_down,
%         F_up, F_down, S_abs, dTdt, F_toa
% -------------------------------------------------------------------------

    T = reshape(T, 1, []);
    [es, des_dT] = thermo.satVaporPressure(T, par.planet.e0, ...
        par.planet.T0, par.planet.L, par.planet.Rv);
    [r, rs, vmr] = thermo.mixRatio(p_center, es, par.planet.RH, ...
        par.planet.epsilon);

    q = build_q(r, par.radiation.q_aborber, par.radiation.nb);
    tau = radiation.opticalDepth(p_lev, par.radiation.kappa, q, par.planet.g);
    B = radiation.planckBand(T, par.phys.sigma, par.radiation.fband);

    [F_lw_up, F_lw_down] = radiation.twoStream(tau, B, Ts, ...
        par.planet.emis, par.phys.sigma, par.numerics.beta, ...
        par.radiation.fband);
    [F_sw_up, F_sw_down, S_abs] = radiation.shortwave(p_lev, ...
        par.derived.Fabs, par.radiation.sw_fatm, par.radiation.sw_profile);

    F_up = F_lw_up + F_sw_up;
    F_down = F_lw_down + F_sw_down;
    dTdt = radiation.heatingRate(F_up, F_down, p_lev, ...
        par.planet.g, par.planet.cp);

    d = struct();
    d.es = es;
    d.des_dT = des_dT;
    d.r = r;
    d.rs = rs;
    d.vmr = vmr;
    d.q = q;
    d.tau = tau;
    d.B = B;
    d.F_lw_up = F_lw_up;
    d.F_lw_down = F_lw_down;
    d.F_sw_up = F_sw_up;
    d.F_sw_down = F_sw_down;
    d.F_up = F_up;
    d.F_down = F_down;
    d.S_abs = S_abs;
    d.dTdt = dTdt;
    d.F_toa = F_up(1) - F_down(1);
end

function q = build_q(r, q_aborber, nb)
    r = reshape(r, 1, []);
    if isempty(q_aborber)
        bg = zeros(nb, 1);
    elseif isscalar(q_aborber)
        bg = q_aborber * ones(nb, 1);
    else
        bg = reshape(q_aborber, nb, 1);
    end
    bg = max(bg, 0);
    q = ones(nb, 1) * r + bg * ones(1, numel(r));
    q = max(q, 0);
end
