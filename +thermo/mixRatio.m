function [r, rs, vmr] = mixRatio(p, es, RH, epsilon)
%MIXRATIO 由饱和蒸气压计算饱和混合比和实际混合比
% -------------------------------------------------------------------------
% 输入：
%   p        气压，Pa，1×N
%   es       饱和蒸气压，Pa，1×N
%   RH       相对湿度，标量或 1×N
%   epsilon  Mv/M，标量
%
% 输出：
%   r        实际质量混合比，1×N，kg/kg
%   rs       饱和质量混合比，1×N，kg/kg
%   vmr      水汽体积混合比，1×N
%
% 说明：
%   当模式顶层气压很低时，RH*es 可能接近甚至超过 p，直接使用
%   r = epsilon*RH*es/(p-RH*es) 会得到非物理的大值。这里把分母
%   限制在正区间，并把混合比上限设为 rmax（默认 0.1 kg/kg）。
%   对地球低层热力学，这个上限远高于实际水汽，不影响正常结果。
% -------------------------------------------------------------------------

    rmax = 0.1;
    p = reshape(p, 1, []);
    es = reshape(es, 1, []);
    if isscalar(RH)
        RH = RH * ones(size(p));
    else
        RH = reshape(RH, 1, []);
    end

    % 饱和混合比
    es_safe = min(max(es, 0), 0.99 * p);
    rs = epsilon .* es_safe ./ max(p - es_safe, 1e-12);
    rs = min(max(rs, 0), rmax);

    % 实际混合比
    e = RH .* es;
    e = min(max(e, 0), 0.99 * p);
    r = epsilon .* e ./ max(p - e, 1e-12);
    r = min(max(r, 0), rmax);
    r = min(r, rs);   % 不超过饱和值

    vmr = r ./ epsilon;
end
