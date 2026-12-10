function root = dichotomy(func, a0, b0, tol, maxIter)
%DICHOTOMY 二分法求单调递增函数的根
% -------------------------------------------------------------------------
% 输入：
%   func     函数句柄，要求在本问题范围内单调递增
%   a0, b0   两个初始猜测
%   tol      残差/区间容差，默认 1e-8
%   maxIter  最大迭代次数，默认 200
%
% 输出：
%   root     根
%
% 行为：
%   1) 若两端异号，直接在区间内二分；
%   2) 若同号，从较接近零的一端沿正确方向几何扩张，直到找到异号点；
%   3) 找不到根、函数值非有限或达到最大迭代次数时显式报错。
% -------------------------------------------------------------------------

    if nargin < 4 || isempty(tol)
        tol = 1e-8;
    end
    if nargin < 5 || isempty(maxIter)
        maxIter = 200;
    end
    if ~isa(func, 'function_handle')
        error('dichotomy:badFunction', 'func 必须是函数句柄。');
    end
    if ~isscalar(tol) || tol <= 0
        error('dichotomy:badTolerance', 'tol 必须为正标量。');
    end
    if ~isscalar(maxIter) || maxIter < 1 || maxIter ~= fix(maxIter)
        error('dichotomy:badMaxIter', 'maxIter 必须为正整数。');
    end

    fa = func(a0);
    fb = func(b0);
    check_value(fa);
    check_value(fb);

    if fa == 0
        root = a0;
        return
    end
    if fb == 0
        root = b0;
        return
    end

    lo = min(a0, b0);
    hi = max(a0, b0);
    if fa * fb < 0
        root = bisect(func, lo, hi, tol, maxIter);
        return
    end

    % 同号：从较接近根的一端出发，沿 f 下降方向扩张
    if abs(fa) < abs(fb)
        x0 = a0;
        fx0 = fa;
    else
        x0 = b0;
        fx0 = fb;
    end
    if fx0 > 0
        dir = -1;
    else
        dir = 1;
    end

    step = max(hi - lo, 1);
    for k = 1:maxIter
        x1 = x0 + dir * step;
        f1 = func(x1);
        check_value(f1);
        if f1 == 0
            root = x1;
            return
        end
        if fx0 * f1 < 0
            root = bisect(func, min(x0, x1), max(x0, x1), tol, maxIter);
            return
        end
        % 若扩张方向使 |f| 变大，说明函数并非单调递增或方向假设不成立
        if abs(f1) > abs(fx0)
            error('dichotomy:noBracket', ...
                '沿假设方向扩张时 |f| 增大，无法确定根；请检查函数单调性。');
        end
        x0 = x1;
        fx0 = f1;
        step = step * 1.5;
    end

    error('dichotomy:noBracket', ...
        '在 %d 次扩张后仍未找到异号区间。', maxIter);
end

% =========================================================================
% 局部函数
% =========================================================================

function root = bisect(func, a, b, tol, maxIter)
    fa = func(a);
    fb = func(b);
    check_value(fa);
    check_value(fb);
    if fa * fb > 0
        error('dichotomy:noBracket', '二分区间两端同号。');
    end

    for it = 1:maxIter
        c = 0.5 * (a + b);
        fc = func(c);
        check_value(fc);
        if abs(fc) < tol || 0.5 * (b - a) < tol
            root = c;
            return
        end
        if fa * fc <= 0
            b = c;
            fb = fc;
        else
            a = c;
            fa = fc;
        end
    end

    root = 0.5 * (a + b);
end

function check_value(v)
    if ~isscalar(v) || ~isfinite(v)
        error('dichotomy:badFunctionValue', ...
            '函数值必须是有限标量。');
    end
end
