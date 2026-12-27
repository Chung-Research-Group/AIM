function [loading, dC, dn, dx] = isotherm_layers(x, C, n)
%ISOTHERM_LAYERS Shared Klotz and Do-Do loading and analytical derivatives.
%   x = K*P/P0 for Klotz and x = P/P0 for Do-Do.
%   S = x + ... + x^n, continued to real n. At x = 1 the sum is n
%   and its derivative with respect to n is 1.
    t = log(x);
    S = x.*expm1(n.*t) ./ (x-1);
    S(x == 1) = n;
    if nargout == 1
        a = log_slope(t);
        b = log_slope(n.*t);
    else
        [a, da] = log_slope(t);
        [b, db] = log_slope(n.*t);
    end
    slope = 1 + n.*b - a;
    den = 1 + C.*S;
    fraction = C.*S ./ den;
    loading = fraction.*slope;
    loading(x == 0) = 0;
    if nargout == 1
        return
    end

    dSdn = x.^(n+1).*t ./ (x-1);
    dSdn(x == 1) = 1;
    dC = S.*slope ./ den.^2;
    dn = C.*dSdn.*slope ./ den.^2 + fraction.*(b + n.*t.*db);
    dx = (loading.*slope./den + fraction.*(n^2.*db-da)) ./ x;
    if n > 0
        dC(x == 0) = 0;
        dn(x == 0) = 0;
        dx(x == 0) = C;
    end
end

function [g, dg] = log_slope(t)
    % g = d/dt log((exp(t)-1)/t). Use the series close to saturation
    % where the two terms of each expression nearly cancel.
    g = -1 ./ expm1(-t) - 1 ./ t;
    small = abs(t) < 0.01;
    z = t(small);
    g(small) = 0.5 + z./12 - z.^3./720 + z.^5./30240;
    if nargout > 1
        dg = 1 ./ t.^2 - 1 ./ (2.*sinh(t./2)).^2;
        dg(small) = 1/12 - z.^2./240 + z.^4./6048;
    end
end
