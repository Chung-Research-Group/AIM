function [G, dqdlogP] = isotherm_derivatives(isotherm_model, params, pressure)
    %% Analytical loading derivatives at the fitted parameters
    % Use the same pressure as isotherm_fit_opt (P/P_sat for relative models).
    % G has one row per pressure and one column per parameter, in model order.
    % HeatFit also uses dqdlogP = P*dq/dP on the original pressure grid.
    P = pressure(:);
    G = zeros(numel(P), numel(params));
    dqdlogP = zeros(size(P));

    switch isotherm_model
        case {'SS-Langmuir', 'DS-Langmuir'}
            for j = 1:2:numel(params)
                m = params(j);
                b = params(j+1);
                den = 1 + b.*P;
                G(:,j) = b.*P ./ den;
                G(:,j+1) = m.*P ./ den.^2;
                dqdlogP = dqdlogP + b.*G(:,j+1);
            end

        case {'SS-Langmuir-Freundlich', 'DS-Langmuir-Freundlich'}
            for j = 1:3:numel(params)
                m = params(j);
                b = params(j+1);
                n = params(j+2);
                den = 1 + b.*P.^n;
                G(:,j) = b.*P.^n ./ den;
                G(:,j+1) = m.*P.^n ./ den.^2;
                G(:,j+2) = b.*G(:,j+1).*log(P);
                if n > 0
                    G(P == 0,j+2) = 0;
                end
                dqdlogP = dqdlogP + n.*b.*G(:,j+1);
            end

        case 'Quadratic'
            m = params(1);
            u = params(2).*P;
            v = params(3).*P.^2;
            den = 1 + u + v;
            G(:,1) = (u + 2.*v) ./ den;
            G(:,2) = m.*P.*(1-v) ./ den.^2;
            G(:,3) = m.*P.^2.*(2+u) ./ den.^2;
            dqdlogP = params(2).*G(:,2) + 2.*params(3).*G(:,3);

        case 'Temkin'
            m = params(1);
            b = params(2);
            theta = params(3);
            u = b.*P ./ (1 + b.*P);
            G(:,1) = u + theta.*u.^2.*(u-1);
            G(:,2) = m.*(1 + theta.*(3.*u.^2 - 2.*u)).*P ./ (1 + b.*P).^2;
            G(:,3) = m.*u.^2.*(u-1);
            dqdlogP = b.*G(:,2);

        case 'BET'
            m = params(1);
            b_surface = params(2);
            b_layers = params(3);
            den1 = 1 - b_layers.*P;
            den2 = den1 + b_surface.*P;
            G(:,1) = b_surface.*P ./ (den1.*den2);
            G(:,2) = m.*P ./ den2.^2;
            G(:,3) = m.*G(:,1).*P.*(1./den1 + 1./den2);
            dqdlogP = b_surface.*G(:,2) + b_layers.*G(:,3);

        case 'Sips'
            m = params(1);
            b = params(2);
            n = params(3);
            x = b.*P;
            u = x.^(1/n);
            G(:,1) = u ./ (1 + u);
            G(:,2) = m.*P.*x.^(1/n-1) ./ (n.*(1 + u).^2);
            G(:,3) = -m.*u.*log(x) ./ (n.*(1 + u)).^2;
            if n > 0
                G(P == 0,2) = 0;
                G(x == 0,3) = 0;
            end
            dqdlogP = m.*u ./ (n.*(1 + u).^2);

        case 'Toth'
            m = params(1);
            b = params(2);
            n = params(3);
            x = b.*P;
            u = x.^n;
            den = (1 + u).^(1/n);
            G(:,1) = x ./ den;
            G(:,2) = m.*P ./ (den.*(1 + u));
            G(:,3) = m.*G(:,1).*(log1p(u)./n - u.*log(x)./(1 + u))./n;
            if n > 0
                G(x == 0,3) = 0;
            end
            dqdlogP = b.*G(:,2);

        case 'Structural-Transition-Adsorption'
            q_NP = params(1);
            b_NP = params(2);
            q_LP = params(3);
            b_LP = params(4);
            s = params(5);
            P_tr = params(6);
            den_NP = 1 + b_NP.*P;
            den_LP = 1 + b_LP.*P;
            lang_NP = q_NP.*b_NP.*P ./ den_NP;
            lang_LP = q_LP.*b_LP.*P ./ den_LP;

            % Differentiate the transition factor through log(y).
            log_NP = log1p(b_NP.*P_tr) - log1p(b_NP.*P);
            log_LP = log1p(b_LP.*P) - log1p(b_LP.*P_tr);
            log_y = q_NP.*log_NP + q_LP.*log_LP;
            sigma = 1 ./ (1 + exp(-s.*log_y));
            factor = (lang_LP-lang_NP).*sigma.*(1-sigma);
            G(:,1) = (1-sigma).*b_NP.*P ./ den_NP + factor.*s.*log_NP;
            G(:,2) = (1-sigma).*q_NP.*P ./ den_NP.^2 + ...
                factor.*s.*q_NP.*(P_tr-P) ./ ((1+b_NP.*P_tr).*den_NP);
            G(:,3) = sigma.*b_LP.*P ./ den_LP + factor.*s.*log_LP;
            G(:,4) = sigma.*q_LP.*P ./ den_LP.^2 + ...
                factor.*s.*q_LP.*(P-P_tr) ./ ((1+b_LP.*P_tr).*den_LP);
            G(:,5) = factor.*log_y;
            G(:,6) = factor.*s.*(q_NP.*b_NP./(1+b_NP.*P_tr) - q_LP.*b_LP./(1+b_LP.*P_tr));
            dqdlogP = (1-sigma).*lang_NP./den_NP + sigma.*lang_LP./den_LP + ...
                factor.*s.*(lang_LP-lang_NP);

        case 'Dubinin-Astakhov'
            m = params(1);
            epsilon = params(2);
            n = params(3);
            x = -log(P) ./ epsilon;
            u = x.^n;
            G(:,1) = exp(-u);
            G(:,2) = m.*G(:,1).*n.*u ./ epsilon;
            G(:,3) = -m.*G(:,1).*u.*log(x);
            dqdlogP = m.*G(:,1).*n.*x.^(n-1) ./ epsilon;
            if n > 0
                G(P == 0,:) = 0;
                G(P == 1,3) = 0;
                dqdlogP(P == 0) = 0;
            end

        case 'Klotz'
            m = params(1);
            K = params(2);
            C = params(3);
            n = params(4);
            [layers, dC, dn, dx] = layer_derivatives(K.*P, C, n);
            G = [layers, m.*P.*dx, m.*dC, m.*dn];
            dqdlogP = K.*G(:,2);

        case 'Do-Do'
            m = params(1);
            f = params(2);
            K_f = params(3);
            K_mu = params(4);
            alpha = params(5);
            beta = params(6);
            % The model returns zero below the switch. At equality there
            % is no two-sided derivative across the switch.
            if beta < alpha
                dqdlogP = zeros(size(pressure));
                return
            end
            [first, dK, dbeta, dx] = layer_derivatives(P, K_f, beta);
            den = 1 + K_mu.*P.^alpha;
            second = K_mu.*P.^alpha ./ den;
            G(:,1) = f.*first + (1-f).*second;
            G(:,2) = m.*(first-second);
            G(:,3) = m.*f.*dK;
            G(:,4) = m.*(1-f).*P.^alpha ./ den.^2;
            G(:,5) = K_mu.*G(:,4).*log(P);
            G(:,6) = m.*f.*dbeta;
            if alpha > 0
                G(P == 0,5) = 0;
            end
            if beta == alpha
                G(:,5:6) = NaN;
            end
            dqdlogP = m.*f.*P.*dx + alpha.*K_mu.*G(:,4);

        otherwise
            error('Invalid isotherm model: %s', isotherm_model);
    end
    dqdlogP = reshape(dqdlogP, size(pressure));
end

function [loading, dC, dn, dx] = layer_derivatives(x, C, n)
    %% Common layer term in the Klotz and Do-Do equations
    % S = x + ... + x^n, continued to real n as x*(x^n-1)/(x-1).
    % The loading is the occupied fraction C*S/(1+C*S) times dlog(S)/dlog(x).
    t = log(x);
    S = x.*expm1(n.*t) ./ (x-1);
    dSdn = x.^(n+1).*t ./ (x-1);
    [a, da] = log_slope(t);
    [b, db] = log_slope(n.*t);
    slope = 1 + n.*b - a;
    den = 1 + C.*S;
    fraction = C.*S ./ den;
    loading = fraction.*slope;
    dC = S.*slope ./ den.^2;
    dn = C.*dSdn.*slope ./ den.^2 + fraction.*(b + n.*t.*db);
    dx = (loading.*slope./den + fraction.*(n^2.*db-da)) ./ x;
    if n > 0
        loading(x == 0) = 0;
        dC(x == 0) = 0;
        dn(x == 0) = 0;
        dx(x == 0) = C;
    end
end

function [g, dg] = log_slope(t)
    % g = d/dt log((exp(t)-1)/t). Use the series close to saturation
    % where the two terms of each expression nearly cancel.
    g = -1 ./ expm1(-t) - 1 ./ t;
    dg = 1 ./ t.^2 - 1 ./ (2.*sinh(t./2)).^2;
    small = abs(t) < 0.01;
    z = t(small);
    g(small) = 0.5 + z./12 - z.^3./720 + z.^5./30240;
    dg(small) = 1/12 - z.^2./240 + z.^4./6048;
end
