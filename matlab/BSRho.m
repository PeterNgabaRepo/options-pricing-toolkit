function Rho = BSRho(S, K, T, r, vol, q, IsCall)
%Black Scholes Rho for Call or Put (per 1.00 change in r)

d1 = (log(S/K) + (r - q + 0.5 * vol^2)*T) / (vol * sqrt(T));
d2 = d1 - (vol * sqrt(T));

    if IsCall
        Rho = T * K * exp(-r * T) * normcdf(d2);
    else
        Rho = -T * K * exp(-r * T) * normcdf(-d2);
    end
    
end
