function Psi = BSPsi(S, K, T, r, vol, q, IsCall)
% Black Scholes Psi for Call or Put (per 1.00 change in q)

d1 = (log(S/K) + (r - q + 0.5 * vol^2)*T) / (vol * sqrt(T));

    if IsCall
        Psi = -T * S * exp(-q * T) * normcdf(d1);
    else
        Psi = T * S * exp(-q * T) * normcdf(-d1);
    end

end
