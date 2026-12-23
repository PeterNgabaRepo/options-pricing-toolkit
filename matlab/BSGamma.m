function Gamma = BSGamma(S, K, T, r, vol, q)
%Black Scholes Gamma (per $ per $) for Call and Put

d1 = (log(S/K) + (r - q + 0.5 * vol^2)*T) / (vol * sqrt(T));
Gamma = exp(-q * T) * normpdf(d1) / (S * vol * sqrt(T));

end
