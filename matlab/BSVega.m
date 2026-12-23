function Vega = BSVega(S, K, T, r, vol, q)
%Black Scholes Vega for Call and Put (per 1.00 change in vol)

d1 = (log(S/K) + (r - q + 0.5 * vol^2)*T) / (vol * sqrt(T));
Vega = exp(-q * T) * (S * normpdf(d1) * sqrt(T));

end
