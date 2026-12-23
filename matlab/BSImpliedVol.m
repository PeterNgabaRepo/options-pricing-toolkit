function ImpliedVol = BSImpliedVol(S, K, T, r, Price, q, IsCall)
% Black Scholes implied volatility for Call or Put

f = @(vol) BSPrice(S, K, T, r, vol, q, IsCall) - Price;

% Search between 0.1% and 500% volatility. The option price increases with
% volatility, so there is at most one root here, and fzero raises an error if
% no volatility in this range can produce the given price.
ImpliedVolSeed = [0.001 5];
ImpliedVol = fzero(f, ImpliedVolSeed);

end
