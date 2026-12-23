function Theta = BSTheta(S, K, T, r, vol, q, IsCall)
% Black Scholes Theta for Call or Put (per year)

d1 = (log(S/K) + (r - q + 0.5 * vol^2)*T) / (vol * sqrt(T));
d2 = d1 - (vol * sqrt(T));

Delta = exp(-q * T) * normcdf(d1);

% The last term is the time decay of the optionality. It uses the normal
% DENSITY at d2 (normpdf), not the cumulative probability (normcdf).
Theta = (q * S * Delta) - (r * K * exp(-r * T) * normcdf(d2)) - ...
    (K * exp(-r * T) * normpdf(d2) * vol) / (2 * sqrt(T));

    % Put-call parity turns the call Theta into the put Theta
    if (IsCall == 0)
        Theta = Theta + (r * K * exp(-r * T)) - (q * S * exp(-q * T));
    end

end
