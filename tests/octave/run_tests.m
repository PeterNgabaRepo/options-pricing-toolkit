% Script M-file: run_tests
% Compares every Greek in matlab/ with a central finite difference of BSPrice.
% Run from the repo root:  octave --no-gui --quiet tests/octave/run_tests.m

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'matlab'));
if ~exist('normcdf')
    addpath(fullfile(here, 'shim'));
end

% Columns: S K T r vol q   (q is nonzero in every row)
Cases = [100    100 1    0.05 0.20 0.02
         100    120 0.5  0.03 0.35 0.04
         120    100 2    0.01 0.15 0.03
         364.14 380 0.5  0.01 0.32 0.009];

Names = {'Delta' 'Gamma' 'Vega' 'Theta' 'Rho' 'Psi'};
h = 1e-4;
MaxError = zeros(2, 6);
Checks = 0;

for i = 1:size(Cases, 1)
    c = num2cell(Cases(i, :));
    [S, K, T, r, vol, q] = c{:};

    for IsCall = [1 0]
        P = @(S, T, r, vol, q) BSPrice(S, K, T, r, vol, q, IsCall);
        dS = h * S;

        Greek = [BSDelta(S, K, T, r, vol, q, IsCall), BSGamma(S, K, T, r, vol, q), ...
                 BSVega(S, K, T, r, vol, q), BSTheta(S, K, T, r, vol, q, IsCall), ...
                 BSRho(S, K, T, r, vol, q, IsCall), BSPsi(S, K, T, r, vol, q, IsCall)];

        % Theta is minus dP/dT because calendar time runs against maturity
        Diff = [(P(S+dS,T,r,vol,q) - P(S-dS,T,r,vol,q)) / (2*dS), ...
                (P(S+dS,T,r,vol,q) - 2*P(S,T,r,vol,q) + P(S-dS,T,r,vol,q)) / dS^2, ...
                (P(S,T,r,vol+h,q) - P(S,T,r,vol-h,q)) / (2*h), ...
               -(P(S,T+h,r,vol,q) - P(S,T-h,r,vol,q)) / (2*h), ...
                (P(S,T,r+h,vol,q) - P(S,T,r-h,vol,q)) / (2*h), ...
                (P(S,T,r,vol,q+h) - P(S,T,r,vol,q-h)) / (2*h)];

        MaxError(IsCall + 1, :) = max(MaxError(IsCall + 1, :), abs(Greek - Diff));
        assert(all(abs(Greek - Diff) < 1e-4), 'Greek does not match finite difference');
        Checks = Checks + 6;

        % The BlackScholes wrapper rescales the Greeks and prices
        Scale = [1 1 100 365 10000 100];
        for j = 1:6
            Wrapped = BlackScholes(S, K, T, r, vol, q, IsCall, j) * Scale(j);
            assert(abs(Wrapped - Greek(j)) < 1e-10, 'Wrapper scaling is wrong');
        end

        % Result = 7: the price goes in the vol argument
        Price = BlackScholes(S, K, T, r, vol, q, IsCall, 0);
        assert(abs(BlackScholes(S, K, T, r, Price, q, IsCall, 7) - vol) < 1e-8, 'Implied vol');
    end

    Parity = BSPrice(S,K,T,r,vol,q,1) - BSPrice(S,K,T,r,vol,q,0) - (S*exp(-q*T) - K*exp(-r*T));
    assert(abs(Parity) < 1e-10, 'Put-call parity');
end

% Reference values for the Theta bug that was fixed (per year)
assert(abs(BSTheta(100, 100, 1, 0.05, 0.2, 0.02, 1) - (-5.0893)) < 5e-5);
assert(abs(BSTheta(100, 100, 1, 0.05, 0.2, 0.02, 0) - (-2.2936)) < 5e-5);

% Impossible inputs must raise an error, not return a number
function MustFail(f)
    Failed = false;
    try
        f();
    catch
        Failed = true;
    end
    assert(Failed, 'Expected an error');
end
MustFail(@() BlackScholes(100, 100, 1, 0.05, 0.2, 0.02, 1, 8));     % no such Result
MustFail(@() BSImpliedVol(100, 80, 0.5, 0.05, 18, 0, 1));           % below no-arbitrage bound

fprintf('Largest |formula - finite difference| over %d cases\n', size(Cases, 1));
fprintf('%-6s %10s %10s\n', '', 'call', 'put');
for j = 1:6
    fprintf('%-6s %10.1e %10.1e\n', Names{j}, MaxError(2, j), MaxError(1, j));
end
fprintf('All Octave tests passed (%d Greek checks)\n', Checks);
