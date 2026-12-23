# Options pricing toolkit

European and Asian option pricing in MATLAB and Python, by Peter Ngaba.

- **Black-Scholes** prices and Greeks, with dividends
- **Implied volatility** by root finding
- **Monte Carlo** pricing on a risk-neutral random walk

Start with the [notebook tour](examples/options_pricing_tour.ipynb).

## Results

Simulated prices against the exact formula (20,000 trials, 500 steps):

| Option | Black-Scholes | Monte Carlo | Std. error |
|---|---|---|---|
| Call, S=100, K=100, T=1, r=0.05, vol=0.2 | 10.4506 | 10.5654 | 0.1054 |
| Put, S=100, K=100, T=1, r=0.05, vol=0.2 | 5.5735 | 5.5378 | 0.0613 |
| Call, S=5, K=6, T=2, r=0.06, vol=0.2 | 0.4336 | 0.4404 | 0.0063 |
| Asian call, same inputs as above | none | 0.1189 | 0.0023 |

## A bug worth knowing about

My original Theta used the cumulative probability `normcdf(d2)` where the formula needs the density `normpdf(d2)`. One call's Theta came out as -6.245 per year instead of -5.089. The answer looked plausible, so only a numerical check caught it. The tests now check every Greek that way.

## Run it

    pip install -r requirements.txt
    pytest

For MATLAB, run `addpath('matlab')`, then `BlackScholes(100, 100, 1, 0.05, 0.2, 0.02, 1, 0)`. This needs the Statistics and Machine Learning Toolbox. The MATLAB code was tested in GNU Octave.

## Limits

Black-Scholes assumes constant volatility and European exercise. The simulation leaves out dividends.

Started as graduate coursework, then cleaned up and tested with AI assistance.
