"""Prints the numbers in the README results tables.  Run: python examples/results_table.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from options_pricing import (asian_monte_carlo, black_scholes_formula, european_monte_carlo,
                             implied_volatility, simulate_crr_paths, spot_rate_curve)

SEED, STEPS, TRIALS = 2024, 500, 20000

print(f'Monte Carlo: {TRIALS} trials, {STEPS} steps, seed {SEED}')
print('| Option | Black-Scholes | Monte Carlo | Std. error | Gap in std. errors |')
print('|---|---|---|---|---|')
for S, K, T, r, vol, option in [(5, 5.5, 1, .01, .1, 'call'), (100, 100, 1, .05, .2, 'call'),
                                (100, 100, 1, .05, .2, 'put'), (1400, 1200, .5, .01, .7, 'put')]:
    sims = simulate_crr_paths(S, vol, r, T, STEPS, TRIALS, SEED)
    bs = black_scholes_formula(S, K, T, r, vol, option)
    mc, se = european_monte_carlo(sims, K, r, T, option)
    print(f'| European {option}, S={S}, K={K}, T={T}, r={r}, vol={vol} | {bs:.4f} | {mc:.4f} | {se:.4f} | {(mc - bs) / se:+.2f} |')

sims = simulate_crr_paths(5, .2, .06, 2, STEPS, TRIALS, SEED)
for name, pricer in [('European', european_monte_carlo), ('Asian', asian_monte_carlo)]:
    mc, se = pricer(sims, 6, .06, 2, 'call')
    bs = black_scholes_formula(5, 6, 2, .06, .2, 'call')
    first, last = (f'{bs:.4f}', f'{(mc - bs) / se:+.2f}') if name == 'European' else ('no closed form', 'n/a')
    print(f'| {name} call, S=5, K=6, T=2, r=0.06, vol=0.2 | {first} | {mc:.4f} | {se:.4f} | {last} |')

rate = spot_rate_curve(.5)
vol = implied_volatility(26, 364.14, 380, .5, rate * .01, 'call', .009)
print(f'\nAAPL: 6-month spot rate {rate:.4f}%, implied volatility {vol:.4f}')
