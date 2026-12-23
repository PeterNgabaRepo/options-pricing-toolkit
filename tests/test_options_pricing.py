import numpy as np
import pytest

from options_pricing import (asian_monte_carlo, black_scholes_formula, black_scholes_greeks,
                             european_monte_carlo, implied_volatility, simulate_crr_paths,
                             spot_rate_curve)

# stock_price, strike, term, rf, volatility, dividend
CASES = [(100, 100, 1, .05, .2, .02), (100, 120, .5, .03, .35, .04), (120, 100, 2, .01, .15, .03)]


def price(S, K, T, r, vol, q, option):
    return black_scholes_formula(S, K, T, r, vol, option, q)


def test_known_prices():
    assert black_scholes_formula(30, 35, .5, .01, .2, 'call') == pytest.approx(.3423, abs = 5e-5)
    assert black_scholes_formula(30, 35, .5, .01, .2, 'put') == pytest.approx(5.1677, abs = 5e-5)
    assert black_scholes_formula(30, 35, .5, .01, .2, 'call', .025) == pytest.approx(.2856, abs = 5e-5)


@pytest.mark.parametrize('case', CASES)
def test_put_call_parity(case):
    S, K, T, r, vol, q = case
    difference = price(*case, 'call') - price(*case, 'put')
    assert difference == pytest.approx(S * np.exp(-q * T) - K * np.exp(-r * T), abs = 1e-10)


@pytest.mark.parametrize('option', ['call', 'put'])
@pytest.mark.parametrize('case', CASES)
def test_greeks_match_finite_differences(case, option):
    S, K, T, r, vol, q = case
    greeks = black_scholes_greeks(S, K, T, r, vol, option, q)
    h, dS = 1e-4, 1e-4 * S

    def P(S = S, T = T, r = r, vol = vol):
        return price(S, K, T, r, vol, q, option)

    differences = {
        'delta': (P(S = S + dS) - P(S = S - dS)) / (2 * dS),
        'gamma': (P(S = S + dS) - 2 * P() + P(S = S - dS)) / dS ** 2,
        'vega': (P(vol = vol + h) - P(vol = vol - h)) / (2 * h),
        'theta': -(P(T = T + h) - P(T = T - h)) / (2 * h),
        'rho': (P(r = r + h) - P(r = r - h)) / (2 * h),
    }
    for name, value in differences.items():
        assert greeks[name] == pytest.approx(value, abs = 1e-4), name


def test_greeks_flag_returns_price_and_dictionary():
    value, greeks = black_scholes_formula(30, 35, .5, .01, .2, 'call', .025, greeks = True)
    assert value == black_scholes_formula(30, 35, .5, .01, .2, 'call', .025)
    assert greeks == black_scholes_greeks(30, 35, .5, .01, .2, 'call', .025)


def test_prices_on_the_spot_curve():
    call = black_scholes_formula(30, 35, .75, spot_rate_curve(.75) * .01, .2, 'call', .025)
    put = black_scholes_formula(35, 30, 2, spot_rate_curve(2) * .01, .2, 'put', .025)
    assert call == pytest.approx(.4822, abs = 5e-5)
    assert put == pytest.approx(1.9289, abs = 5e-5)


def test_spot_curve_limits():
    # short end -> beta_0 + beta_1, long end -> beta_0
    assert spot_rate_curve(1e-6) == pytest.approx(2.99 - 2.70, abs = 1e-4)
    assert spot_rate_curve(1e6) == pytest.approx(2.99, abs = 1e-4)


def test_aapl_implied_volatility():
    rf = spot_rate_curve(.5) * .01
    vol = implied_volatility(26, 364.14, 380, .5, rf, 'call', .009)
    assert vol == pytest.approx(.3228, abs = 5e-5)


@pytest.mark.parametrize('option', ['call', 'put'])
@pytest.mark.parametrize('case', CASES)
def test_implied_volatility_round_trip(case, option):
    S, K, T, r, vol, q = case
    assert implied_volatility(price(*case, option), S, K, T, r, option, q) == pytest.approx(vol, abs = 1e-8)


def test_bad_inputs_raise():
    with pytest.raises(ValueError):
        black_scholes_formula(30, 35, .5, .01, .2, 'Call')
    with pytest.raises(ValueError):      # price below the no-arbitrage bound
        implied_volatility(18, 100, 80, .5, .05, 'call')
    with pytest.raises(ValueError):      # drift too large for the step size
        simulate_crr_paths(5, .01, .5, 1, 10, 10, seed = 1)


# S, K, T, r, vol
MC_CASES = [(5, 5.5, 1, .01, .1), (100, 100, 1, .05, .2), (1400, 1200, .5, .01, .7)]


@pytest.mark.parametrize('case', MC_CASES)
def test_monte_carlo_within_three_standard_errors(case):
    S, K, T, r, vol = case
    sims = simulate_crr_paths(S, vol, r, T, steps = 500, trials = 20000, seed = 2024)
    for option in ['call', 'put']:
        mc, std_error = european_monte_carlo(sims, K, r, T, option)
        assert abs(mc - black_scholes_formula(S, K, T, r, vol, option)) < 3 * std_error


def test_simulated_paths():
    sims = simulate_crr_paths(100, .2, .05, 1, steps = 250, trials = 20000, seed = 2024)
    assert sims.shape == (20000, 251)
    assert np.all(sims[:, 0] == 100)
    assert np.all(sims > 0)
    # risk-neutral: the average path grows at the risk-free rate
    ending = sims[:, -1]
    std_error = ending.std(ddof = 1) / np.sqrt(len(ending))
    assert abs(ending.mean() - 100 * np.exp(.05)) < 3 * std_error


def test_asian_option():
    S, r, T, steps = 100, .05, 1, 250
    sims = simulate_crr_paths(S, .2, r, T, steps, trials = 20000, seed = 2024)
    # With strike 0 the exact price is the discounted average of the forwards
    exact = np.exp(-r * T) * np.mean(S * np.exp(r * T * np.arange(steps + 1) / steps))
    asian, std_error = asian_monte_carlo(sims, 0, r, T, 'call')
    assert abs(asian - exact) < 3 * std_error
    # Averaging reduces volatility, so the Asian call is cheaper than the European
    assert asian_monte_carlo(sims, 100, r, T, 'call')[0] < european_monte_carlo(sims, 100, r, T, 'call')[0]
