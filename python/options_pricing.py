"""European option pricing with Black-Scholes and CRR random-walk simulation.

Conventions used everywhere in this file:
  * term is in years
  * rf, dividend and volatility are annual decimals (0.05 means 5%), with rf and
    dividend continuously compounded
  * option is the string 'call' or 'put'
"""
import numpy as np
from scipy.stats import norm


# ---------------------------------------------------------------- Black-Scholes

def black_scholes_d1_d2(stock_price, strike, term, rf, volatility, dividend):
    d1 = (np.log(stock_price / strike) + (rf - dividend + .5 * (volatility ** 2)) * term) / (volatility * np.sqrt(term))
    d2 = d1 - (volatility * np.sqrt(term))
    return d1, d2


def black_scholes_greeks(stock_price, strike, term, rf, volatility, option, dividend = 0.):
    """Greeks as a dictionary. theta is per year; vega and rho are per 1.00 change."""
    d1, d2 = black_scholes_d1_d2(stock_price, strike, term, rf, volatility, dividend)

    pv_div = np.exp(-dividend * term)
    pv_int = np.exp(-rf * term)

    # gamma, vega and the time-decay part of theta are the same for calls and puts
    gamma = (norm.pdf(d1) * pv_div) / (stock_price * volatility * np.sqrt(term))
    vega = stock_price * np.sqrt(term) * norm.pdf(d1) * pv_div
    decay = -(stock_price * norm.pdf(d1) * volatility * pv_div) / (2 * np.sqrt(term))

    if option == 'call':
        delta = pv_div * norm.cdf(d1)
        theta = decay + (dividend * stock_price * norm.cdf(d1) * pv_div) - (rf * strike * pv_int * norm.cdf(d2))
        rho = strike * term * pv_int * norm.cdf(d2)
    elif option == 'put':
        delta = pv_div * (norm.cdf(d1) - 1)
        theta = decay - (dividend * stock_price * norm.cdf(-d1) * pv_div) + (rf * strike * pv_int * norm.cdf(-d2))
        rho = -strike * term * pv_int * norm.cdf(-d2)
    else:
        raise ValueError("option must be 'call' or 'put'")

    return {'delta': delta, 'gamma': gamma, 'rho': rho, 'theta': theta, 'vega': vega}


def black_scholes_formula(stock_price, strike, term, rf, volatility, option, dividend = 0., greeks = False):
    """Price of a European option. With greeks = True, returns (price, greeks dictionary)."""
    d1, d2 = black_scholes_d1_d2(stock_price, strike, term, rf, volatility, dividend)

    pv_div = np.exp(-dividend * term)
    pv_int = np.exp(-rf * term)

    if option == 'call':
        price = stock_price * pv_div * norm.cdf(d1) - strike * pv_int * norm.cdf(d2)
    elif option == 'put':
        price = strike * pv_int * norm.cdf(-d2) - stock_price * pv_div * norm.cdf(-d1)
    else:
        raise ValueError("option must be 'call' or 'put'")

    if greeks:
        return price, black_scholes_greeks(stock_price, strike, term, rf, volatility, option, dividend = dividend)
    return price


def implied_volatility(price, stock_price, strike, term, rf, option, dividend = 0., vol_a = .001, vol_b = 5., tol = 1e-8):
    """Bisection: halve [vol_a, vol_b] until the pricing error is within tol dollars."""
    def pricing_error(vol):
        return black_scholes_formula(stock_price, strike, term, rf, vol, option, dividend) - price

    # The option price rises with volatility, so the root is only inside the
    # bracket if the error is negative at vol_a and positive at vol_b.
    if not pricing_error(vol_a) < 0 < pricing_error(vol_b):
        raise ValueError('No implied volatility between vol_a and vol_b for this price')

    for i in range(200):
        vol_c = (vol_a + vol_b) / 2
        error = pricing_error(vol_c)
        if abs(error) <= tol:
            return vol_c
        if error < 0:
            vol_a = vol_c
        else:
            vol_b = vol_c

    raise RuntimeError('Bisection did not reach the requested tolerance')


# ------------------------------------------------------------------- Spot curve

def spot_rate_curve(term, alpha = .7143, beta_0 = 2.99, beta_1 = -2.70, beta_2 = -2.12):
    """Nelson-Siegel spot rate IN PERCENT. Multiply by .01 before using it as rf."""
    discount_factor = np.exp(-alpha * term)
    slope = (1 - discount_factor) / (alpha * term)
    return beta_0 + beta_1 * slope + beta_2 * (slope - discount_factor)


# ------------------------------------------------------- CRR random-walk pricing

def simulate_crr_paths(starting_value, sigma, risk_free, term, steps, trials, seed):
    """Risk-neutral Cox-Ross-Rubinstein random walk (no dividends).

    Each step multiplies the price by u or d. Returns an array with one row per
    trial and steps + 1 columns; column 0 is the starting value.
    """
    h = term / steps
    u = np.exp(sigma * np.sqrt(h))
    d = 1 / u
    p = (np.exp(risk_free * h) - d) / (u - d)
    if not 0 < p < 1:
        raise ValueError('Up probability is outside (0, 1): use more steps')

    rng = np.random.default_rng(seed)
    moves = np.where(rng.random((trials, steps)) < p, u, d)
    growth = np.cumprod(moves, axis = 1)
    return starting_value * np.hstack([np.ones((trials, 1)), growth])


def option_payoff(price, strike, option):
    if option == 'call':
        return np.maximum(price - strike, 0)
    elif option == 'put':
        return np.maximum(strike - price, 0)
    raise ValueError("option must be 'call' or 'put'")


def discounted_mean(payoffs, risk_free, term):
    """Returns (price, standard error) from one payoff per trial."""
    discounted = payoffs * np.exp(-risk_free * term)
    return np.mean(discounted), np.std(discounted, ddof = 1) / np.sqrt(len(discounted))


def european_monte_carlo(sims, strike, risk_free, term, option):
    """European option: the payoff depends on the last price of each path."""
    return discounted_mean(option_payoff(sims[:, -1], strike, option), risk_free, term)


def asian_monte_carlo(sims, strike, risk_free, term, option):
    """Asian option: the payoff depends on the arithmetic average price of each
    path, including the starting price."""
    return discounted_mean(option_payoff(np.mean(sims, axis = 1), strike, option), risk_free, term)
