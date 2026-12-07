**Pi-Theta Analytics & Consulting LLP**

# Derivatives Pricer: Validation Guide Book

The 83 automated tests behind `derivpricer` 0.3.2: what each one checks, the theory it rests
on, and the result it gives.

This guide is for quants, model validators, students and anyone deciding whether to trust the
library. Model and numerical details are in the [Technical Documentation](TECHNICAL.md).

## Contents

1. [Summary](#1-summary)
2. [How to read the tests](#2-how-to-read-the-tests)
3. [Vanilla options (tests 1–10)](#3-vanilla-options-tests-110)
4. [Digital options (tests 11–14)](#4-digital-options-tests-1114)
5. [Barrier options (tests 15–40)](#5-barrier-options-tests-1540)
6. [Greeks, curves and volatility (tests 41–44)](#6-greeks-curves-and-volatility-tests-4144)
7. [Multi-curve framework (tests 45–65)](#7-multi-curve-framework-tests-4565)
8. [Indian market (tests 66–83)](#8-indian-market-tests-6683)
9. [A finding: analytic barriers on sloped curves](#9-a-finding-analytic-barriers-on-sloped-curves)
10. [What the tests do not prove](#10-what-the-tests-do-not-prove)
11. [Run the tests yourself](#11-run-the-tests-yourself)
12. [References](#12-references)

---

## 1. Summary

**All 83 tests pass.** They are 83 test *cases* produced by 50 test functions: some functions
run the same check on several engines, currencies or contracts. For example, one function
checks ten barrier options and counts as ten cases.

| Kind of evidence | Question it answers | Cases |
|---|---|---:|
| Published benchmark | Does the price match a textbook value? | 26 |
| Quote repricing | Does a curve return the market quotes it was built from? | 13 |
| Independent methods | Do different numerical methods, or a closed form, agree? | 11 |
| Software behaviour | Are inputs, edge cases, scaling and errors handled correctly? | 11 |
| No-arbitrage identity | Do prices obey relationships that hold by construction of the payoffs? | 8 |
| Market conventions | Are dates, expiries and payment schedules right? | 8 |
| Curve consistency | Does the curve builder recover a known or limiting answer? | 6 |
| **Total** | | **83** |

| Test file | Functions | Cases | Covers |
|---|---:|---:|---|
| [`test_pricing.py`](../tests/test_pricing.py) | 17 | 44 | Options, Greeks, single curve, volatility grid |
| [`test_multicurve.py`](../tests/test_multicurve.py) | 15 | 21 | OIS, IBOR projection and FX-implied curves |
| [`test_india.py`](../tests/test_india.py) | 18 | 18 | Calendars, NSE contracts, dated INR curves |

## 2. How to read the tests

**Common model.** Every option engine assumes the underlying follows geometric Brownian motion
under the risk-neutral measure, with deterministic rates:

$$\frac{dS_t}{S_t} = (r - q)\,dt + \sigma\,dW_t$$

Here $r$ is the domestic rate, $q$ the dividend yield or foreign rate, and $\sigma$ the implied
volatility. The four engines solve this same model in different ways:

| Engine | Method | Default settings |
|---|---|---|
| Analytic | Closed-form formula | None |
| Tree | Cox-Ross-Rubinstein binomial tree, averaging $N$ and $N+1$ steps | 1,000 steps |
| FD | Crank-Nicolson finite differences on the pricing PDE | 400 × 400 grid |
| MC | Monte Carlo with antithetic paths | 100,000 paths, seed 42 |

**Tolerance** is the largest error a test accepts. **Observed** is the error actually measured,
as computed value minus reference value.

* For formulas and identities the tolerance is close to floating-point precision.
* For the tree and FD it reflects the discretisation error of the grid.
* For MC it is normally a multiple of the **standard error (SE)**, the statistical uncertainty
  of the simulation. Four SE is a wide band, so MC tests detect gross errors, not small biases.

Observed values were measured on 7 December 2026 with Python 3.13.12, NumPy 2.5.3 and
SciPy 1.17.1. The last digits can differ on other versions.

---

## 3. Vanilla options (tests 1–10)

### Test 1: Black-Scholes against Hull's example
`test_black_scholes_hull_example`

**Theory.** A European option can be replicated by continuously trading the underlying and
cash, which gives the Black-Scholes price, with $\varphi = +1$ for a call and $-1$ for a put:

$$V = \varphi\left[S e^{-qT} N(\varphi d_1) - K e^{-rT} N(\varphi d_2)\right],\qquad
d_{1,2} = \frac{\ln(S/K) + (r - q \pm \tfrac12\sigma^2)T}{\sigma\sqrt T}$$

**Test.** S = 42, K = 40, r = 10%, σ = 20%, T = 0.5, no dividends.

| | Hull | Computed | Tolerance |
|---|---:|---:|---:|
| Call | 4.7594 | 4.759422 | 0.0001 |
| Put | 0.8086 | 0.808599 | 0.0001 |

### Test 2: Put-call parity for FX options
`test_garman_kohlhagen_put_call_parity`

**Theory.** Long a call and short a put with the same strike and expiry pays $S_T - K$ in every
scenario, exactly like a forward. Equal payoffs must have equal prices, whatever the model:

$$C - P = S e^{-qT} - K e^{-rT}$$

**Test.** A USDINR-style option: S = 83.25, K = 84, domestic rate 6.5%, foreign rate 4.5%,
σ = 6%, T = 0.75. **Observed** 7 × 10⁻¹⁵; tolerance 10⁻¹⁰.

### Tests 3–8: Three numerical engines against the closed form
`test_numerical_engines_match_analytic` (3 engines × call and put)

**Theory.** The tree converges to Black-Scholes as the steps shrink (a central limit argument).
FD solves the Black-Scholes PDE. MC estimates the discounted expected payoff, which the
Feynman-Kac theorem links to that PDE. Three separate implementations reaching one answer is
strong evidence that each is coded correctly.

**Test.** S = 100, K = 105, r = 5%, q = 2%, σ = 25%, T = 1.
Analytic prices: call 8.941176, put 10.800398.

| # | Option | Engine | Computed | Observed | Tolerance |
|---:|---|---|---:|---:|---:|
| 3 | Call | Tree | 8.941749 | +0.00057 | 0.002 |
| 4 | Call | FD | 8.941304 | +0.00013 | 0.002 |
| 5 | Call | MC | 8.964816 | +0.02364 | 0.169 (4 SE) |
| 6 | Put | Tree | 10.800971 | +0.00057 | 0.002 |
| 7 | Put | FD | 10.800344 | −0.00005 | 0.002 |
| 8 | Put | MC | 10.807778 | +0.00738 | 0.095 (4 SE) |

### Test 9: American put
`test_american_put_hull_reference`

**Theory.** The holder can exercise at any time, so the price solves an optimal stopping problem
and has no simple closed form:

$$V_0 = \sup_{\tau \le T} \mathbb{E}\left[e^{-r\tau}\max(K - S_\tau, 0)\right]$$

The tree and FD compare holding with exercising at each step. MC uses Longstaff-Schwartz
regression to estimate the value of holding.

**Test.** S = K = 50, r = 10%, σ = 40%, T = 5 months. Hull quotes about 4.28; the test uses the
finer value 4.2838 for the tree, then compares FD and MC with the tree.

| Engine | Computed | Compared with | Observed | Tolerance |
|---|---:|---|---:|---:|
| Tree (2,000 steps) | 4.284357 | 4.2838 | +0.00056 | 0.003 |
| FD | 4.283365 | Tree | −0.00099 | 0.005 |
| MC | 4.280922 | Tree | −0.00343 | 0.03 |

### Test 10: American call without dividends
`test_american_call_no_dividend_equals_european`

**Theory.** With no dividends and positive rates, exercising a call early gives up time value
and pays the strike sooner than necessary. It is never optimal (Merton, 1973), so the American
and European calls have the same price.

**Test.** S = K = 100, r = 5%, σ = 30%, T = 1. American call on the tree 14.231153, European
formula 14.231255. **Observed** −0.0001; tolerance 0.002.

---

## 4. Digital options (tests 11–14)

Digitals pay a fixed amount, or the asset, if the option ends in the money. The payoff jumps at
the strike, which is hard for numerical methods.

### Test 11: A digital as the limit of a call spread
`test_digital_replication_by_call_spread`

**Theory.** Buying a call just below the strike and selling one just above, scaled by the gap,
approaches a digital payoff:

$$\text{Digital}(K) = -\frac{\partial C}{\partial K} \approx \frac{C(K-\varepsilon) - C(K+\varepsilon)}{2\varepsilon}$$

**Test.** S = K = 100, r = 4%, q = 1%, σ = 20%, T = 1, ε = 0.001. Both sides give 0.499552.
**Observed** 3 × 10⁻¹¹; tolerance 10⁻⁵.

### Test 12: A call built from two digitals
`test_cash_plus_asset_digital_equals_call`

**Theory.** A call pays the asset and costs the strike when it ends in the money. It therefore
equals a long asset-or-nothing digital and a short cash-or-nothing digital paying $K$:

$$\max(S_T - K, 0) = S_T\,\mathbf{1}_{S_T > K} - K\,\mathbf{1}_{S_T > K}$$

**Test.** Same market, K = 95. Both sides give 12.058512. **Observed** zero at machine
precision; tolerance 10⁻¹⁰.

### Tests 13–14: Digital put by FD and MC
`test_digital_numerical`

**Theory.** Crank-Nicolson can oscillate near a payoff jump. The FD engine limits this by
averaging the payoff over each grid cell and starting with a few fully implicit steps
(Rannacher). This test shows that the treatment works.

**Test.** Same market, K = 102, payout 1. Analytic price 0.499174.

| # | Engine | Computed | Observed | Tolerance |
|---:|---|---:|---:|---:|
| 13 | FD | 0.498885 | −0.00029 | 0.002 |
| 14 | MC | 0.500033 | +0.00086 | 0.002 |

---

## 5. Barrier options (tests 15–40)

A knock-out dies if the underlying touches the barrier. A knock-in only comes alive if it does.
A rebate may be paid as compensation.

### Tests 15–38: Ten published values, three engines
`test_barrier_haug_table_analytic`, `test_barrier_haug_table_fd`, `test_barrier_haug_table_mc`

**Theory.** The **reflection principle** gives the joint distribution of Brownian motion and its
running maximum or minimum. This leads to the Reiner-Rubinstein (1991) closed forms for
continuously monitored barriers. The other engines reach the same price differently:

* **FD** puts the edge of the grid on the barrier and fixes the value there at the rebate.
* **MC** would miss crossings *between* time steps. It corrects for this with the
  Brownian-bridge crossing probability, where $a$ and $b$ are the log-distances to the barrier
  at the two ends of a step:

$$p_{hit} = \exp\left(-\frac{2ab}{\sigma^2\,\Delta t}\right)$$

**Test.** Ten values selected from Haug (2007), Table 4-13: S = 100, rebate 3, T = 0.5, r = 8%,
q = 4%, σ = 25%. All ten run on the analytic and FD engines. Four run on MC with 200,000 paths.

| Option | K | Barrier | Haug | Analytic | # | FD | # | MC | # |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Down-and-out call | 90 | 95 | 9.0246 | 9.02457 | 15 | 9.02457 | 25 | 9.02294 | 35 |
| Down-and-out call | 100 | 95 | 6.7924 | 6.79244 | 16 | 6.79242 | 26 | | |
| Down-and-out call | 110 | 95 | 4.8759 | 4.87586 | 17 | 4.87582 | 27 | | |
| Down-and-in call | 90 | 95 | 7.7627 | 7.76267 | 18 | 7.76278 | 28 | 7.77026 | 36 |
| Up-and-out call | 90 | 105 | 2.6789 | 2.67891 | 19 | 2.67891 | 29 | | |
| Up-and-in call | 90 | 105 | 14.1112 | 14.11117 | 20 | 14.11129 | 30 | | |
| Down-and-out put | 90 | 95 | 2.2798 | 2.27984 | 21 | 2.27983 | 31 | 2.27956 | 37 |
| Up-and-out put | 110 | 105 | 7.5187 | 7.51872 | 22 | 7.51873 | 32 | | |
| Down-and-in put | 100 | 95 | 6.5677 | 6.56771 | 23 | 6.56768 | 33 | | |
| Up-and-in put | 100 | 105 | 3.3721 | 3.37208 | 24 | 3.37206 | 34 | 3.37579 | 38 |

| Engine | Largest observed error | Tolerance |
|---|---:|---:|
| Analytic | 0.00004 | 0.0001 |
| FD | 0.00009 | 0.002 |
| MC | 0.0076 | 4 SE + 0.01 (0.019 to 0.110) |

### Test 39: In-out parity
`test_in_out_parity_no_rebate`

**Theory.** The barrier is either touched or not. Holding both a knock-in and a knock-out with no
rebate therefore always leaves exactly one vanilla option:

$$V_{in} + V_{out} = V_{vanilla}$$

**Test.** S = K = 100, r = 5%, q = 2%, σ = 30%, T = 1, for calls and puts with a down barrier at
85 and an up barrier at 120. **Observed** zero at machine precision in all four combinations;
tolerance 10⁻¹⁰.

### Test 40: Barrier already breached
`test_breached_barrier`

**Theory.** If spot is already through the barrier, the outcome is known. A knock-out is worth
its rebate and a knock-in is a vanilla option.

**Test.** Spot 80 with a down barrier at 85. The knock-out returns its rebate of exactly 2, and
the knock-in equals the European call, 1.859420.

---

## 6. Greeks, curves and volatility (tests 41–44)

### Test 41: Bump-and-revalue Greeks
`test_bump_greeks_match_analytic`

**Theory.** Greeks are partial derivatives of the price. The library moves an input, reprices and
takes a finite difference. For a central difference the error shrinks with the square of the bump:

$$\Delta \approx \frac{V(S+h) - V(S-h)}{2h} + O(h^2)$$

Black-Scholes has exact Greeks, so it can check the procedure used for every other product.

**Test.** European call, S = K = 100, r = 5%, q = 2%, σ = 20%, T = 1.

| Greek | Bumped | Closed form | Relative error | Tolerance |
|---|---:|---:|---:|---:|
| Delta | 0.586780 | 0.586851 | 0.012% | 0.05% |
| Gamma | 0.0189478 | 0.0189506 | 0.015% | 0.1% |
| Vega (per vol point) | 0.378999 | 0.379012 | 0.003% | 0.1% |
| Rho (per 1%) | 0.494581 | 0.494581 | below 0.001% | 0.01% |
| Theta (per day) | −0.0139517 | −0.0139433 | 0.060% | 2% |

Theta has a wider tolerance because it is a one-day, one-sided difference.

### Test 42: Single-curve bootstrap
`test_bootstrap_reprices_instruments`

**Theory.** Bootstrapping solves for one discount factor at a time so that each quoted instrument
has zero value. For a par swap with rate $c$:

$$c\sum_i \tau_i P(0,t_i) = 1 - P(0,T)$$

A correct curve must return the quotes it was built from.

**Test.** Three deposits (3M, 6M, 1Y) and three swaps (2Y, 5Y, 10Y). The test checks the 6M
deposit and all three swaps. **Observed** below 10⁻¹⁶; tolerance 10⁻¹² for the deposit and
10⁻¹⁰ for the swaps.

### Test 43: Sloped curve and volatility grid
`test_term_structure_consistency_fd_mc_vs_analytic`

**Theory.** A European option depends on rates only through the discount factor and forward at
expiry. Using one average rate (analytic) or a different forward rate at each step (FD) must
therefore give the same price.

**Test.** An 18-month call on a rising yield curve and a smile grid. Analytic price 12.341213.

| Engine | Computed | Observed | Tolerance |
|---|---:|---:|---:|
| FD | 12.341359 | +0.00015 | 0.002 |
| MC | 12.362436 | +0.02122 | 0.168 (4 SE) |

This equality holds for European payoffs **only**. See [section 9](#9-a-finding-analytic-barriers-on-sloped-curves).

### Test 44: Volatility interpolation
`test_vol_surface_interpolation`

**Theory.** The grid is linear in strike, linear in total variance $\sigma^2 T$ across expiries,
and flat beyond the outer strikes.

**Test.** Halfway between 20% and 30% the volatility is 25%. Far below the lowest strike it stays
at 20%. Both match to floating-point precision.

---

## 7. Multi-curve framework (tests 45–65)

Since 2008 one curve can no longer do every job. Collateralised cash flows are discounted on
overnight (OIS) curves, IBOR fixings are projected from their own curves, and foreign-currency
collateral needs curves implied from FX forwards. These tests use the bundled sample quotes,
which are **illustrative, not market data**.

| # | Test | Theory | What is checked | Result |
|---:|---|---|---|---|
| 45 | `test_sample_builds_all_currencies` | A full set needs a discount curve per currency, plus projection and FX-implied curves | USD, EUR, JPY, INR; EURIBOR 6M and TIBOR 6M; three FX-implied curves | All present |
| 46–49 | `test_ois_curves_reprice_inputs` (USD, EUR, JPY, INR) | The floating leg of an OIS is worth $P(0,t_s) - P(0,T)$, so par quotes determine the curve | All 45 deposit and OIS quotes reprice | Below 10⁻¹⁵ (tol. 10⁻¹³ deposits, 10⁻¹¹ swaps) |
| 50–51 | `test_projection_curves_reprice_inputs_with_ois_discounting` (EURIBOR 6M, TIBOR 6M) | Dual-curve pricing: project on the IBOR curve, discount on OIS | All 20 fixing, FRA and swap quotes reprice | Below 10⁻¹⁵ (tol. 10⁻¹¹) |
| 52 | `test_projection_sits_above_ois_by_the_ibor_ois_spread` | Term lending carries credit and liquidity risk, so IBOR normally exceeds OIS | EURIBOR 6M forwards exceed €STR forwards at 19 dates from 0.5 to 9.5 years | True at all 19 |
| 53 | `test_dual_curve_collapses_to_single_curve` | With identical quotes and conventions, two curves must become one | Projection and discount curves compared at 50 dates | Identical (atol. 10⁻¹²) |
| 54 | `test_ois_bootstrap_matches_single_curve_bootstrap` | The OIS and single-curve equations are the same | Both bootstraps on the same quotes | Identical (atol. 10⁻¹⁵) |
| 55 | `test_fra_bootstrap` | A FRA fixes the forward rate between two dates | The 1.0 × 1.5 year forward returns the 2.9% quote | Below 10⁻¹⁶ (tol. 10⁻¹³) |
| 56–58 | `test_fx_implied_curves_reprice_forwards` (EURUSD, USDJPY, USDINR) | Covered interest parity, below | All 28 FX forward quotes reprice | Relative error below 10⁻¹⁵ (tol. 10⁻¹²) |
| 59 | `test_cross_forward_is_triangulated` | No triangular arbitrage: $F_{EURINR} = F_{EURUSD} \times F_{USDINR}$ | Forwards at 0.25, 1 and 3 years, and cross spots | Relative error below 10⁻¹⁵ (tol. 10⁻¹²) |
| 60 | `test_implied_curve_known_side` | Round trip: forwards made from a known curve must return it | A flat 6.5% INR curve is recovered | Exact at machine precision (rtol. 10⁻¹³) |
| 61 | `test_basis_shows_between_ois_and_implied` | The gap between FX-implied and OIS rates is the cross-currency basis | The basis built into the sample: EUR −10 bp, JPY −30 bp, INR +25 bp | Recovered within 0.01 bp (tol. 0.05 bp) |
| 62 | `test_collateral_switch` | The discount rate follows the collateral currency | INR uses MIBOR OIS without foreign collateral and the implied curve with USD collateral; USD always uses SOFR | Correct curve each time |
| 63 | `test_fx_option_on_multicurve_market` | Put-call parity does not depend on how curves are built | Model forward equals the curve forward; parity for a 1Y USDINR option; Greeks are returned | Parity within 4 × 10⁻¹⁵ (tol. 10⁻¹⁰) |
| 64 | `test_barrier_mc_vs_analytic_on_curves` | On gently sloped curves, closed form and simulation should be close | 1Y EURUSD up-and-out call, K = 1.16, barrier 1.26 | −0.000096 (tol. 0.000164); see [section 9](#9-a-finding-analytic-barriers-on-sloped-curves) |
| 65 | `test_equity_discounting_on_ois` | Collateralised equity trades discount on local OIS | A JPY equity market uses the TONA curve | Correct curve |

**Covered interest parity** (tests 56–61). Investing at home, or converting, investing abroad and
selling forward, must earn the same once the cross-currency basis is in the curve:

$$F(0,T) = S_0\,\frac{P_{base}(0,T)}{P_{quote}(0,T)}$$

---

## 8. Indian market (tests 66–83)

Here the risk lies less in the formula than in the **dates**. A wrong holiday or expiry gives a
wrong time to expiry, and for a weekly option one day is a large part of its life.

### Calendars and dates

| # | Test | Basis | What is checked |
|---:|---|---|---|
| 66 | `test_calendar_and_adjustments` | Business-day rolling rules | Holi (3 Mar 2026) and a Saturday are closed; following, preceding and modified-following rolls; counting skips Guru Nanak Jayanti |
| 67 | `test_currency_calendar_includes_extra_closures` | The currency segment also closes on some bank holidays | 1 Apr 2026: currency closed, equity F&O open |
| 68 | `test_coverage_warning_outside_holiday_years` | A calendar must not silently guess | A date outside the loaded years raises a warning |
| 69 | `test_tenors_daycounts_schedule` | Day counts turn dates into interest | 31 Jan + 1M = 28 Feb; ACT/365F, ACT/360 and 30/360; a two-year semi-annual schedule has four periods |

### NSE expiries

| # | Test | Basis | What is checked |
|---:|---|---|---|
| 70 | `test_nifty_weekly_expiry_moves_to_monday_on_tuesday_holiday` | NIFTY weeklies expire on Tuesday, or the previous trading day | The 3 Mar 2026 expiry (Holi) moves to Monday 2 Mar |
| 71 | `test_monthly_expiry_last_tuesday_with_holiday` | Monthlies expire on the last Tuesday and settle T+1 | March 2026 moves to 30 Mar and settles 1 Apr; BANKNIFTY November moves to 23 Nov |
| 72 | `test_banknifty_has_no_weeklies` | Only NIFTY has weeklies among the configured indices | Every BANKNIFTY expiry is monthly |
| 73 | `test_usdinr_expiry_rules` | The last trading day is two business days before the month's last business day | December 2026: trading ends 29 Dec, settlement 31 Dec; the Christmas weekly moves to 24 Dec; no weekly in a monthly week |
| 74 | `test_find_expiry_rejects_non_expiry` | Invalid contracts must fail loudly | Wednesday 2 Dec 2026 is rejected for NIFTY |

### INR curves on real dates

| # | Test | Basis | What is checked | Result |
|---:|---|---|---|---|
| 75 | `test_dated_curves_reprice_all_quotes` | Bootstrap with real accrual periods | All 20 MIBOR and SOFR OIS quotes reprice | Below 10⁻¹³ (tol. 10⁻¹¹) |
| 76 | `test_mibor_ois_payment_frequency` | Configured MIBOR OIS convention | One payment up to 1Y, semi-annual beyond; T+1 start | Correct |
| 77 | `test_usdinr_forwards_repriced` | Covered interest parity from the spot date | All 10 USDINR forwards reprice; spot is T+2 | Relative error below 10⁻¹⁵ (tol. 10⁻¹²) |
| 78 | `test_inr_basis_visible_between_ois_and_implied` | Cross-currency basis | The sample's +25 bp basis at 1Y | 24.8 bp (tol. 3 bp) |

### NSE option pricing

| # | Test | Basis | What is checked | Result |
|---:|---|---|---|---|
| 79 | `test_nifty_option_time_and_lot_scaling` | Premium and Greeks scale with size; settlement dates need a discounting adjustment | 4.0 days to expiry; 2 lots × 65 = 130 units; T+1 settlement dates; settlement factor | All match |
| 80 | `test_intraday_on_expiry_day` | Time value remains until the market closes | 3 hours left at 12:30 on expiry day; valuing after 15:30 raises an error | 0.125 days; error raised |
| 81 | `test_usdinr_option_put_call_parity` | Put-call parity on the USD-collateral curve | USDINR monthly, K = 89, spot 88.50 | Within 5 × 10⁻¹⁵ (tol. 10⁻¹⁰) |
| 82 | `test_flat_rate_mode_matches_marketdata` | The NSE function must agree with the core engine | BANKNIFTY call on flat rates, priced both ways | 935.4543 both ways |
| 83 | `test_sample_quotes_file_is_valid_json` | Data integrity | The sample file loads and has its required sections | Valid |

**Settlement adjustment** (tests 79, 81 and 82). NSE premiums and payoffs are paid after the trade
and expiry dates, so the engine value is adjusted by discount factors:

$$V_{reported} = V_{engine}\cdot\frac{P(0,t_{settle})}{P(0,T)}\cdot\frac{1}{P(0,t_{premium})}$$

---

## 9. A finding: analytic barriers on sloped curves

Test 64 passes, but its MC price is 2.7 standard errors below the analytic price. While preparing
this guide we repeated it with 40 other random seeds to see whether that was chance. It is not:

| Method | Treatment of rates | Price |
|---|---|---:|
| Analytic | One average rate to expiry | 0.007949 |
| FD (1,600 × 1,600) | Forward rate at each step | 0.007853 |
| MC (mean of 40 seeds, 200,000 paths each) | Forward rate at each step | 0.007850 ± 0.000006 |

FD and MC agree with each other. The analytic price is **about 1.2% higher**.

**Why.** A barrier option depends on the whole path, so *when* the drift occurs matters, not only
its total. The closed form assumes constant rates and cannot see the slope of the curve. This is
a limit of the formula, not a coding error: on flat curves all three engines match Haug.

**What to do.** For barriers on sloped curves, select the **FD** or **MC** engine. The analytic
engine is the default for barriers, so this must be chosen explicitly.

**Effect on the test.** The fixed seed makes test 64 repeatable, but it would fail with some other
seeds. FD would be a better reference for it.

## 10. What the tests do not prove

Passing tests show that the code solves its stated model correctly. They do not show that the
model fits a particular market.

* **Constant volatility.** The smile selects a volatility but does not affect the dynamics.
  Barriers and digitals can be mispriced when the smile is steep.
* **Illustrative quotes.** Repricing tests show that the curve builder is self-consistent, not
  that the sample curves are realistic. The FX forwards were generated from the sample curves
  plus a chosen basis, so tests 61 and 78 recover a known input.
* **Test 52 describes the sample data.** IBOR above OIS is usual but is not a no-arbitrage law.
* **Indian conventions come from a configuration file** covering 2026. The tests check that the
  rules are applied correctly. Verify holidays, lot sizes and expiry rules against current NSE,
  CCIL, FIMMDA and RBI circulars.
* **Not covered:** the GUI, discretely monitored barriers, bump Greeks on the numerical engines
  against a reference, extreme inputs, and comparison with a third-party library or live prices.
* **Not independent.** The tests were written alongside the library, with AI assistance (Claude
  Code). They do not replace independent model validation.

The full list of limitations is in [Technical Documentation, section 10](TECHNICAL.md#10-known-limitations-and-model-risk).

## 11. Run the tests yourself

```bash
git clone https://github.com/pi-theta-analytics-consulting/Derivatives-Pricer
cd Derivatives-Pricer
pip install ".[dev]"

python -m pytest -q                   # all 83 tests, about 15 seconds
python -m pytest -v                   # list every case by name
python -m pytest -v -k barrier        # only tests with "barrier" in the name
python -m pytest tests/test_india.py  # only the Indian market tests
```

The tests are in the repository and are not installed by `pip install derivpricer`. GitHub Actions
runs them on every push with Python 3.10, 3.11, 3.12 and 3.13
([latest runs](https://github.com/pi-theta-analytics-consulting/Derivatives-Pricer/actions/workflows/tests.yml)).

The numbers here are our own sequence, grouped by topic; pytest runs the files in a different order.

## 12. References

* Black, F. and Scholes, M. (1973). The Pricing of Options and Corporate Liabilities. *Journal of Political Economy* 81(3).
* Merton, R. C. (1973). Theory of Rational Option Pricing. *Bell Journal of Economics and Management Science* 4(1).
* Cox, J., Ross, S. and Rubinstein, M. (1979). Option Pricing: A Simplified Approach. *Journal of Financial Economics* 7(3).
* Garman, M. and Kohlhagen, S. (1983). Foreign Currency Option Values. *Journal of International Money and Finance* 2(3).
* Rannacher, R. (1984). Finite Element Solution of Diffusion Problems with Irregular Data. *Numerische Mathematik* 43.
* Reiner, E. and Rubinstein, M. (1991). Breaking Down the Barriers. *Risk* 4(8).
* Longstaff, F. and Schwartz, E. (2001). Valuing American Options by Simulation: A Simple Least-Squares Approach. *Review of Financial Studies* 14(1).
* Glasserman, P. (2003). *Monte Carlo Methods in Financial Engineering*. Springer.
* Haug, E. G. (2007). *The Complete Guide to Option Pricing Formulas*, 2nd ed. McGraw-Hill.
* Ametrano, F. and Bianchetti, M. (2013). Everything You Always Wanted to Know About Multiple Interest Rate Curve Bootstrapping but Were Afraid to Ask. SSRN.
* Hull, J. C. *Options, Futures, and Other Derivatives*. Pearson.
