# Single-Stock Implied Volatility Shock Mapping — Mathematics and Methodology

*Technical note supporting a model validation review. Mathematics and methodology only; numerical examples are illustrative and are not portfolio evidence.*

---

## Contents

1. [Methodology under review](#1-methodology-under-review)
2. [Factor-model foundations and the bridging assumption](#2-factor-model-foundations-and-the-bridging-assumption)
3. [Candidate mappings](#3-candidate-mappings)
4. [Analytical results](#4-analytical-results)
5. [Worked example](#5-worked-example)
6. [Return volatility versus implied volatility](#6-return-volatility-versus-implied-volatility)
7. [Empirical validation design](#7-empirical-validation-design)
8. [Validation issue (draft sketch)](#8-validation-issue-draft-sketch)
9. [Literature](#9-literature)
10. [Notation](#10-notation)

---

## 1. Methodology under review

### 1.1 Inputs

| Symbol | Meaning | Measure / source |
|---|---|---|
| $IV_{i,0}$ | Baseline implied volatility of stock $i$ (stock-specific) | Risk-neutral ($\mathbb{Q}$); market-implied |
| $IV_{m,0}$ | Baseline implied volatility of the mapped index | $\mathbb{Q}$; market-implied |
| $\Delta IV_m$ | Index implied volatility shock from the upstream scenario-expansion model | Scenario output |
| $\beta_i$ | Equity **return** beta of stock $i$ to the index | Physical ($\mathbb{P}$); historical estimate |
| $b_i$ | Scenario beta actually applied (a transform of $\beta_i$) | Scenario-set specific |

**Open item.** It is still to be confirmed which point of the stock's implied volatility the baseline $IV_{i,0}$ is taken from: at-the-money IV, the IV at each option's own strike and maturity (revalued IV), or a fixed point on the surface. Sections 4.5 and 7 show that the answer matters.

### 1.2 Mapping as implemented

```math
\Delta IV_i = b_i\,\Delta IV_m,
\qquad
IV_{i,s} = \max\!\bigl(0,\; IV_{i,0} + b_i\,\Delta IV_m\bigr).
```

The stressed stock IV is the stock-specific baseline IV plus a beta-scaled index IV shock, floored at zero. If the mapped index shock or the beta is missing, a fallback hierarchy applies: a broader-level shock, scaled or unscaled. An unscaled fallback is equivalent to $b_i = 1$.

The mapping therefore combines a $\mathbb{Q}$-measure baseline and shock with a $\mathbb{P}$-measure scaling coefficient.

### 1.3 Scenario beta variants

- **Scenario set A:** a "stress-adjusted beta". Its definition and calibration are not documented.
- **Scenario set B:** a linear transform of the input beta,

```math
b_i = \frac{\beta_i - 0.33}{0.67}.
```

### 1.4 Unit of the index shock

The index shock field is labelled as a *log* shock, but it is applied as an *additive* change in vol points. The two conventions are:

```math
\text{Additive:}\quad IV_{m,s} = IV_{m,0} + \Delta IV_m,
\qquad
\text{Log:}\quad IV_{m,s} = IV_{m,0}\,e^{s_m},\;\; s_m = \ln\frac{IV_{m,s}}{IV_{m,0}}.
```

---

## 2. Factor-model foundations and the bridging assumption

### 2.1 Single-factor return model (physical measure)

```math
r_i = \alpha_i + \beta_i r_m + \epsilon_i,
\qquad \mathrm{Cov}(r_m,\epsilon_i)=0,
```

```math
\sigma_i^2 = \beta_i^2\sigma_m^2 + \sigma_\epsilon^2,
\qquad
\rho_{i,m} = \frac{\beta_i\sigma_m}{\sigma_i},
\qquad
R_i^2 = \rho_{i,m}^2 = \frac{\beta_i^2\sigma_m^2}{\sigma_i^2}.
```

So $\sigma_i = \lvert\beta_i\rvert\sigma_m$ only when $\sigma_\epsilon = 0$. In general, return beta is not a volatility sensitivity.

### 2.2 Local sensitivity (beta and residual variance held fixed)

```math
\frac{\partial \sigma_i}{\partial \sigma_m} = \frac{\beta_i^2\sigma_m}{\sigma_i} = \beta_i\,\rho_{i,m} \;\ge\; 0,
\qquad
\frac{\partial \ln\sigma_i}{\partial \ln\sigma_m} = R_i^2 \in [0,1].
```

To first order, $\Delta\sigma_i \approx \beta_i\rho_{i,m}\Delta\sigma_m$. The sensitivity is $\beta_i\rho_{i,m}$, not $\beta_i$, and it is never negative, whatever the sign of $\beta_i$.

### 2.3 Bridging assumption: applying the decomposition to implied volatility

Every vol in the implemented mapping is an implied vol. To use the factor algebra with implied vols, assume a single-factor structure in implied variance with loading $\beta_i^{\mathbb{Q}}$:

```math
IV_i^2 = \bigl(\beta_i^{\mathbb{Q}}\bigr)^2 IV_m^2 + IV_{\epsilon,i}^2,
\qquad IV_{\epsilon,i}^2 \ge 0. \qquad \text{(A1)}
```

Using the historical return beta in (A1) adds a second assumption:

```math
\beta_i^{\mathbb{Q}} = \beta_i^{\mathbb{P}} \;(\text{or the transform } b_i). \qquad \text{(A2)}
```

Neither (A1) nor (A2) holds by construction. Section 6 covers (A1) and Section 4.4 covers (A2). Everything in Sections 3–5 is conditional on both.

Under (A1)–(A2), the baseline implies a **hybrid correlation** and a **baseline residual implied variance**:

```math
\tilde\rho_i = \frac{\beta_i\, IV_{m,0}}{IV_{i,0}},
\qquad
IV_{\epsilon,i,0}^2 = IV_{i,0}^2 - \beta_i^2 IV_{m,0}^2 = IV_{i,0}^2\bigl(1-\tilde\rho_i^{\,2}\bigr).
```

Nothing forces $\lvert\tilde\rho_i\rvert \le 1$, because $\beta_i$ is a $\mathbb{P}$ estimate and the two IVs are $\mathbb{Q}$ quantities (Section 4.3).

---

## 3. Candidate mappings

Write $\Delta = \Delta IV_m$, $IV_{m,s} = IV_{m,0}+\Delta$, and drop the subscript $i$ where this is unambiguous.

### 3.1 M1: additive beta scaling (implemented)

```math
IV_{i,s}^{(1)} = \max\bigl(0,\; IV_{i,0} + b\,\Delta\bigr).
```

### 3.2 M2: total-volatility scaling (alternative raised in discussion)

```math
IV_{i,s}^{(2)} = b\, IV_{m,s}.
```

With a zero shock ($\Delta = 0$), $IV_{i,s}^{(2)} = bIV_{m,0} = \tilde\rho IV_{i,0}$. This differs from $IV_{i,0}$ unless $\tilde\rho = 1$, so M2 does not return the baseline when nothing is shocked. It is valid only if residual implied variance is zero. **M2 is rejected on this ground.**

### 3.3 M3: constant-residual-variance challenger

Hold $\beta$ and $IV_\epsilon^2$ fixed and difference (A1) across regimes:

```math
IV_{i,s}^{(3)} = \sqrt{\,IV_{i,0}^2 + \beta^2\bigl(IV_{m,s}^2 - IV_{m,0}^2\bigr)}.
```

M3 returns the baseline exactly at $\Delta = 0$. It isolates the systematic variance passed through from the index and is defined only when the term under the root is non-negative. To first order:

```math
IV_{i,s}^{(3)} \approx IV_{i,0} + \beta\tilde\rho\,\Delta.
```

M3 is a **benchmark that follows from stated assumptions**. It is not an established IV model, and it should not be prescribed as a remediation without empirical support.

### 3.4 M4: general regime-dependent case

Equal residual implied variance in baseline and stress has no general justification: idiosyncratic risk can rise or fall in stress, and beta can change too. If (A1) holds separately in each regime:

```math
IV_{i,s}^2 = IV_{i,0}^2 + \beta_s^2 IV_{m,s}^2 - \beta_0^2 IV_{m,0}^2 + IV_{\epsilon,s}^2 - IV_{\epsilon,0}^2.
```

If $\beta$ and $IV_\epsilon$ are smooth functions of $IV_m$, the total derivative is:

```math
\frac{dIV_i}{dIV_m}
= \underbrace{\frac{\beta^2 IV_m}{IV_i}}_{\text{systematic}}
+ \underbrace{\frac{\beta\, IV_m^2}{IV_i}\frac{d\beta}{dIV_m}}_{\text{beta drift}}
+ \underbrace{\frac{IV_\epsilon}{IV_i}\frac{dIV_\epsilon}{dIV_m}}_{\text{residual co-movement}}.
```

The last two terms can have either sign. **Without further assumptions or evidence, no general direction of bias follows** for M1 relative to the true sensitivity.

A one-parameter version scales residual volatility by $k$ in stress:

```math
IV_{i,s}^{(3k)} = \sqrt{\,\beta^2 IV_{m,s}^2 + k^2\, IV_{\epsilon,0}^2\,}, \qquad k=1 \Rightarrow \text{M3}.
```

### 3.5 M5: multiplicative (log-shock) variants

If the upstream shock is a log shock $s_m$:

```math
\text{M5a (beta-scaled log):}\quad IV_{i,s} = IV_{i,0}\, e^{\,b\,s_m},
\qquad
\text{M5b (elasticity-consistent):}\quad IV_{i,s} \approx IV_{i,0}\, e^{\,\tilde\rho^{2} s_m}.
```

M5b applies the factor-model elasticity $\partial\ln IV_i/\partial\ln IV_m = \tilde\rho^{2}$ from Section 2.2.

---

## 4. Analytical results

### 4.1 Residual variance implied by M1

Treat M1 as if it came from (A1) with $\beta$ held fixed, and solve for the stressed residual implied variance that M1 requires:

```math
\Delta IV_\epsilon^2
= \bigl(IV_{i,0}+\beta\Delta\bigr)^2 - IV_{i,0}^2 - \beta^2\bigl(IV_{m,s}^2 - IV_{m,0}^2\bigr)
= 2\beta\Delta\bigl(IV_{i,0} - \beta IV_{m,0}\bigr)
= 2\beta\Delta\, IV_{i,0}\bigl(1-\tilde\rho\bigr).
```

The $\Delta^2$ terms cancel exactly. This gives an ordering of M1 and M3:

```math
\mathrm{sign}\!\Bigl(IV_{i,s}^{(1)} - IV_{i,s}^{(3)}\Bigr) = \mathrm{sign}\!\Bigl(\beta\,\Delta\,(1-\tilde\rho)\Bigr).
```

| Case | M1 vs M3 |
|---|---|
| $\beta>0,\ \Delta>0,\ \tilde\rho<1$ (vol-up, consistent baseline) | M1 > M3 |
| $\beta>0,\ \Delta<0,\ \tilde\rho<1$ (vol-down) | M1 < M3 |
| $\tilde\rho = 1$ | M1 = M3 |
| $\beta>0,\ \Delta>0,\ \tilde\rho>1$ (inconsistent baseline, Section 4.3) | M1 < M3 |

M1 is the $\tilde\rho = 1$ limit of M3. Relative to M3's first-order sensitivity, it scales the shock up by roughly $1/\tilde\rho$. This is a conditional interpretation: it does not show that the model calibrates or stresses a residual IV component.

### 4.2 Sign of the sensitivity and negative scenario betas

Under (A1), the sensitivity $\beta\tilde\rho = \beta^2 IV_m / IV_i$ is never negative, because systematic implied variance depends on $\beta^2$. M1 multiplies by $b$, not $\lvert b\rvert$, so a name with $b<0$ gets an IV **decrease** in a vol-up scenario. That contradicts the factor-model sign. The zero floor stops IV going negative but does not fix the sign of the shock.

### 4.3 Hybrid correlation above one

Because $\beta$ is a $\mathbb{P}$ estimate and the IVs are $\mathbb{Q}$ quantities, the baseline can be internally inconsistent:

```math
\lvert\beta\rvert\, IV_{m,0} > IV_{i,0}
\;\Longleftrightarrow\; \lvert\tilde\rho\rvert > 1
\;\Longleftrightarrow\; IV_{\epsilon,0}^2 < 0.
```

When this happens:

- The factor decomposition of the baseline breaks down, and M3 loses its interpretation, even where it can still be evaluated.
- In vol-up scenarios M1 falls *below* M3 (Section 4.1).
- In vol-down scenarios M3 can be undefined, because the term under the root goes negative.

The frequency of $\lvert\tilde\rho\rvert>1$ across the portfolio is a diagnostic in its own right (Section 7.4).

### 4.4 The Scenario Set B beta transform

The Blume (1971, 1975) shrinkage adjustment is $\beta^{\text{adj}} = 0.67\beta^{\text{raw}} + 0.33$. The Scenario Set B transform is exactly its inverse:

```math
b = \frac{\beta - 0.33}{0.67} \quad\Longleftrightarrow\quad \beta = 0.67\,b + 0.33.
```

- If the input $\beta$ is **already Blume-adjusted**, the transform gives back the raw beta. The reason for undoing the shrinkage in a stress setting still needs to be documented.
- If the input $\beta$ is **raw**, the transform applies a reverse shrinkage that is not intended. Betas are pushed away from 1 by a factor of $1/0.67 \approx 1.49$ (for example, $\beta = 1.5 \mapsto 1.746$).
- Either way, $b<0$ for every $\beta<0.33$ ($\beta=0 \mapsto b=-0.49$), so Section 4.2 applies to all low-beta names, not only to names with negative beta.

| Input $\beta$ | 0.00 | 0.20 | 0.33 | 0.50 | 1.00 | 1.50 |
|---|---|---|---|---|---|---|
| $b$ | −0.493 | −0.194 | 0.000 | 0.254 | 1.000 | 1.746 |

(A2) is a separate gap: a return beta, raw or adjusted, is not an implied-volatility loading.

### 4.5 Strike-level shape effects

Suppose $IV_{i,0}$ is the IV of each option at its own strike $K$ and maturity $T$.

- Under **M1**, $\partial IV_{i,s}/\partial IV_{i,0} = 1$. Every strike moves by the same number of vol points, so the shape of the skew and term structure is preserved in absolute terms.
- Under **M3**, $\partial IV_{i,s}/\partial IV_{i,0} = IV_{i,0}/IV_{i,s} < 1$ for a vol-up shock. Strikes with higher baseline IV receive smaller shocks, so the skew flattens in absolute terms.

The two mappings therefore differ in vega, vanna and volga exposures as well as in level. Either behaviour can be defended, but it should be a documented choice.

### 4.6 Unit consistency of the index shock

If the shock field is a log shock $s_m$ but is applied as additive vol points, the error grows with the size of the shock. For an index move from 20% to 40%, $s_m = \ln 2 = 0.693$. Read as additive, that is 69.3 vol points before beta scaling, against an intended 20 points. The unit must be confirmed end to end, from the upstream scenario model through to the mapping.

---

## 5. Worked example

**Inputs:** $IV_{m,0}=20$%, $IV_{m,s}=40$% ($\Delta=+20$ vol points, $s_m=\ln 2$), $IV_{i,0}=35$%, and $\beta = b = 1.5$, positive and the same for every method, for illustration only.

**Derived baseline quantities:**

```math
\tilde\rho = \frac{1.5\times 0.20}{0.35} = 0.857,
\quad \tilde\rho^{\,2} = 0.735,
\quad \beta\tilde\rho = 1.286,
\quad IV_{\epsilon,0}^2 = 0.1225 - 0.09 = 0.0325 \;(IV_{\epsilon,0}=18.03\%).
```

### 5.1 Stressed IV by method

| Method | Formula | Stressed IV |
|---|---|---|
| M1: additive (implemented) | $0.35 + 1.5\times0.20$ | **65.00%** |
| M3: constant residual variance | $\sqrt{0.1225 + 2.25\times(0.16-0.04)} = \sqrt{0.3925}$ | **62.65%** |
| M3, first-order | $0.35 + 1.286\times0.20$ | 60.71% |
| M2: total-vol scaling | $1.5\times0.40$ | 60.00% |
| M5b: elasticity-consistent log | $0.35\times 2^{0.735}$ | 58.24% |
| M5a: beta-scaled log | $0.35\times 2^{1.5}$ | 98.99% |

In this example, M1 exceeds M3 by **2.35 vol points**.

### 5.2 Residual variance implied by M1

```math
IV_{\epsilon,s}^2 = 0.65^2 - 2.25\times0.16 = 0.0625 \;(IV_{\epsilon,s}=25\%),
\qquad
\Delta IV_\epsilon^2 = 2(1.5)(0.20)(0.35-0.30) = 0.03 \;(+92.3\%).
```

### 5.3 Residual-multiplier sensitivity (M3k)

$IV_{i,s} = \sqrt{0.36 + 0.0325k^2}$:

| $k$ | 0.5 | 1.0 | 1.387 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|---|---|
| Stressed IV | 60.67% | 62.65% | **65.00%** (= M1) | 65.81% | 70.00% | 80.78% |

M1 matches a challenger in which residual implied volatility rises by about 39% ($k \approx 1.387$). Depending on $k$, M1 can sit above or below the challenger. No value of $k$ has been calibrated empirically.

### 5.4 Inconsistent baseline ($\tilde\rho>1$)

Same inputs, but with $IV_{i,0}=25$%:

```math
\tilde\rho = 1.2,\qquad IV_{\epsilon,0}^2 = 0.0625-0.09 = -0.0275 < 0,
```

```math
\text{M1} = 55.00\%,\qquad \text{M3} = \sqrt{0.0625+0.27} = 57.66\%.
```

The ordering is reversed and the decomposition of the baseline is not meaningful.

### 5.5 Skew effect (strike-level baseline)

Two strikes with baseline IVs of 40% and 35% (a 5-point skew):

| | 40% strike | 35% strike | Skew |
|---|---|---|---|
| M1 | 70.00% | 65.00% | 5.00 pts |
| M3 | 65.57% | 62.65% | 2.92 pts |

---

## 6. Return volatility versus implied volatility

1. **Different measures.** $\beta_i$ is estimated from historical returns under $\mathbb{P}$. Implied vols are option prices quoted in a common unit, under $\mathbb{Q}$. They carry variance risk premia, jump and event risk, and maturity and moneyness effects.
2. **IV is not implied variance.** A single Black–Scholes IV at one strike, squared, is not in general a risk-neutral expected variance that can be added up. The quantity closest to an additive variance is model-free implied variance, which is the price of a variance swap:
   ```math
   \mathrm{VAR}^{\mathbb{Q}}_{t,T} = \frac{2e^{rT}}{T}\left[\int_0^{F}\frac{P(K)}{K^2}\,dK + \int_{F}^{\infty}\frac{C(K)}{K^2}\,dK\right].
   ```
   The factor algebra in (A1) is most defensible in these units. Applying it strike by strike to Black–Scholes IV needs a further assumption.
3. **Variance risk premium mismatch.** Index implied variance typically carries a larger variance risk premium than single-stock implied variance, partly because investors price correlation risk. A $\mathbb{P}$ beta scaled against $\mathbb{Q}$ vols therefore picks up a bias set by the ratio of the premia. Its sign depends on the name and the regime and is not known in advance. This is one reason $\tilde\rho$ can exceed 1.
4. **Option-implied beta.** Under (A1) in $\mathbb{Q}$, with zero idiosyncratic skewness, a forward-looking beta can be recovered from implied moments:
   ```math
   \beta_i^{\mathbb{Q}} = \left(\frac{\mathrm{SKEW}_i^{\mathbb{Q}}}{\mathrm{SKEW}_m^{\mathbb{Q}}}\right)^{1/3}\left(\frac{\mathrm{VAR}_i^{\mathbb{Q}}}{\mathrm{VAR}_m^{\mathbb{Q}}}\right)^{1/2}.
   ```
   An alternative is to estimate it from implied volatilities combined with an implied correlation matrix. This gives a $\mathbb{Q}$-consistent benchmark for (A2).
5. **Maturity and moneyness matching.** The index shock, the index baseline and the stock baseline must refer to the same tenor and comparable moneyness. Otherwise term-structure and skew differences enter $\tilde\rho$ and the mapping directly.
6. **The three concepts are distinct.** Return beta, conditional return-volatility sensitivity and empirical IV sensitivity are three different objects. Showing that two of them agree does not validate the third.

---

## 7. Empirical validation design

### 7.1 Base specification

For stock $i$, using matched tenor and moneyness and a horizon $h$ consistent with the scenario horizon:

```math
\Delta IV_{i,t} = \alpha_i + \gamma_i\,\Delta IV_{m,t} + u_{i,t}.
```

Estimate it in absolute vol points, and also in logs ($\Delta\ln IV$) so that the result can be checked against the M5 variants and the shock unit.

### 7.2 Regime interaction

```math
\Delta IV_{i,t} = \alpha_i + \gamma_1\,\Delta IV_{m,t} + \gamma_2\,D_t\,\Delta IV_{m,t} + \gamma_3\,D_t + u_{i,t},
```

Here $D_t$ is a stress-regime indicator, for example historical stress windows or index IV above a threshold. The normal-regime sensitivity is $\gamma_1$ and the stressed sensitivity is $\gamma_1 + \gamma_2$. Allow for asymmetry by splitting $\Delta IV_{m,t}$ into its positive and negative parts.

### 7.3 Hypotheses

| Hypothesis | What it tests |
|---|---|
| $H_0:\ \gamma_1+\gamma_2 = b_i$ | The implemented scaling in stress |
| $H_0:\ \gamma_1+\gamma_2 = \beta_i\tilde\rho_i$ | The M3 first-order sensitivity |
| $H_0:\ \gamma_1+\gamma_2 = \beta_i^{\mathbb{Q}}\rho^{\mathbb{Q}}_i$ | Option-implied benchmark (Section 6.4) |
| $H_0:\ \alpha_i = 0,\ \gamma_3 = 0$ jointly with the slope | The full implemented prediction (zero intercept) |
| $H_0:\ \gamma_2 = 0$ | Stability of sensitivity across regimes |
| Sign test on names with $b_i<0$ | Whether observed IV moves have the sign M1 implies (Section 4.2) |

Use Wald tests with standard errors that are robust to heteroskedasticity and autocorrelation (Newey–West, or Hansen–Hodrick for overlapping horizons). In panel form, cluster by date and by firm.

### 7.4 Diagnostics on the portfolio

- The distribution of $\tilde\rho_i$ and the share of names with $\lvert\tilde\rho_i\rvert > 1$.
- The share of names with $b_i < 0$ and with input $\beta_i < 0.33$.
- How often the zero floor binds.
- The contribution of fallback mappings to the population.

### 7.5 Bucketing and samples

- Buckets: $\tilde\rho^{2}$ (or $R^2$), beta, sector, capitalisation, tenor, moneyness, and liquidity of the option market.
- Samples: historical stress episodes (for example 2008, March 2020, 2022) and normal periods. Estimate in-sample and evaluate out-of-sample.

### 7.6 Forecast comparison

Predict realised stressed IV with M1, M3, M3k (with $k$ estimated), M5b and the fitted regression. Compare RMSE and MAE, Diebold–Mariano tests, and **tail errors** (quantiles of the prediction error, and quantile regression of $\Delta IV_i$ on $\Delta IV_m$).

### 7.7 Materiality

Fully revalue the affected portfolio, with spot shocks applied at the same time, under at least:

1. M1 as implemented
2. M1 with $\lvert b_i\rvert$, or $b_i$ floored at zero
3. M3
4. The empirically fitted mapping

Report the change in stressed valuation and downstream exposure by bucket. Show separately the names with $b_i<0$, input $\beta_i<0.33$, and $\lvert\tilde\rho_i\rvert>1$. Overstating IV is not automatically conservative: whether it raises or lowers exposure depends on the direction of the position and on netting. Full revaluation captures vega, vanna and volga effects that linear vega slides miss.

### 7.8 Limitations

- There are few independent stress observations, and overlapping horizons induce serial dependence.
- The beta is estimated with error, which biases regressions on beta-scaled regressors (errors-in-variables).
- Option data quality and liquidity are uneven for single names, especially in stress.
- Survivorship and changes in constituents affect the sample.
- A fitted coefficient is a historical association. It is not a causal or extreme-scenario sensitivity, and extrapolating it beyond the observed range of shocks needs its own justification.

---

## 8. Validation issue (draft sketch)

*This is a rough sketch to be refined once the open items are resolved. Severity is not yet assigned. Nothing in it has been independently verified against the model documentation, calibration evidence, data lineage or portfolio materiality.*

**Title.** Insufficient substantiation of the methodology for deriving single-stock implied volatility shocks.

**Description.** Single-stock stressed implied volatility is set equal to the stock-specific baseline IV plus the index IV shock scaled by a scenario beta, floored at zero (Section 1.2). The scenario beta is derived from a historical equity return beta. Neither the mapping nor the beta transforms are described in the model documentation.

**Observations.**

1. **Theoretical basis not demonstrated.** A return beta is not an implied-volatility sensitivity. Under a single-factor decomposition applied to implied variance, the first-order sensitivity is $\beta\tilde\rho$, not $\beta$ (Section 2.2). The implemented mapping corresponds to the $\tilde\rho = 1$ limit of a constant-residual-variance benchmark (Section 4.1). This does not show that the mapping is wrong. It does show that its equivalence to a factor-consistent sensitivity has not been established, and that it rests on assumptions (A1) and (A2), which are not documented.
2. **Measure mismatch.** The baseline and the shock are risk-neutral implied volatilities, while the scaling coefficient is a physical-measure return beta. The baseline can be internally inconsistent ($\lvert\tilde\rho\rvert>1$, Section 4.3), and variance risk premium differences between the index and single names are not addressed (Section 6).
3. **Scenario Set B beta transform.** The transform $b=(\beta-0.33)/0.67$ inverts the Blume adjustment. Whether the input is already adjusted is not documented. If it is raw, the transform pushes betas away from 1 without intending to. For all inputs below 0.33 it produces negative betas (Section 4.4).
4. **Sign of the shock.** The shock is scaled by $b$, not $\lvert b\rvert$, so names with $b<0$ receive IV decreases in vol-up scenarios. This contradicts the factor-model sign (Section 4.2). The zero floor hides the most extreme cases but does not correct the direction.
5. **Scenario Set A beta.** The stress-adjusted beta has no documented definition or calibration evidence.
6. **Shock units.** The index shock field is labelled as a log shock but is applied as additive vol points. If the label is accurate, the resulting error is large (Section 4.6).
7. **Strike and maturity treatment.** The point of the stock's implied volatility used as the baseline (ATM, per-strike revalued, or a surface point) is not confirmed. The additive mapping keeps the absolute shape of the skew, and that is an implicit modelling choice (Section 4.5).
8. **No empirical benchmarking.** No evidence has been provided that the beta scaling matches observed single-stock IV responses to index IV moves, either in normal periods or in stress.

**Potential impact.** Misstated stressed option valuations and vega and higher-order exposures, which carry through to downstream stress loss and credit exposure measures. The direction of the impact is not known in advance. It depends on $\tilde\rho$, the sign of $b$, the direction of the shock and the direction of the portfolio position. Errors pass straight through where vol shocks feed vega slides. Materiality has not yet been quantified.

**Required actions for Model Development.**

1. Document the IV shock mapping, the beta transforms for each scenario set, the fallback hierarchy and the floor, together with the theoretical rationale and the assumptions made.
2. Confirm the units and lineage of the index shock from the upstream scenario model through to the mapping.
3. Confirm whether the input beta to the Scenario Set B transform is raw or Blume-adjusted, and justify the transform for IV stress.
4. Address negative and low betas: use $\lvert b\rvert$, floor $b$ at zero, or justify the current treatment.
5. Provide empirical evidence (Section 7) that the scaling is fit for purpose in stressed regimes, benchmarked against at least one alternative mapping.
6. Quantify the materiality of alternative mappings through full revaluation (Section 7.7).

**Questions for Model Development.**

- Which stock IV is used as the baseline: ATM, per-strike, or a surface point? At which tenor?
- Is the index shock additive vol points or a log change? What horizon and tenor does it refer to?
- How is the Scenario Set A stress-adjusted beta defined, estimated and calibrated?
- Is the input beta to the Scenario Set B transform raw or adjusted? What was the reason for inverting the adjustment?
- How many names have $b<0$, have input $\beta<0.33$, or hit the zero floor? How many rely on fallback mappings?
- Was any IV-on-IV evidence, or any alternative mapping, considered during development?

**Points not to overstate.** The current evidence does not show that the methodology is wrong, that constant residual variance is realistic, or that the bias has a known direction. The strongest challenge available now is that no theoretical equivalence has been demonstrated and that empirical substantiation is needed.

---

## 9. Literature

*Check the bibliographic details before citing.*

- **Beta adjustment:** Blume, M. (1971), "On the Assessment of Risk", *Journal of Finance*; Blume, M. (1975), "Betas and Their Regression Tendencies", *Journal of Finance*; Vasicek, O. (1973), "A Note on Using Cross-Sectional Information in Bayesian Estimation of Security Betas", *Journal of Finance*.
- **Factor structure in option prices and implied volatility:** Duan, J.-C. and Wei, J. (2009), "Systematic Risk and the Price Structure of Individual Equity Options", *Review of Financial Studies*; Christoffersen, P., Fournier, M. and Jacobs, K. (2018), "The Factor Structure in Equity Options", *Review of Financial Studies*.
- **Option-implied beta and correlation:** Chang, B.-Y., Christoffersen, P., Jacobs, K. and Vainberg, G. (2012), "Option-Implied Measures of Equity Risk", *Review of Finance*; Buss, A. and Vilkov, G. (2012), "Measuring Equity Risk with Option-Implied Correlations", *Review of Financial Studies*.
- **Variance and correlation risk premia:** Carr, P. and Wu, L. (2009), "Variance Risk Premiums", *Review of Financial Studies*; Driessen, J., Maenhout, P. and Vilkov, G. (2009), "The Price of Correlation Risk: Evidence from Equity Options", *Journal of Finance*.
- **Model-free implied variance and moments:** Britten-Jones, M. and Neuberger, A. (2000), "Option Prices, Implied Price Processes, and Stochastic Volatility", *Journal of Finance*; Bakshi, G., Kapadia, N. and Madan, D. (2003), "Stock Return Characteristics, Skew Laws, and the Differential Pricing of Individual Equity Options", *Review of Financial Studies*.
- **Common variation in idiosyncratic volatility:** Herskovic, B., Kelly, B., Lustig, H. and Van Nieuwerburgh, S. (2016), "The Common Factor in Idiosyncratic Volatility", *Journal of Financial Economics*.
- **Inference:** Newey, W. and West, K. (1987), *Econometrica*; Diebold, F. and Mariano, R. (1995), "Comparing Predictive Accuracy", *Journal of Business & Economic Statistics*.

---

## 10. Notation

| Symbol | Definition |
|---|---|
| $IV_{i,0},\ IV_{i,s}$ | Baseline and stressed implied volatility of stock $i$ |
| $IV_{m,0},\ IV_{m,s}$ | Baseline and stressed implied volatility of the index |
| $\Delta = \Delta IV_m$ | Additive index IV shock (vol points) |
| $s_m$ | Log index IV shock, $\ln(IV_{m,s}/IV_{m,0})$ |
| $\beta_i$ | Historical ($\mathbb{P}$) return beta |
| $b_i$ | Scenario beta applied in the mapping |
| $\beta_i^{\mathbb{Q}}$ | Option-implied beta |
| $\tilde\rho_i$ | Hybrid correlation $\beta_i IV_{m,0}/IV_{i,0}$ |
| $IV_{\epsilon,i}^2$ | Residual (idiosyncratic) implied variance under (A1) |
| $k$ | Stress multiplier on residual implied volatility |
| $\gamma$ | Empirical IV-on-IV sensitivity |
