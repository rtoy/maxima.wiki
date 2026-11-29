# Accurate Computation of `elliptic_pi`

This document records the work on bug [#5904](https://sourceforge.net/p/maxima/bugs/5904/), accuracy problems in `elliptic_pi` and `carlson_rj` for arguments where an intermediate quantity cancels, and the changes to `src/ellipt.lisp` that fix them. It also covers bug [#5908](https://sourceforge.net/p/maxima/bugs/5908/), which affects `elliptic_f` and `elliptic_e` as well, and the evaluation of `carlson_rj` for complex arguments where Carlson's duplication algorithm is not valid. It explains what was wrong, the algorithms now used, and the measurements behind them.

The changes are in `src/ellipt.lisp` and `tests/rtest_elliptic.mac`. Measurements are from SBCL 2.2.9 against [mpmath](https://mpmath.org/) references at the exact double or bigfloat inputs. The tests also pass on CMUCL, CCL and ECL. On CLISP and on GCL 2.7, six of the new tests are expected failures ([Section 8](#s8)).

Errors are given in ulps of the exact value, with 53 bits for double floats and 109 bits for bigfloats at `fpprec : 32`. The real and imaginary parts of a complex value are measured separately, each in ulps of that part.

Write $\Pi(n;\phi\,|\,m)$ for `elliptic_pi(n, phi, m)`, and $R_F$, $R_C$ and $R_J$ for `carlson_rf`, `carlson_rc` and `carlson_rj`.

## Contents

1. [Summary of the Change](#s1)
2. [The Formula](#s2)
3. [The Problems](#s3)
4. [The Solutions](#s4)
5. [Implementation](#s5)
6. [Accuracy](#s6)
7. [Speed](#s7)
8. [Tests](#s8)
9. [Known Limitations](#s9)
10. [References](#s10)

<a id="s1"></a>

## 1. Summary of the Change

- `bf-elliptic-pi` computes $1 - m\sin^2\phi$ and $1 - n\sin^2\phi$ with `bf-1-m*sin^2`, the function added for `elliptic_f` in [#5799](https://sourceforge.net/p/maxima/bugs/5799/), instead of by a plain subtraction ([Section 4.1](#s4-1)).
- A new function, `bf-rj-rc-arg`, computes the second argument of $R_C$ in the duplication step of `bf-rj1` without cancellation ([Section 4.2](#s4-2)). This also makes `carlson_rj` accurate for small $p$ and for widely separated arguments.
- `bf-elliptic-pi-residue`, which adds the imaginary part for $n > 1$, decides whether the pole has been crossed from the same accurate value of $1 - n\sin^2\phi$ ([Section 4.3](#s4-3)).
- `bf-elliptic-pi` takes the sine and cosine of the unreduced $\phi$, instead of reducing $\phi$ by a multiple of $\pi$ first ([Section 4.4](#s4-4)).
- `bf-elliptic-pi` evaluates the complete integral only when it is needed. For $m = 1$ or $n = 1$, where it is infinite, `elliptic_pi` returns the finite value for $\lvert\phi\rvert < \pi/2$ and signals a Maxima error otherwise ([Section 4.5](#s4-5)).
- For real $n > 1$ past the pole, and for real $n < -1$, `bf-elliptic-pi` and `bf-elliptic-pi-complete` use a change of parameter, which does not have the cancellation between the terms of the formula ([Section 4.6](#s4-6)).
- The double-float functions `elliptic-pi` and `elliptic-pi-complete` are removed. `bf-elliptic-pi` is used for double floats as well ([Section 5](#s5)).
- For real $m > 1$ with $\phi$ past the branch point, the real part, which is constant there, is computed from a complete integral, and the imaginary part from real integrals ([Section 4.7](#s4-7)).
- A new function, `bf-elliptic-period`, corrects $k = \mathrm{round}(\phi/\pi)$ when $\phi$ is next to an odd multiple of $\pi/2$. `elliptic_f` and `elliptic_e` use it too ([Section 4.4.2](#s4-4-2)).
- For complex arguments outside the conditions under which Carlson proves the duplication algorithm valid, `bf-rj` integrates the definition of $R_J$ part of the way numerically and uses the duplication algorithm for the rest ([Section 4.8](#s4-8)). This fixes `carlson_rj`, and so `elliptic_pi`, for complex arguments where the duplication algorithm returned a wrong value.
- New regression tests ([Section 8](#s8)).

Before the change, `elliptic_pi` lost from a third to all of its digits in five regions: $n$ near 1 with $\phi$ near $\pi/2$, $m$ near 1 with $\phi$ near $\pi/2$, $\phi$ near the pole $n\sin^2\phi = 1$, the imaginary part for $\phi$ near the branch point $m\sin^2\phi = 1$, and complex $n$ or $m$ near 1. The worst errors there were $10^{10}$ to $10^{13}$ ulps. They are now 4 to 22 ulps ([Section 6](#s6)). When $\phi$ needed reducing and the reduced angle was near $\pi/2$ with $n$ or $m$ near 1, or near a pole, the errors were hundreds of ulps to $10^{7}$ ulps, and are now 5 to 14 ulps for $\lvert\phi\rvert < 10^{8}$ near $\pi/2$ ([Section 4.4](#s4-4)). For $n > 1$ past the pole and for $n \ll 0$, where the terms of the formula cancelled, the errors were hundreds to thousands of ulps, and are now a few ulps, except near the zero of the real part for $n > 1$ ([Section 4.6](#s4-6)). Elsewhere the results change by at most a few ulps. For $\lvert\phi\rvert < \pi/2$ the time per call is 35 to 68 percent less than it was ([Section 7](#s7)).

For complex arguments outside Carlson's conditions, `carlson_rj` and `elliptic_pi` returned a wrong value, differing in every digit, for about 1 to 8 percent of random arguments, depending on the region. Those values are now correct ([Section 4.8](#s4-8)), at the cost of more time where the integral is needed. The change does not address the accuracy of each part for general complex arguments ([Section 9](#s9)).

<a id="s2"></a>

## 2. The Formula

Maxima computes

```math
\Pi(n;\phi\,|\,m) = \int_0^{\phi}\frac{d\theta}{\left(1 - n\sin^2\theta\right)\sqrt{1 - m\sin^2\theta}}
```

from Carlson's symmetric integrals. With

```math
s = \sin\phi, \qquad c = \cos\phi, \qquad y = 1 - m s^2, \qquad p = 1 - n s^2 ,
```

the formula is

```math
\Pi(n;\phi\,|\,m) = s\,R_F(c^2, y, 1) + \frac{n}{3}\,s^3 R_J(c^2, y, 1, p) .
```

This is [DLMF 19.25.14](https://dlmf.nist.gov/19.25.E14), scaled by $\sin^2\phi$ using the homogeneity of $R_F$ and $R_J$. The complete integral, with $\phi = \pi/2$, is [DLMF 19.25.2](https://dlmf.nist.gov/19.25.E2):

```math
\Pi(n\,|\,m) = R_F(0, 1-m, 1) + \frac{n}{3}\,R_J(0, 1-m, 1, 1-n) .
```

For other $\phi$ the code uses the periodicity of the integrand:

```math
\Pi(n;\phi\,|\,m) = \Pi(n;\phi - k\pi\,|\,m) + 2k\,\Pi(n\,|\,m), \qquad k = \mathrm{round}(\phi/\pi) .
```

[Section 4.4.1](#s4-4-1) describes how the first term is computed without forming $\phi - k\pi$, and [Section 4.4.2](#s4-4-2) how $k$ is corrected next to an odd multiple of $\pi/2$.

For real $n > 1$ the integrand has a pole at

```math
\theta^{\ast} = \arcsin\frac{1}{\sqrt n} ,
```

where $p = 0$. Past it $p < 0$, and `bf-rj` returns the Cauchy principal value of $R_J$ from [DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14). `bf-elliptic-pi-residue` then adds the imaginary part, $-i\sigma$ for each pole crossed, where

```math
\sigma = \frac{\pi}{2}\sqrt{\frac{n}{(n-1)(n-m)}} .
```

For real $m > 1$ the square root has a branch point at $\arcsin(1/\sqrt m)$, where $y = 0$.

<a id="s3"></a>

## 3. The Problems

`elliptic_pi` and `carlson_rj` had eight problems. In the first three, a quantity inside the formula is computed as a difference of nearly equal numbers. The fourth is the reduction of the angle, which lost accuracy and could use the wrong period count, the fifth is a failure for $m = 1$ or $n = 1$, in the sixth and seventh the terms of the formula cancel each other, before and past the branch point of $m > 1$, and the eighth is a wrong value of $R_J$ for some complex arguments. In each of them the inputs are accurate and the function is well conditioned, so the problem is avoidable.

<a id="s3-1"></a>

### 3.1 Cancellation in $y$ and $p$

Both $y$ and $p$ were computed as written, as $1 - m s^2$ and $1 - n s^2$. The subtraction is exact or nearly so, but $s$ and the product are rounded, so the result has an absolute error of about one rounding unit $\varepsilon$, and a relative error of about $\varepsilon/\lvert y\rvert$ or $\varepsilon/\lvert p\rvert$. That matters in four places.

- **$n$ near 1 and $\phi$ near $\pi/2$.** Here $p = c^2 + (1-n)s^2$ is small. $\Pi$ is of order $1/\sqrt{(1-n)(1-m)}$, and its relative error is comparable to that of $p$. For example, at $n = 0.9999999999999827$, $\phi = 1.5707962718820392$, $m = 0.37766630687876385$, the exact $p$ is $2.0335\times10^{-14}$, the computed one was $2.0428\times10^{-14}$, and the result was wrong in the fourth digit.
- **$m$ near 1 and $\phi$ near $\pi/2$.** Here $y = c^2 + (1-m)s^2$ is small, and $\Pi$ grows like $\ln(1/y)$, so its absolute error is proportional to the relative error of $y$.
- **$\phi$ near the pole.** Here $p$ changes sign, and the real part of $\Pi$ behaves like $-\ln\lvert p\rvert/(2p_1)$ with $p_1 = \sqrt{(n-1)(1-m/n)}$. Its absolute error is about the relative error of $p$, divided by $2p_1$.
- **$\phi$ near the branch point, for $m > 1$.** Just past it, the imaginary part of $\Pi$ is proportional to $\sqrt{-y}$, so its relative error is half that of $y$.

Complex $n$ or $m$ near 1, with $\phi$ near $\pi/2$, has the same problem in both parts.

<a id="s3-2"></a>

### 3.2 Cancellation Inside $R_J$

`bf-rj1` computes $R_J(x, y, z, p)$ by Carlson's duplication algorithm. It starts from $x_0 = x$, $y_0 = y$, $z_0 = z$ and $p_0 = p$, and step $k$ replaces all four variables by

```math
x_{k+1} = \frac{x_k + \lambda_k}{4}, \qquad y_{k+1} = \frac{y_k + \lambda_k}{4}, \qquad z_{k+1} = \frac{z_k + \lambda_k}{4}, \qquad p_{k+1} = \frac{p_k + \lambda_k}{4},
```

where

```math
\lambda_k = \sqrt{x_k y_k} + \sqrt{x_k z_k} + \sqrt{y_k z_k} .
```

So $x_k$, $y_k$, $z_k$ and $p_k$ are the variables after $k$ steps, and they approach a common value. Step $k$ also adds a term

```math
\frac{6}{4^k d_k}\,R_C(1, 1 + e_k),
```

where

```math
d_k = (\sqrt{p_k}+\sqrt{x_k})(\sqrt{p_k}+\sqrt{y_k})(\sqrt{p_k}+\sqrt{z_k}), \qquad
e_k = \frac{(p_k-x_k)(p_k-y_k)(p_k-z_k)}{d_k^2} .
```

When $p_k$ is much smaller than $x_k$, $y_k$ and $z_k$, $e_k$ is close to $-1$ and $1 + e_k$ is about $2\sqrt{p_k}\,(1/\sqrt{x_k} + 1/\sqrt{y_k} + 1/\sqrt{z_k})$. Computed as a sum, it has a relative error of about $\varepsilon/\sqrt{p_k}$. Since $R_C(1, w)$ is about $\frac12\ln(4/w)$ for small $w$, that is also the absolute error of $R_C$.

So even with an accurate $p$, $R_J$ was inaccurate for small $p$. For example, `carlson_rj(0.5, 1.0, 2.0, float(2^-40))` had an error of $3.4\times10^{4}$ ulps. In `elliptic_pi` this happens just before the pole, where $p$ is small and positive.

The sum $1 + e_k$ cancels whenever $e_k$ is near $-1$. That also happens when the arguments are far apart and an odd number of $x_k$, $y_k$ and $z_k$ are larger than $p_k$. For example, with $x = 0.25$, $y = 2^{40}$, $z = 4$ and $p = 2^{20}$, the double-float `carlson_rj` was off by 24 ulps.

<a id="s3-3"></a>

### 3.3 Deciding Whether the Pole Has Been Crossed

`bf-elliptic-pi-residue` added $-i\sigma$ when $n s^2 > 1$, computed in working precision. `bf-rj` takes its principal-value branch when $p < 0$. With $p$ computed as $1 - n s^2$ the two tests agreed with each other, but for $\phi$ within a few rounding units of the pole both could be on the wrong side. There the imaginary part was missing or spurious, and the real part was wrong in the first few digits. One input gave a Lisp error, because $p$ was computed as exactly 0.

<a id="s3-4"></a>

### 3.4 The Reduction of the Angle

The reduction of $\phi$ to $r = \phi - k\pi$ had two problems: the reduced angle $r$ was inaccurate, and the integer $k$ could be off by one.

<a id="s3-4-1"></a>

#### 3.4.1 The Rounding Error of the Reduced Angle

`bf-elliptic-pi` computed the reduced angle $r = \phi - k\pi$ and then took its sine and cosine. The product $k\pi$ is rounded, so $r$ has an absolute error of about $k$ rounding units of $\pi$. The result grows like $k$ too, through the term $2k\,\Pi(n\,|\,m)$, so the relative effect is about one rounding unit times the size of the integrand at $r$, whatever $k$ is. It matters only where the integrand is large: where $r$ is near $\pi/2$ with $n$ or $m$ near 1, and where $r$ is near a pole for $n > 1$. There the errors were already present at $k = 1$.

For generic arguments the reduction is harmless at every magnitude of $\phi$. Worst errors in ulps, double float / bigfloat, on 40 random points for each range of $\lvert\phi\rvert$, with $0 < m < 0.9$, and $n < 0.9$ for `elliptic_pi`:

<a id="t3-1"></a>

<!-- texi-columns: 0.28 0.18 0.18 0.18 0.18 -->
| Function | $\lvert\phi\rvert < 10$ | $10^2$ to $10^4$ | $10^8$ to $10^{12}$ | $10^{12}$ to $10^{15}$ |
|---|---|---|---|---|
| `elliptic_f` | 3.4 / 3.5 | 2.3 / 3.9 | 2.4 / 4.7 | 2.5 / 2.6 |
| `elliptic_e` | 3.7 / 4.2 | 2.0 / 3.4 | 2.8 / 4.7 | 2.9 / 2.9 |
| `elliptic_pi` | 6.0 / 5.3 | 6.1 / 6.2 | 4.3 / 5.3 | 4.8 / 5.8 |

**Table 3.1.** Worst errors in ulps, double float / bigfloat, for generic arguments and large $\lvert\phi\rvert$, before the change of Section 4.4.1, with SBCL.

`elliptic_pi` was worse than the other two where the integrand is large. With $\phi = (k + \frac12)\pi - \delta$, $10^{-6} < \delta < 10^{-2}$, and $1 - m$ between $10^{-8}$ and $10^{-3}$, `elliptic_f` and `elliptic_e` had errors of at most 9.3 ulps for $\lvert\phi\rvert < 10^{8}$, and `elliptic_pi` had 270 to 1030 ulps. `elliptic_f` takes the sine and cosine of the unreduced angle, and the integrand of `elliptic_e` is small near $\pi/2$.

<a id="s3-4-2"></a>

#### 3.4.2 A Period Count That Is Off by One

The code computed $k = \mathrm{round}(\phi/\pi)$ in working precision. When $\phi$ is the floating-point number nearest an odd multiple of $\pi/2$, the quotient $\phi/\pi$ can round to exactly a half-integer, and `round` then returns the even neighbour, which can be off by one. Of 600 such numbers tested, $k$ was wrong for about a quarter of the double floats and about half of the bigfloats.

The formula of [Section 2](#s2) uses only $\sin\phi$ and $\cos^2\phi$, so with the wrong $k$ it cannot tell a reduced angle of $\pi/2 + \delta$ from one of $\pi/2 - \delta$. The result is off by about $2\delta$ times the integrand at $\pi/2$, which is large when $n$ or $m$ is near 1. For example, `elliptic_pi(0.5, 3*float(%pi/2), float(1-2^-30))` was off by 3236 ulps. Bigfloats have the same problem at their own precision: `bfloat(%pi/2)` at `fpprec : 32` is above $\pi/2$, so its $k$ is 1, and 0 was used.

`elliptic_f`, and the imaginary part of `elliptic_e` for $m$ just above 1, were wrong in the same way. This is bug [#5908](https://sourceforge.net/p/maxima/bugs/5908/).

<a id="s3-5"></a>

### 3.5 The Complete Integral for $m$ or $n$ Equal to 1

The complete integral $\Pi(n\,|\,m)$ is infinite for $m = 1$ and for $n = 1$. `bf-elliptic-pi` always evaluated it, even for $k = 0$, where it is multiplied by 0. So for $m = 1$ or $n = 1$ the double-float `elliptic_pi` gave a Lisp error, and the bigfloat one did not return. For example, `elliptic_pi(0.5, 1.0, 1.0)` and `elliptic_pi(1.0, 1.5, 0.5)` failed, although both are finite.

Where the integral does diverge, for an exact real $\phi$ with $\lvert\phi\rvert \ge \pi/2$ and $m = 1$ or $n = 1$, the simplifier returned a noun form.

<a id="s3-6"></a>

### 3.6 Cancellation Between the Terms of the Formula

In two regions each term of the formula of [Section 2](#s2) is computed accurately, but the terms nearly cancel each other.

- **Past the pole for $n > 1$.** Here $p < 0$, and `bf-rj` computes the principal value of $R_J$ from [DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14), which has three terms. One of them is $-3R_F$, and it nearly cancels the term $s\,R_F$: together they leave $-m\,s\,R_F/(n - m)$. The loss grows with $n$, up to $2\times10^{4}$ ulps for $10 < n < 10^{4}$.
- **$n \ll 0$.** For $n < 0$ there is no pole, but the two terms of the formula have opposite signs, and for $n \ll 0$ the result is much smaller than either. There the loss grows roughly like $\sqrt{\lvert n\rvert}$, to thousands of ulps for $n$ near $-10^{6}$.

The complete integral loses accuracy in the same way for $n > 1$ and for $n \ll 0$, and it enters every result with $k \ne 0$ through the term $2k\,\Pi(n\,|\,m)$.

<a id="s3-7"></a>

### 3.7 Cancellation Past the Branch Point for $m > 1$

For real $n$, $\phi$ and $m > 1$, when the reduced angle is past the branch point, $y$ is negative and the Carlson functions are complex. Both the real and the imaginary part of the result then cancel in the formula of [Section 2](#s2), with a loss that grows with $\lvert n\rvert$: up to $10^{5}$ ulps in the real part for $100 < n < 10^{4}$, and thousands of ulps in the imaginary part for $n < -1$.

<a id="s3-8"></a>

### 3.8 The Wrong Branch for Complex Arguments

`bf-rj1` computes $R_J$ by Carlson's duplication algorithm. Carlson proves it valid only under conditions on the arguments, listed in [Section 4.8.1](#s4-8-1). Outside them it can converge to a value that differs from $R_J$ by an integer multiple of $6\pi i/\sqrt{(x-p)(y-p)(z-p)}$, with no warning, and then every digit is wrong.

For example, at $x = 0.12578216482080001 - 0.1383689394093604\,i$, $y = 0.049731107268686634 + 0.0065747493803571264\,i$, $z = 1$ and $p = -2.385580234604479 + 0.13175631851084038\,i$, Maxima returned $-2.18169 + 2.68581\,i$. Direct quadrature of the integral and mpmath's `elliprj` both give $-1.77509 - 1.42034\,i$.

`elliptic_pi` with complex arguments reaches such values: in the samples of [Table 4.11](#t4-11), 1 to 8 percent of the results were wrong, depending on the region. In every wrong case examined, the error arose in the first step of the duplication, where the second argument of the $R_C$ term is on a different branch from the one the duplication theorem needs.

<a id="s3-9"></a>

### 3.9 Examples

Double-float examples of the first three problems, with exact values from mpmath at the exact double inputs, rounded to 17 significant digits, or 10 for the imaginary part in the fifth row:

<a id="t3-2"></a>

<!-- texi-columns: 0.30 0.28 0.27 0.15 -->
| Expression | Before | Exact value | Error (ulps) |
|---|---|---|---|
| `elliptic_pi(float(1-2^-40), float(%pi/2)-2^-20, 0.5)` | $1164674.2577077919$ | $1164674.2576808747$ | $1.2\times10^{5}$ |
| `elliptic_pi(0.5, float(%pi/2)-2^-20, float(1-2^-40))` | $27.489278290283551$ | $27.489278290246303$ | $1.1\times10^{4}$ |
| `elliptic_pi(4.0, float(%pi/6)-2^-45, 0.5)` | $9.5437197713346826$ | $9.5435107790762916$ | $1.2\times10^{11}$ |
| `realpart(elliptic_pi(4.0, float(%pi/6)+2^-30, 0.5))` | $6.3354856724920410$ | $6.3354856645734671$ | $8.9\times10^{6}$ |
| `imagpart(elliptic_pi(0.5, float(%pi/4)+2^-30, 2.0))` | $-5.754449718\times10^{-5}$ | $-5.754449623\times10^{-5}$ | $1.4\times10^{8}$ |
| `elliptic_pi(4.0, float(%pi/6), 0.5)` | $11.424932073116509$ | $11.458898371615306$ | $1.9\times10^{13}$ |
| `carlson_rj(0.5, 1.0, 2.0, float(2^-40))` | $40.526533925197306$ | $40.526533925442006$ | $3.4\times10^{4}$ |

**Table 3.2.** Double-float examples of the problems of Sections 3.1 to 3.3: the value before the change, the exact value from mpmath, and the error before the change, with SBCL.

For $n = 4$ the pole is at $\pi/6$. The double float `float(%pi/6)` is just below it, and `float(%pi/6)+2^-53`, the next double, is just above it. For the latter, `elliptic_pi(4.0, float(%pi/6)+2^-53, 0.5)` gave the Lisp error. Bigfloats have the same problems: `elliptic_pi(4b0, bfloat(%pi/6), 0.5b0)` at `fpprec : 32` returned $47.656\ldots$ with no imaginary part, and the exact value is $23.582\ldots - 0.96951\ldots i$.

<a id="s4"></a>

## 4. The Solutions

Each of the eight problems of [Section 3](#s3) has its own remedy. They are described here in the same order.

<a id="s4-1"></a>

### 4.1 Computing $y$ and $p$ Accurately

`bf-1-m*sin^2` computes $1 - m\sin^2\phi$ to full relative accuracy. It was added for `elliptic_f`, and it has two paths.

**Real $\phi$ and $\mathrm{Re}\,m \le 1$.** It uses

```math
1 - m\sin^2\phi = \cos^2\phi + (1-m)\sin^2\phi .
```

The real part is a sum of nonnegative terms, and the imaginary part is $-\mathrm{Im}\,m\,\sin^2\phi$, so nothing cancels. For $m$ near 1, $1 - m$ is computed exactly.

**Other arguments.** It first computes $y = 1 - m\sin^2\phi$ in working precision. If $\lvert y\rvert > 1/16$ it returns that. Otherwise it treats $\phi$ and $m$ as exact and recomputes $y$ in bigfloat arithmetic with $P + e + 8$ bits, where $P$ is the working precision and the extra precision $e$ starts at $P$. If the new $\lvert y\rvert$ is at least $2^{-e}$, it has at least $P + 8$ correct bits and is rounded to working precision. If not, $e$ is doubled, up to $8P$.

The change calls this function for both quantities: $y$ with $m$, and $p$ with $n$ in place of $m$. That covers the four cases of [Section 3.1](#s3-1):

<a id="t4-1"></a>

<!-- texi-columns: 0.40 0.20 0.40 -->
| Case | Quantity | Path |
|---|---|---|
| $n$ near 1 from below, $\phi$ near $\pi/2$ | $p$ | Sum of nonnegative terms |
| $m$ near 1 from below, $\phi$ near $\pi/2$ | $y$ | Sum of nonnegative terms |
| $n > 1$, $\phi$ near the pole | $p$ | Extra precision |
| $m > 1$, $\phi$ near the branch point | $y$ | Extra precision |
| Complex $\phi$, or $\mathrm{Re}\,n > 1$ or $\mathrm{Re}\,m > 1$, with small $\lvert p\rvert$ or $\lvert y\rvert$ | $p$ or $y$ | Extra precision |

**Table 4.1.** Which path of `bf-1-m*sin^2` handles each case.

For real $\phi$ and complex $n$ or $m$ with real part at most 1, the first path applies, and both parts of $p$ or $y$ are accurate.

The limit of $1/16$ is an optional argument. Above it the result is a plain subtraction, with a relative error of up to 16 rounding units. The formula used past the pole ([Section 4.6](#s4-6)) is more sensitive to errors in $p$, and for $m > 1$ in $y$, so there `bf-elliptic-pi` computes them again with a limit of $1/4$ when they are between $1/16$ and $1/4$ in absolute value. Away from the zero of the real part, that took the worst errors from 12.4 ulps to 6.9 in double float for $n > 1$, $m < 1$ past the pole, and from 16.9 / 26.0 ulps to 5.9 / 9.1, double float / bigfloat, for $n > m > 1$ between the pole and the branch point. The time per call there went from 52 to 54 and from 65 to 75 microseconds.

`bf-1-m*sin^2` is called with the unreduced $\phi$. It depends on $\phi$ only through $\sin^2\phi$ and $\cos^2\phi$, which are the same for the reduced angle ([Section 4.4](#s4-4)).

<a id="s4-2"></a>

### 4.2 The Duplication Step of $R_J$

Consider one step of [Section 3.2](#s3-2). Drop the step index $k$, and write $x_1$, $x_2$, $x_3$ for the three variables $x_k$, $y_k$, $z_k$ of that step, and $p$ for $p_k$. Since $p - x_i = (\sqrt p - \sqrt{x_i})(\sqrt p + \sqrt{x_i})$,

```math
e = t_1 t_2 t_3, \qquad t_i = \frac{\sqrt p - \sqrt{x_i}}{\sqrt p + \sqrt{x_i}} .
```

For real positive arguments each $t_i$ is between $-1$ and 1. The sum $1 + e$ cancels when the product is near $-1$: when $p$ is much smaller than all three $x_i$, and whenever the arguments are far apart and an odd number of the $x_i$ are larger than $p$.

**Real arguments.** Each factor is written with a small quantity of its own, chosen by which of $\sqrt p$ and $\sqrt{x_i}$ is larger:

```math
\lvert t_i\rvert = 1 - w_i, \qquad w_i = \frac{2\min(\sqrt p, \sqrt{x_i})}{\sqrt p + \sqrt{x_i}}, \qquad 0 \le w_i \le 1 .
```

If an even number of the $t_i$ are negative, the product is positive and

```math
1 + e = 1 + \lvert t_1\rvert\,\lvert t_2\rvert\,\lvert t_3\rvert .
```

If an odd number are negative,

```math
1 + e = 1 - (1 - w_1)(1 - w_2)(1 - w_3) = w_1 + \lvert t_1\rvert\,\bigl(w_2 + \lvert t_2\rvert\,w_3\bigr) .
```

In both cases all the terms are nonnegative, so nothing cancels. The only subtraction is in $\lvert\sqrt p - \sqrt{x_i}\rvert$, and where it loses digits $\lvert t_i\rvert$ is small and only multiplies. The square roots are those the step has already computed.

**Complex arguments.** The factors have no signs to use. With $a_i = 2\sqrt p/(\sqrt p + \sqrt{x_i})$, so that $t_i = a_i - 1$, expanding the product gives

```math
1 + e = (a_1 + a_2 + a_3) - (a_1 a_2 + a_1 a_3 + a_2 a_3) + a_1 a_2 a_3 ,
```

which does not cancel when $p$ is much smaller than the $x_i$, where the $a_i$ are small. `bf-rj-rc-arg` first computes $r = 1 + e$ directly. If $\lvert r\rvert \ge 1/2$ it returns $r$, whose relative error is then at most a few rounding units. Otherwise it returns the expansion.

Each duplication step replaces $p$ by $(p + \lambda)/4$, with $\lambda = \sqrt{x_1 x_2} + \sqrt{x_1 x_3} + \sqrt{x_2 x_3}$, so the variables approach each other, and the cancellation is in the first few steps.

Past the pole, $p < 0$, and `bf-rj` calls `bf-rj1` with a transformed fourth argument, which is in general not small. So for `elliptic_pi` near the pole this part of the change matters just before the pole: with the change of [Section 4.1](#s4-1) alone, the errors that remained near the pole, up to $5\times10^{4}$ ulps, were all on that side. With both parts of the change, the results are accurate on both sides.

<a id="s4-3"></a>

### 4.3 Which Side of the Pole

`bf-elliptic-pi-residue` now counts the pole as crossed when the accurate $p$ is negative and the accurate $y$ is nonnegative. Both come from `bf-1-m*sin^2`. These are the values that `bf-elliptic-pi` passes to `bf-rj`, and `bf-rj` takes its principal-value branch under the same two conditions. So the imaginary part is added exactly when the real part is the principal value.

For inputs taken as exact, the sign of $p$ is now the correct one, even for the floating-point numbers next to the pole. After the change:

<a id="t4-2"></a>

<!-- texi-columns: 0.30 0.26 0.27 0.17 -->
| Expression | Real part | Imaginary part | Error (ulps) |
|---|---|---|---|
| `elliptic_pi(4.0, float(%pi/6)-2^-53, 0.5)` | $11.126769330243924$ | $0$ | 1.25 |
| `elliptic_pi(4.0, float(%pi/6), 0.5)` | $11.458898371615305$ | $0$ | 0.45 |
| `elliptic_pi(4.0, float(%pi/6)+2^-53, 0.5)` | $11.480110833541522$ | $-0.9695165413304057$ | 1.14, 0.32 |

**Table 4.2.** Double-float results at three consecutive doubles around the pole at $\pi/6$, after all the changes, with the errors of the real and imaginary parts, with SBCL.

<a id="s4-4"></a>

### 4.4 Reducing the Angle

<a id="s4-4-1"></a>

#### 4.4.1 Using the Unreduced Angle

As in `bf-elliptic-f`, `bf-elliptic-pi` now uses

```math
\sin(\phi - k\pi) = (-1)^k \sin\phi, \qquad \cos^2(\phi - k\pi) = \cos^2\phi, \qquad \sin^2(\phi - k\pi) = \sin^2\phi .
```

The formula of [Section 2](#s2) needs only the sine of the reduced angle and the squares of its sine and cosine, so it is evaluated with $(-1)^k\sin\phi$, $\cos\phi$, and $y$ and $p$ from `bf-1-m*sin^2` at the unreduced $\phi$. The sine and cosine of $\phi$ itself are accurate, so the small cosine near an odd multiple of $\pi/2$ keeps its relative accuracy. This relies on the Lisp reducing the argument of its `sin` and `cos` accurately. The reduced angle is no longer formed. `bf-elliptic-pi-residue` computes its two tests from the unreduced $\phi$ as well, so that it still agrees with `bf-elliptic-pi` ([Section 4.3](#s4-3)).

Worst errors in ulps of the real part, double float / bigfloat, before and after this change, on the same 40 points for each range:

<a id="t4-3"></a>

<!-- texi-columns: 0.34 0.14 0.26 0.26 -->
| Reduced angle | $\lvert\phi\rvert$ | Before | After |
|---|---|---|---|
| Near $\pi/2$, $m$ near 1, $-2 < n < 0.9$ | Below 10 | 276 / 475 | 6.1 / 13.8 |
| The same | 10 to $10^2$ | 738 / 647 | 5.4 / 14.5 |
| The same | $10^2$ to $10^4$ | 590 / 739 | 5.4 / 8.5 |
| The same | $10^4$ to $10^8$ | 816 / 1030 | 5.1 / 8.2 |
| Near $\pi/2$, $n$ near 1, $0 < m < 0.9$ | Below 10 | 4870 / 8590 | 8.0 / 8.6 |
| The same | 10 to $10^2$ | 9940 / 3600 | 5.3 / 7.2 |
| The same | $10^2$ to $10^4$ | 6520 / 6380 | 5.5 / 5.4 |
| The same | $10^4$ to $10^8$ | 3280 / 3420 | 4.7 / 7.8 |
| Within $10^{-3}$ to $10^{-9}$ of a pole, relatively, $1.1 < n < 8$ | Below 10 | $4.2\times10^{7}$ / $7.3\times10^{7}$ | 7.7 / 10.5 |
| The same | 10 to $10^2$ | $6.8\times10^{8}$ / $1.2\times10^{9}$ | 46 / 116 |

**Table 4.3.** Worst errors in ulps of the real part of `elliptic_pi`, double float / bigfloat, where the reduction matters, before and after the change of Section 4.4.1, with SBCL.

Near $\pi/2$ the perturbations are those of [Section 3.4.1](#s3-4-1), with $1 - n$ in the same range as $1 - m$. For generic arguments the results are unchanged, at 3 to 9 ulps. Near a pole with $\lvert\phi\rvert > 10$, what remained was the cancellation against $2k\,\Pi(n\,|\,m)$ for $n > 1$, which the change of [Section 4.6](#s4-6) removes.

<a id="s4-4-2"></a>

#### 4.4.2 Correcting $k$

The correct $k$ is the one for which the reduced angle $r = \phi - k\pi$ is within $\pi/2$ of 0, which means that its cosine is not negative. Since

```math
\cos r = (-1)^k\cos\phi, \qquad \sin r = (-1)^k\sin\phi ,
```

both signs come from the unreduced $\phi$ without cancellation. The new function `bf-elliptic-period` computes $k = \mathrm{round}(\phi/\pi)$ as before. If $(-1)^k\cos\phi$ is negative, $k$ is off by one, and the function adds 1 to it when $(-1)^k\sin\phi$ is positive and subtracts 1 otherwise. A floating-point number is never exactly an odd multiple of $\pi/2$, so the test always decides.

`round` also returns the remainder, and the signs are examined only when its absolute value is above $3/2$, that is, when the reduced angle is near $\pi/2$. So there is no measurable cost for other $\phi$.

`bf-elliptic-pi` and `bf-elliptic-pi-residue` call `bf-elliptic-period`, and so do the functions for `elliptic_f` and `elliptic_e`. For complex $\phi$ it is called with the real part.

Worst errors in ulps, double float / bigfloat, at the 600 floating-point numbers nearest $(2j + 1)\pi/2$, for $j$ from $-40$ to 400 and near $10^{4}$, $10^{6}$, $10^{9}$ and $10^{12}$:

<a id="t4-4"></a>

<!-- texi-columns: 0.50 0.27 0.23 -->
| Function | Before | After |
|---|---|---|
| `elliptic_f`, $m = 1 - 2^{-30}$ | 3910 / 7980 | 2.8 / 2.0 |
| `elliptic_e`, $m = 1 + 2^{-20}$, imaginary part | 1980 / 2050 | 2.8 / 1.7 |
| `elliptic_e`, $m = 1/2$ | 1.5 / 3.3 | 1.6 / 3.3 |
| `elliptic_pi`, $n = 1/2$, $m = 1 - 2^{-30}$ | 3910 / 8080 | 2.8 / 1.3 |
| `elliptic_pi`, $n = 1 - 2^{-20}$, $m = 1/2$ | 1300 / 1440 | 2.4 / 2.0 |

**Table 4.4.** Worst errors in ulps, double float / bigfloat, next to odd multiples of $\pi/2$, before and after the correction of $k$, with SBCL.

For $m < 1$ away from 1 the integrand is of order 1 at $\pi/2$, and the wrong $k$ made no visible difference.

Since `bfloat(%pi/2)` is above $\pi/2$, `elliptic_f(bfloat(%pi/2), 1b0)` and `elliptic_pi` with $m = 1$ or $n = 1$ at that angle now signal the error of [Section 4.5](#s4-5), where they returned a large finite value before.

<a id="s4-5"></a>

### 4.5 Skipping the Complete Integral

`bf-elliptic-pi` now evaluates the complete integral only when $k \ne 0$.

- For $k = 0$, which is $\lvert\phi\rvert < \pi/2$ for real $\phi$, the formula of [Section 2](#s2) gives the finite value: `elliptic_pi(0.5, 1.0, 1.0)` is $1.4830998734200773$, and `elliptic_pi(1.0, 1.5, 0.5)` is $19.14520430777344$.
- For $k \ne 0$ and $m = 1$ or $n = 1$, it signals a Maxima error, which says that the integral diverges and names the parameter that is 1.
- The simplifier signals the same error for an exact real $\phi$ with $\lvert\phi\rvert \ge \pi/2$ and $m = 1$ or $n = 1$, when $\phi$ is a number or a rational multiple of $\pi$, such as `elliptic_pi(1/2, 3*%pi/2, 1)`. It uses `elliptic-period-count`, which the `elliptic_f` and `elliptic_e` simplifiers use for the same purpose.

Skipping the complete integral for $k = 0$ also makes `elliptic_pi` faster ([Section 7](#s7)).

For complex floating-point $\phi$ with $m = 1$ or $n = 1$ and $\lvert\mathrm{Re}\,\phi\rvert$ past $\pi/2$, the error is signalled too. On the branch that `elliptic_pi` computes, the value there is not finite: as $m \to 1$ or $n \to 1$ the real part grows without bound and only the imaginary part converges. For example, `elliptic_pi(0.5, 2.0+%i, m)` is $39.79 + 1.2447\,i$ at $m = 1 - 10^{-8}$, and `elliptic_pi(n, 2.0+%i, 0.5)` is $14048 + 1.0766\,i$ at $n = 1 - 10^{-7}$. mpmath returns an infinite real part with these imaginary parts. The integral along a straight line from 0 to $\phi$ is finite, but it is a different branch, which is not the limit of the values for $m < 1$. `elliptic_f` signals an error in the same case.

<a id="s4-6"></a>

### 4.6 The Changes of Parameter

Two changes of parameter from [DLMF §19.7(iii)](https://dlmf.nist.gov/19.7.iii) avoid the cancellation of [Section 3.6](#s3-6), one for $n > 1$ past the pole and one for $n < -1$.

<a id="s4-6-1"></a>

#### 4.6.1 The Change of Parameter for $n > 1$ Past the Pole

Let $w = m/n$. [DLMF 19.7.8](https://dlmf.nist.gov/19.7.E8) relates the integral with parameter $n$ to the one with parameter $w$. With $C = 1/\sin^2\phi$,

```math
\Pi(n;\phi\,|\,m) + \Pi(w;\phi\,|\,m) = F(\phi\,|\,m) + \sqrt{C}\,R_C\bigl((C-1)(C-m),\,(C-n)(C-w)\bigr) .
```

By the formula of [Section 2](#s2) with $w$ in place of $n$, the difference $F(\phi\,|\,m) - \Pi(w;\phi\,|\,m)$ is a single $R_J$ term. $R_C$ is homogeneous of degree $-1/2$, so its arguments can be multiplied by $\sin^4\phi$. With $q = 1 - w s^2$, and the other quantities as in [Section 2](#s2), the result is

```math
\Pi(n;\phi\,|\,m) = s\,R_C(c^2 y,\; p\,q) - \frac{w}{3}\,s^3 R_J(c^2, y, 1, q) .
```

It has two terms where the formula of [Section 2](#s2) with the principal value of $R_J$ has four. Past the pole $p\,q < 0$, and `bf-rc` returns the principal value of $R_C$ for a negative second argument, which is the value needed. Since $m < n$ there, $q$ is positive and $R_J$ needs no principal value. $q$ is computed by `bf-1-m*sin^2` with $w$ as the parameter. For $s > 0$ the first term is positive. The second is positive for $m < 0$ and negative for $0 < m < n$.

<a id="s4-6-2"></a>

#### 4.6.2 The Change of Parameter for $n < -1$

[DLMF 19.7.9](https://dlmf.nist.gov/19.7.E9) relates the integral with parameter $n$ to the one with parameter $(m - n)/(1 - n)$. Replacing that integral by the formula of [Section 2](#s2) and collecting the terms gives, with

```math
v = \frac{1-m}{1-n}, \qquad r = c^2 + v\,s^2 ,
```

the formula

```math
\Pi(n;\phi\,|\,m) = \frac{1}{1-n}\left[\,s\,R_F(c^2, y, 1) - \frac{n\,v}{3}\,s^3 R_J(c^2, y, 1, r) - n\,s\,\lvert c\rvert\,R_C(y,\; p\,r)\right] .
```

For $n < 0$ and $m < 1$, and $s > 0$, all three terms are positive, whatever the sign of $m$, so nothing cancels. $r$ is a sum of positive terms, and $1 - m$ is exact when $m$ is near 1. For $m > 1$ before the branch point the second term is negative, but the formula was measured to be as accurate there.

<a id="s4-6-3"></a>

#### 4.6.3 Where the Changes of Parameter Are Used

`bf-elliptic-pi` uses the formulas of [Section 4.6.1](#s4-6-1) and [Section 4.6.2](#s4-6-2) when $n$, $\phi$ and $m$ are real: the first when $y \ge 0$ and $p < 0$, and the second when $n < -1$. Everywhere else it uses the formula of [Section 2](#s2), as before. Both formulas are identities for other $n$ too, but they are not better there. For $-1 < n < 0$ the formula of [Section 2](#s2) loses nothing. The first formula was also tried for $n < 0$: it is accurate for $m \ge n/2$, but loses up to 30 ulps in double float and 57 in bigfloat for $m < n/2$. Where the first formula is not used for $n > 0$, the worst errors in ulps, double float / bigfloat, with the formula of [Section 2](#s2) and with the first formula, on 40 random points per set with $\lvert\phi\rvert \le \pi/2$, are:

<a id="t4-5"></a>

<!-- texi-columns: 0.50 0.25 0.25 -->
| Inputs | Section 2 | DLMF 19.7.8 |
|---|---|---|
| $0 < n < 1$, $0 < m < n$ | 2.6 / 2.6 | 4.7 / 4.1 |
| $0 < n < m < 1$ | 2.7 / 4.0 | 12.3 / 5.2 |
| $n$ within $10^{-2}$ to $10^{-10}$ of $m$, relatively | 2.7 / 4.1 | 25.5 / 84.1 |
| $n > 1$ before the pole, $0 < m < 1$ | 3.1 / 3.8 | 3.1 / 5.6 |

**Table 4.5.** Worst errors in ulps, double float / bigfloat, of the formula of Section 2 and of the first change of parameter, in regions where the formula of Section 2 is kept, with SBCL.

For $0 < n < 1$ with $m > 0$ the two terms of the first formula have opposite signs, where the formula of [Section 2](#s2) adds two positive terms. For $n$ near $m$ the quotient $w$ is rounded, and near $\pi/2$ the quantity $q$ is then small and inherits a large relative error.

<a id="s4-6-4"></a>

#### 4.6.4 The Complete Integral

At $\phi = \pi/2$ the formula of [Section 4.6.1](#s4-6-1) becomes

```math
\Pi(n\,|\,m) = R_C\bigl(0,\,(1-n)(1-w)\bigr) - \frac{w}{3}\,R_J(0, 1-m, 1, 1-w) .
```

For $n > 1$ the principal value of the first term is 0, so the real part of the complete integral is the single $R_J$ term. In the formula of [Section 4.6.2](#s4-6-2) the $R_C$ term vanishes, since $c = 0$, and

```math
\Pi(n\,|\,m) = \frac{1}{1-n}\left[\,R_F(0, 1-m, 1) - \frac{n\,v}{3}\,R_J(0, 1-m, 1, v)\right] ,
```

with two positive terms. `bf-elliptic-pi-complete` uses these for real $n$ and $m$: the first for $n > 1$ with $m < 1$, and the second for $n < -1$. That removes the loss in $2k\,\Pi(n\,|\,m)$ for large $\lvert\phi\rvert$.

<a id="s4-6-5"></a>

#### 4.6.5 Accuracy

Worst errors in ulps of the real part, double float / bigfloat, with the formula of [Section 2](#s2) alone and with the changes of parameter, on the same 40 points for each set. Past the pole, $\phi$ is uniform between the pole and $\pi/2$:

<a id="t4-6"></a>

<!-- texi-columns: 0.50 0.27 0.23 -->
| Inputs | Before | After |
|---|---|---|
| Past the pole, $1 < n < 10$, $0 < m < 1$ | 151 / 140 | 10.8 / 18.2 |
| Past the pole, $1 < n < 10$, $-5 < m < 0$ | 20.8 / 9.7 | 2.7 / 5.8 |
| Past the pole, $10 < n < 10^{4}$, $0 < m < 1$ | $2.3\times10^{4}$ / $2.1\times10^{4}$ | 18.5 / 18.6 |
| $1.1 < n < 8$, $0 < m < 0.9$, $2 < \lvert\phi\rvert < 50$ | 88 / 218 | 15.8 / 22.8 |
| The same, $10^{2} < \lvert\phi\rvert < 10^{4}$ | 1990 / 783 | 3.6 / 9.6 |
| The same, $10^{4} < \lvert\phi\rvert < 10^{8}$ | 344 / 289 | 3.8 / 5.1 |
| $-10 < n < 0$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 5.7 / 7.9 | 2.7 / 2.7 |
| $-10^{6} < n < -10$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 1630 / 5470 | 2.6 / 5.2 |
| $-10^{6} < n < -10$, $-5 < m < 0$, $\lvert\phi\rvert \le \pi/2$ | 1180 / 2050 | 3.6 / 3.2 |
| $-10^{6} < n < -10$, $1 < m < 10$, $\phi$ before the branch point | 295 / 264 | 2.8 / 3.6 |
| $-10^{6} < n < -10$, $0 < m < 1$, $2 < \lvert\phi\rvert < 50$ | 4090 / 8630 | 6.1 / 7.2 |
| The same, $10^{2} < \lvert\phi\rvert < 10^{6}$ | 770 / 977 | 5.2 / 4.9 |
| $-100 < n < -1$, $-100 < m < 0$, $\lvert\phi\rvert \le \pi/2$ | 19.6 / 37.9 | 2.6 / 2.9 |

**Table 4.6.** Worst errors in ulps of the real part of `elliptic_pi`, double float / bigfloat, before and after the changes of parameter, with SBCL.

For $-10^{6} < n < -10^{3}$ with $m$ between $n/2$ and $100\,n$, the worst errors after the change are 3.5 ulps in double float and 6.0 in bigfloat. The imaginary parts are unchanged. Next to the pole both the old and the new formula are accurate, because there the result is dominated by the logarithm of $p$, and the results differ by a few rounding units.

<a id="s4-6-6"></a>

#### 4.6.6 The Zero of the Real Part

For $n > 1$ and $0 < m < 1$ the real part is $+\infty$ at the pole and negative at $\pi/2$, so it has a zero in between. Near the zero the two terms of the formula of [Section 4.6.1](#s4-6-1) cancel, as they would in any other formula, and the error in ulps grows by the ratio of the terms to the result. On a sample of 40 points every error was within 8 times that ratio. Only extra precision would remove it. For $m < 0$ both terms are positive and there is no zero.

<a id="s4-6-7"></a>

#### 4.6.7 Speed

Past the pole the formula of [Section 4.6.1](#s4-6-1) needs one $R_C$ and one $R_J$, where the old path needed two $R_F$, one $R_C$ and one $R_J$. Time per call of double-float `elliptic_pi` on SBCL, in microseconds, as the best of three runs, each the best of 7 repeats over 300 random points, with the formula of [Section 2](#s2) alone and with the changes of parameter:

<a id="t4-7"></a>

<!-- texi-columns: 0.50 0.25 0.25 -->
| Inputs | Before | After |
|---|---|---|
| $0 < n < 1$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 53 | 54 |
| $n > 1$ past the pole | 79 | 55 |
| $-10^{4} < n < -1$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 79 | 60 |
| $-10^{4} < n < -1$, $-10^{4} < m < -1$, $\lvert\phi\rvert \le \pi/2$ | 74 | 70 |
| $1.1 < n < 8$, $2 < \lvert\phi\rvert < 50$ | 149 | 105 |
| $-10^{4} < n < -1$, $0 < m < 1$, $2 < \lvert\phi\rvert < 50$ | 171 | 122 |

**Table 4.7.** Time per call in microseconds of double-float `elliptic_pi` on SBCL, before and after the changes of parameter.

<a id="s4-7"></a>

### 4.7 Separate Real and Imaginary Parts for $m > 1$

For real $n$, $\phi$ and $m > 1$, when the reduced angle is past the branch point, the real part cancels in the changes of parameter of [Section 4.6](#s4-6) as well as in the formula of [Section 2](#s2). But past the branch point the integrand is purely imaginary, so each part can be computed separately from real integrals. `bf-elliptic-pi` and `bf-elliptic-pi-complete` do so for real $n \ne m$. The expressions below are for a positive reduced angle $r$, and the result is odd in $r$.

<a id="s4-7-1"></a>

#### 4.7.1 The Real Part

The real part does not change past the branch point, except at a pole. By the reciprocal-modulus transformation, [DLMF 19.7.4](https://dlmf.nist.gov/19.7.E4), its value at the branch point is a complete integral with a modulus below 1:

```math
\mathrm{Re}\,\Pi(n;\phi\,|\,m) = \frac{1}{\sqrt m}\,\Pi\!\left(\frac{n}{m}\,\Big|\,\frac{1}{m}\right) .
```

For $n > 1$ and $\phi$ past the pole as well, the complete form of the formula of [Section 4.6.1](#s4-6-1) gives a single term,

```math
\mathrm{Re}\,\Pi(n;\phi\,|\,m) = -\frac{1}{3 n \sqrt m}\,R_J\!\left(0,\, 1 - \frac{1}{m},\, 1,\, 1 - \frac{1}{n}\right) ,
```

whether the pole is before the branch point, for $n > m$, or past it, for $n < m$. In the second case the pole lies where the integrand is imaginary, and passing it adds a real term, which this expression includes. `bf-elliptic-pi-realpart-m>1` computes the real part.

<a id="s4-7-2"></a>

#### 4.7.2 The Imaginary Part

The imaginary part is an integral of a real function. Let $\theta_b$ be the branch point, where $m\sin^2\theta_b = 1$. For $\theta$ between $\theta_b$ and $r$ the square root in the integrand is $i\sqrt{m\sin^2\theta - 1}$, so the integrand is $-i$ times a real function, and

```math
\mathrm{Im}\,\Pi(n;\phi\,|\,m) = -J - \sigma\,[n > m], \qquad J = \int_{\theta_b}^{r}\frac{d\theta}{(1 - n\sin^2\theta)\sqrt{m\sin^2\theta - 1}} .
```

The term $-\sigma$, which is present only for $n > m$, is from the pole ([Section 2](#s2)), which is then before the branch point. For $1 < n < m$ the pole is between $\theta_b$ and $\pi/2$, $J$ is a principal value, and the pole contributes to the real part instead.

**The substitution.** Define $u$ by

```math
m\sin^2\theta - 1 = (m-1)\sin^2 u .
```

It maps $\theta = \theta_b$ to $u = 0$, $\theta = \pi/2$ to $u = \pi/2$, and $\theta = r$ to $u = \chi$, where

```math
\sin^2\chi = \frac{-y}{m-1}, \qquad \cos^2\chi = \frac{m\cos^2 r}{m-1} .
```

Solving for the sine and cosine of $\theta$,

```math
\sin^2\theta = \frac{1 + (m-1)\sin^2 u}{m}, \qquad \cos^2\theta = \frac{(m-1)\cos^2 u}{m} .
```

Differentiating the first of these, and using the second for $\cos\theta$ and $\sqrt{m\sin^2\theta - 1} = \sqrt{m-1}\,\sin u$, gives

```math
\frac{d\theta}{\sqrt{m\sin^2\theta - 1}} = \frac{du}{\sqrt m\,\sin\theta} = \frac{du}{\sqrt{1 - (1-m)\sin^2 u}} ,
```

and the other factor of the integrand is

```math
1 - n\sin^2\theta = \frac{m-n}{m}\,\bigl(1 - N\sin^2 u\bigr), \qquad N = \frac{n(m-1)}{m-n} .
```

So $J$ is an integral of the same kind, from 0, with the negative parameter $1 - m$, which has no branch point:

```math
J = \frac{m}{m-n}\int_0^{\chi}\frac{du}{(1 - N\sin^2 u)\sqrt{1 - (1-m)\sin^2 u}} = \frac{m}{m-n}\,\Pi(N;\chi\,|\,1-m) .
```

In terms of the Jacobian elliptic functions with modulus $\sqrt{1 - 1/m}$, the substitution is $\sin\theta = \mathrm{dn}\,v$ with $\cos u = \mathrm{sn}\,v$, the usual one for an integral between two branch points.

**For $n < m$** the imaginary part is $-J$, with the integral computed by `bf-elliptic-pi` itself. Here $N$ is less than 1 for $n < 1$, and greater than 1 for $1 < n < m$, where `bf-elliptic-pi` returns the principal value.

**For $n > m$**, $N$ is negative, and $J$ and $\sigma$ are both large when $n$ is near $m$, so $-J - \sigma$ cancels. Apply the formula of [Section 4.6.1](#s4-6-1) to $\Pi(N;\chi\,|\,1-m)$. Its second parameter is

```math
W = \frac{1-m}{N} = 1 - \frac{m}{n} ,
```

and with $S = \sin\chi$ and $C = \cos\chi$, and since $1 - (1-m)S^2 = m\sin^2 r$,

```math
\Pi(N;\chi\,|\,1-m) = S\,R_C\bigl(C^2\,m\sin^2 r,\; (1 - N S^2)\,q\bigr) - \frac{W}{3}\,S^3 R_J(C^2,\; m\sin^2 r,\; 1,\; q) ,
```

where $q = 1 - W S^2$. Multiplied by $m/(m-n)$, the coefficient of the $R_J$ term becomes $m/(3n)$. In the $R_C$ term both arguments are positive, and because $N W = 1 - m$ their difference is

```math
(1 - N S^2)\,q - C^2\,m\sin^2 r = S^2 (1-N)(1-W) = S^2\,\frac{m^2 (n-1)}{n (n-m)} .
```

For $0 < x < z$, $R_C(x, z)$ is $\arctan\sqrt{(z-x)/x}$ divided by $\sqrt{z-x}$, and the arctangent is $\pi/2 - \arctan\sqrt{x/(z-x)}$. Here $S/\sqrt{z-x}$ does not depend on $\chi$, and

```math
\frac{m}{m-n}\,S\,R_C = -\frac{2\sigma}{\pi}\left(\frac{\pi}{2} - \arctan t\right), \qquad t = \sin r\,\cos r\,\sqrt{\frac{n(n-m)}{(n-1)(-y)}} .
```

The constant part is exactly $-\sigma$, so it cancels the residue term in $-J - \sigma$, and

```math
\mathrm{Im}\,\Pi(n;\phi\,|\,m) = -\frac{m}{3n}\,\sin^3\chi\; R_J(\cos^2\chi,\; m\sin^2 r,\; 1,\; q) - \frac{2\sigma}{\pi}\,\arctan t ,
```

with

```math
q = \cos^2\chi + \frac{m}{n}\sin^2\chi, \qquad \frac{2\sigma}{\pi} = \sqrt{\frac{n}{(n-1)(n-m)}} ,
```

where both terms are negative. At the branch point this is $-\sigma$, and at $\pi/2$ it is $-(m/3n)\,R_J(0, m, 1, m/n)$. `bf-elliptic-pi-imagpart-m>1` computes the imaginary part.

<a id="s4-7-3"></a>

#### 4.7.3 Accuracy and Speed

Worst errors in ulps, double float / bigfloat, with the formula of [Section 2](#s2) and the changes of parameter alone, and with the two parts computed separately, on the same 40 points for each set. "Past" means that $\phi$ is uniform between the branch point and $\pi/2$. The references are from numerical integration along a path indented around the pole and the branch point:

<a id="t4-8"></a>

<!-- texi-columns: 0.50 0.27 0.23 -->
| Inputs | Before | After |
|---|---|---|
| $2 < n < 10$, $1 < m < n$, past | 25.1 / 36.5 | 3.9 / 5.4 |
| $10 < n < 10^{4}$, $1 < m < n$, past | $2.8\times10^{4}$ / $3.7\times10^{4}$ | 3.7 / 6.1 |
| $2 < n < 10$, $1 < m < n$, $2 < \lvert\phi\rvert < 50$ | 57.0 / 71.5 | 5.3 / 5.0 |
| The same, $10^{2} < \lvert\phi\rvert < 10^{4}$ | 74.0 / 66.1 | 5.3 / 5.1 |
| $1 < n < 10$, $n < m$, past | 98.1 / 127 | 3.5 / 6.0 |
| $100 < n < 10^{4}$, $n < m$, past | $7.2\times10^{4}$ / $1.6\times10^{5}$ | 3.9 / 7.3 |
| $1 < n < 10$, $n < m$, $2 < \lvert\phi\rvert < 50$ | 357 / 432 | 10.0 / 47.7 |
| $0 < n < 1$, $1 < m < 30$, past | 4.3 / 5.4 | 3.6 / 3.9 |
| $-10^{4} < n < -1$, $1 < m < 30$, past | 58.8 / 184 | 4.9 / 5.3 |
| The same, $2 < \lvert\phi\rvert < 50$ | 66.6 / 70.6 | 3.6 / 4.4 |

**Table 4.8.** Worst errors in ulps of the real part of `elliptic_pi` for $m > 1$ past the branch point, double float / bigfloat, with SBCL.

<a id="t4-9"></a>

<!-- texi-columns: 0.50 0.27 0.23 -->
| Inputs | Before | After |
|---|---|---|
| $2 < n < 10$, $1 < m < n$, past | 8.4 / 17.9 | 2.9 / 4.4 |
| $10 < n < 10^{4}$, $1 < m < n$, past | 11.6 / 14.7 | 1.8 / 4.2 |
| $2 < n < 10$, $1 < m < n$, $2 < \lvert\phi\rvert < 50$ | 39.6 / 20.6 | 5.7 / 19.4 |
| The same, $10^{2} < \lvert\phi\rvert < 10^{4}$ | 12.5 / 18.4 | 5.2 / 5.5 |
| $1 < n < 10$, $n < m$, past | 5.2 / 7.1 | 8.6 / 13.1 |
| $100 < n < 10^{4}$, $n < m$, past | 9.9 / 12.9 | 4.0 / 3.4 |
| $1 < n < 10$, $n < m$, $2 < \lvert\phi\rvert < 50$ | 6.5 / 10.7 | 6.2 / 7.5 |
| $0 < n < 1$, $1 < m < 30$, past | 3.2 / 7.9 | 3.2 / 3.8 |
| $-10^{4} < n < -1$, $1 < m < 30$, past | 2070 / 5650 | 5.7 / 7.0 |
| The same, $2 < \lvert\phi\rvert < 50$ | 2370 / 4520 | 3.8 / 4.9 |

**Table 4.9.** Worst errors in ulps of the imaginary part of `elliptic_pi` for $m > 1$ past the branch point, double float / bigfloat, with SBCL.

The imaginary part for $1 < n < 10$, $n < m$ is a few ulps worse than before on this sample. There the integral for $J$ has a pole and is a principal value, with the accuracy of any $n > 1$ past the pole. The complex evaluation was also sensitive to the last bits of the sine and cosine: for `elliptic_pi(1000.0, 1.25, 2.0)` its imaginary part was off by 38 ulps with SBCL and by 108 with ECL and GCL, and is now the correctly rounded value with all six Lisps tested.

Past the branch point the time per call of double-float `elliptic_pi` on SBCL went from about 250 microseconds to about 115, since the complex Carlson functions are no longer evaluated.

<a id="s4-8"></a>

### 4.8 Quadrature Outside Carlson's Conditions

Where Carlson's conditions do not hold, `bf-rj` integrates the definition of $R_J$ numerically from 0 to a point $N$ chosen so that the rest of the integral satisfies the conditions, and uses the duplication algorithm for the rest. This is the method of mpmath's `elliprj`.

Closed-form corrections of the branch were also tried, based on counting how often the $R_C$ argument of a duplication step winds around its branch point, and on Lawden's formula for $\Pi$ in terms of theta functions. Both agreed with the integral on large samples, but each had arguments where it did not, and no rule was found that holds for all of them.

<a id="s4-8-1"></a>

#### 4.8.1 When the Duplication Algorithm Is Used

`bf-rj-duplication-valid-p` tests the conditions of Carlson's paper, section 2:

1. $x$, $y$ and $z$ have nonnegative real parts, and $\mathrm{Re}\,p > 0$;
2. $p$ is not on the negative real axis, and either
   - $x$, $y$ and $z$ are real and nonnegative, or
   - one of them is real and nonnegative and the other two are complex conjugates.

It also accepts $p$ equal to one of $x$, $y$, $z$, where $R_J$ is $R_D$ and the fourth variable moves with the one it equals. The conditions are sufficient but not necessary: the duplication algorithm is right for most other arguments too, but there is no simple test for which. mpmath's test omits the first case of condition 2. With it, `elliptic_pi` with real $\phi$ and real $m$ never needs the integral, since then $\cos^2\phi$, $1 - m\sin^2\phi$ and 1 are real and nonnegative before the branch point.

`bf-rj` keeps its existing code when all four arguments are real, including the principal value for real $p < 0$ ([DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14)). Otherwise it calls `bf-rj1` if the test passes, and `bf-rj-integrate` if not.

<a id="s4-8-2"></a>

#### 4.8.2 The Shifted Integral

With principal square roots,

```math
R_J(x, y, z, p) = \frac32\int_0^{\infty}\frac{dt}{(t+p)\sqrt{t+x}\,\sqrt{t+y}\,\sqrt{t+z}} .
```

The integrand is analytic except at the pole $t = -p$ and on the cuts that run to the left, parallel to the real axis, from the branch points $-x$, $-y$ and $-z$. For a complex $N$ with $\mathrm{Re}\,N > 0$,

```math
R_J(x, y, z, p) = \frac32\int_0^{N}\frac{dt}{(t+p)\sqrt{t+x}\,\sqrt{t+y}\,\sqrt{t+z}} + R_J(x+N, y+N, z+N, p+N) ,
```

where the first integral is along the straight segment. This follows from Cauchy's theorem applied to the region between the positive real axis, the segment from 0 to $N$, and the horizontal line from $N$ to infinity, provided that region contains neither the pole nor a branch point. A cut can only enter the region through its branch point, so excluding the four points is enough. Substituting $t = N + s$ in the integral from $N$ to infinity gives the second term.

`bf-rj-integrate` takes the real part of $N$ to be $1 - \min(\mathrm{Re}\,x, \mathrm{Re}\,y, \mathrm{Re}\,z, \mathrm{Re}\,p)$ rounded up, so all four shifted arguments have real part at least 1 and satisfy condition 1. The direction of $N$ is the middle of the gap, around the positive real axis, between the directions of those of $-x$, $-y$, $-z$, $-p$ that are in the right half-plane, limited to $45°$ either side of the axis. A point on the positive real axis, which is on the path of the definition, is taken to be below the gap, so the path passes above it. That gives the limit from one side, as in mpmath.

mpmath uses the same identity, but takes the imaginary part of $N$ to be half that of the nearest obstacle in one quadrant. That often puts the path close to a singular point, where the quadrature converges slowly. Since both paths have the same singular points on the same side, they give the same value:

<a id="t4-10"></a>

<!-- texi-columns: 0.40 0.20 0.20 0.20 -->
| Direction of $N$ | Worst error (ulps) | Double float | Bigfloat |
|---|---|---|---|
| mpmath's | 64.5 / 120.8 | 3.6 ms | 203 ms |
| The middle of the gap | 16.2 / 24.1 | 1.6 ms | 88 ms |

**Table 4.10.** Worst error, double float / bigfloat, and time per call for 150 random complex arguments with $p$ in the left half-plane, with the two ways of choosing the direction of $N$, with SBCL.

<a id="s4-8-3"></a>

#### 4.8.3 Tanh-Sinh Quadrature

`bf-tanh-sinh` integrates along the segment from $a$ to $b$ by the tanh-sinh substitution of Takahasi and Mori. With $c = (b - a)/2$,

```math
t = \frac{a+b}{2} + c\tanh\!\left(\frac{\pi}{2}\sinh u\right), \qquad
\int_a^b f(t)\,dt = c\int_{-\infty}^{\infty} f(t(u))\,\frac{\frac{\pi}{2}\cosh u}{\cosh^2\!\left(\frac{\pi}{2}\sinh u\right)}\,du .
```

The new integrand decays doubly exponentially in $\lvert u\rvert$, so the trapezoidal rule converges very fast for an analytic $f$: halving the step roughly doubles the number of correct digits. That still holds with an integrable singularity at an end of the segment, such as the $t^{-1/2}$ of $R_J(0, y, z, p)$, because the ends are never evaluated and the weights vanish there. The points are computed from $1 - \tanh$ directly, so their distance from the ends stays accurate.

The sum starts with step 1, and each halving of the step reuses the previous points. On each level the sum stops when three consecutive terms are negligible. The result is accepted when two successive levels agree to $64\varepsilon$ relative to the result. The step is halved at most 13 times. On the samples of [Table 4.11](#t4-11) the integral converged after 5 to 10 halvings, and after at most 11 on the extreme arguments of [Table 4.12](#t4-12).

<a id="s4-8-4"></a>

#### 4.8.4 Which Value

For real $\phi$ the integral defining $\Pi$ is over a real interval, and for complex $\phi$ the DLMF ([§19.2(ii)](https://dlmf.nist.gov/19.2.ii)) defines it along the line segment from 0 to $\phi$, or equivalently from 0 to $\sin\phi$ in $t = \sin\theta$. This is what the formula of [Section 2](#s2) computes with the true $R_J$, and what mpmath's `ellippi` returns.

Other conventions are possible for complex $\phi$, since the integral depends on which side of the pole the path passes. Wolfram's `EllipticPi` agreed with this value on three of four complex test inputs. On the fourth, `EllipticPi[-4.375 + 0.5 I, -0.25 + 1.125 I, -1.25 + 1.5 I]`, it gave $0.54863 + 0.166344\,i$, where the value along the segment is $-0.996438069 + 0.424206096\,i$. The difference is one residue at the pole, and Wolfram's value is the integral along the path that goes up the imaginary axis and then across.

<a id="s4-8-5"></a>

#### 4.8.5 Accuracy and Speed

Worst errors, in ulps of the modulus of the result, double float / bigfloat, against mpmath at 60 digits, or 100 where an argument is 0 ([Section 8](#s8)). "Wrong" counts the results that differ from the reference in the leading digits, in both precisions:

<a id="t4-11"></a>

<!-- texi-columns: 0.35 0.11 0.10 0.22 0.22 -->
| Inputs | Points | Wrong before | Error before | Error after |
|---|---|---|---|---|
| $R_J$, complex $x, y, z$, $p$ in the left half-plane | 400 | 12 | 29.1 / 42.0 | 33.4 / 61.2 |
| $R_J$, all four complex | 200 | 0 | 7.5 / 10.7 | 11.1 / 15.8 |
| $R_J$, $x = 0$, the others complex | 120 | 8 | 13.7 / 16.9 | 8.9 / 10.2 |
| $R_J$, $x$ real and negative, the others complex | 120 | 2 | 14.5 / 15.0 | 63.3 / 41.9 |
| $R_J$, $p$ real and negative, $x, y, z$ complex | 120 | 10 | 24.5 / 15.8 | 75.4 / 91.9 |
| $\Pi$, real $\phi$, complex $n$ and $m$ | 199 | 5 | 20.8 / 21.9 | 12.5 / 16.5 |
| $\Pi$, complex $\lvert\mathrm{Re}\,\phi\rvert < 1.5$, $n$ and $m$ | 300 | 4 | 22.0 / 48.0 | 21.9 / 34.6 |
| $\Pi$, complex $1.6 < \mathrm{Re}\,\phi < 6$, $n$ and $m$ | 120 | 4 | 41.4 / 35.4 | 27.4 / 52.6 |

**Table 4.11.** Worst errors in ulps of the modulus, double float / bigfloat, on random complex arguments, before and after the change, with SBCL. The errors before exclude the wrong results, and no result after the change is wrong.

The errors are largest where a singular point is on the positive real axis, the last two $R_J$ rows: the path then has less room. The error of each part separately can be much larger when that part is small, before as after the change ([Section 9](#s9)).

Arguments that broke the closed-form corrections of [Section 4.8](#s4-8), with references from mpmath at 50 digits:

<a id="t4-12"></a>

<!-- texi-columns: 0.39 0.11 0.10 0.16 0.24 -->
| Inputs | Points | Wrong before | Error after | Slowest call |
|---|---|---|---|---|
| A counterexample to the winding count, on both sides | 4 | 4 | 3.7 / 5.1 | 4 ms / 88 ms |
| Where two forms of the winding count disagreed | 5 | 0 | 5.6 / 13.7 | 8 ms / 560 ms |
| A correction needed with $1 + e$ near the positive axis | 12 | 12 | 13.9 / 29.9 | 16 ms / 1.2 s |
| Complex $\phi$ where Lawden's formula was off by a residue | 12 | 0 | 12.7 / 19.5 | 4 ms / 264 ms |
| The example of Section 3.8 and four Wolfram inputs | 5 | 4 | 13.1 / 16.4 | 4 ms / 156 ms |
| Random arguments where duplication is wrong | 12 | 12 | 9.3 / 24.7 | 4 ms / 272 ms |

**Table 4.12.** Worst errors in ulps of the modulus, double float / bigfloat, on arguments that are hard for the closed-form methods, with SBCL. Some have magnitudes from $10^{-4}$ to $10^{4}$, or arguments within a hundredth of a degree of the negative real axis.

The time per call is what the integral costs, averaged over the calls that need it and those that don't:

<a id="t4-13"></a>

<!-- texi-columns: 0.32 0.16 0.13 0.13 0.13 0.13 -->
| Inputs | Integrated | Double before | Double after | Bigfloat before | Bigfloat after |
|---|---|---|---|---|---|
| $R_J$, $p$ in the left half-plane | 100% | 0.40 | 1.54 | 5.0 | 87 |
| $R_J$, all four complex | 92% | 0.76 | 0.98 | 5.1 | 51 |
| $R_J$, $p$ real and negative | 100% | 0.37 | 2.93 | 4.4 | 218 |
| $\Pi$, real $\phi$, complex $n$ and $m$ | 26% | 0.42 | 0.56 | 5.1 | 18 |
| $\Pi$, complex $\phi$, $n$ and $m$ | 62% | 0.35 | 0.68 | 6.0 | 33 |

**Table 4.13.** Fraction of calls that integrate, and time per call in milliseconds before and after the change, for some of the sets of Table 4.11, with SBCL.

On the hard arguments of Table 4.12, mpmath's `elliprj` and `ellippi` took 20 to 1370 ms at 16 digits and 37 to 3010 ms at 32. Maxima took under 16 ms in double float, and from comparable times to about twice as long at `fpprec : 32`.

<a id="s5"></a>

## 5. Implementation

All the changes are in `src/ellipt.lisp`.

- `bf-rj-rc-arg` is new. It takes $e\,d^2$, $d$ and the four square roots, which `bf-rj1` already has, and returns $1 + e$ as described in [Section 4.2](#s4-2).
- `bf-rj1` calls it for the second argument of `bf-rc`.
- `bf-elliptic-pi` calls `bf-1-m*sin^2` for $y$ and $p$, and takes the sine and cosine of the unreduced $\phi$ ([Section 4.4](#s4-4)). It evaluates `bf-elliptic-pi-complete` only when $k \ne 0$ ([Section 4.5](#s4-5)).
- `bf-elliptic-pi-residue` calls `bf-1-m*sin^2` for its two tests, also with the unreduced $\phi$.
- `bf-elliptic-pi` and `bf-elliptic-pi-complete` each have two more branches for the changes of parameter ([Section 4.6](#s4-6)). They use `bf-rf`, `bf-rc`, `bf-rj` and `bf-1-m*sin^2`, which are unchanged.
- `bf-elliptic-period` is new. It returns the corrected $k$, and replaces `round` in `bf-elliptic-f`, `bf-elliptic-e`, `bf-elliptic-e-terms`, `bf-elliptic-e-m>1`, `bf-elliptic-pi` and `bf-elliptic-pi-residue` ([Section 4.4.2](#s4-4-2)).
- `bf-rj-duplication-valid-p`, `bf-tanh-sinh` and `bf-rj-integrate` are new, and `bf-rj` calls `bf-rj-integrate` for complex arguments that fail the test of `bf-rj-duplication-valid-p` ([Section 4.8](#s4-8)). `bf-rj1` is unchanged.
- `elliptic-pi-undefined` is new. It signals the error for $m = 1$ or $n = 1$, and is called by `bf-elliptic-pi` and by the `elliptic_pi` simplifier.

`bf-1-m*sin^2` itself is unchanged. In `bf-elliptic-pi-complete`, $1 - m$ and $1 - n$ are computed exactly when they are small, so its existing branch is unchanged.

**Removing `elliptic-pi`.** The double-float functions `elliptic-pi` and `elliptic-pi-complete` duplicated `bf-elliptic-pi` and `bf-elliptic-pi-complete`, which, like the other functions in the `bigfloat` package, work on double floats. A second change removes them. The `elliptic_pi` simplifier calls `bf-elliptic-pi` for real and complex double-float arguments as well. Nothing else called them.

The double-float results before and after that second change, on 60 random points per set, with the worst errors in ulps:

<a id="t5-1"></a>

<!-- texi-columns: 0.46 0.18 0.18 0.18 -->
| Inputs | Identical | Before | After |
|---|---|---|---|
| $0 < n < 1$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 60 | 2.3 | 2.3 |
| $-10 < n < 0$, $0 < m < 1$, $\lvert\phi\rvert \le \pi/2$ | 56 | 6.3 | 6.3 |
| $-5 < n < 1$, $-100 < m < 0$, $\lvert\phi\rvert \le \pi/2$ | 59 | 4.2 | 4.2 |
| $-5 < n < 1$, $1 < m < 100$, $\lvert\phi\rvert \le \pi/2$ | 54 | 20.6 | 20.6 |
| $-5 < n < 1$, $0 < m < 1$, $\lvert\phi\rvert < 50$ | 60 | 9.3 | 9.3 |
| $n$ near 1, $\phi$ near $\pi/2$ | 59 | 5.0 | 5.0 |

**Table 5.1.** Double-float results with `elliptic-pi` and with `bf-elliptic-pi`: the number of points, of 60, with identical results, and the worst errors in ulps, with SBCL.

The results that differ do so by about an ulp. For complex arguments, 7 of 60 results are identical, and the worst errors of a part are in the thousands of ulps with either function ([Section 9](#s9)).

<a id="s6"></a>

## 6. Accuracy

Errors below are the worst errors in ulps, as double float / bigfloat. Each set has 50 random points. References are from mpmath at 250 bits, at the exact inputs. "Before" is master without any of the changes, and "After" is the branch with all of them, on the same points.

The sets where the change matters:

<a id="t6-1"></a>

<!-- texi-columns: 0.44 0.10 0.25 0.21 -->
| Inputs | Part | Before | After |
|---|---|---|---|
| $n = 1 - 10^{-k}$, $3 \le k \le 15$, $\phi = \pi/2 - 10^{-j}$, $1 \le j \le 15$, $0 < m < 0.9$ | Re | $1.2\times10^{13}$ / $8.3\times10^{12}$ | 3.9 / 5.4 |
| $-3 < n < 0.9$, $\phi = \pi/2 - 10^{-j}$, $m = 1 - 10^{-k}$ | Re | $5.6\times10^{11}$ / $3.9\times10^{12}$ | 4.4 / 3.4 |
| $1.05 < n < 10$, $\phi$ within $10^{-2}$ to $10^{-14}$ of the pole, relatively, on both sides, $0 < m < 0.95$ | Re | $1.1\times10^{12}$ / $2.6\times10^{12}$ | 5.4 / 4.9 |
| The same | Im | 1.1 / 1.0 | 1.1 / 1.0 |
| $2 < n < 10$, $\phi$ near the pole as above, $1 < m < n - 0.5$ | Re | $2.0\times10^{12}$ / $1.5\times10^{12}$ | 4.4 / 8.6 |
| The same | Im | 1.9 / 1.6 | 1.9 / 1.6 |
| $n = 1 + 10^{-k}$, $2 \le k \le 14$, $0.2 < \phi < \pi/2$, $0 < m < 0.9$ | Re | 125 / 17.4 | 3.6 / 6.8 |
| $-5 < n < 1$, $1 < m < 100$, $\phi$ within $10^{-2}$ to $10^{-14}$ of the branch point, on both sides | Re | $4.6\times10^{5}$ / $8.5\times10^{5}$ | 3.9 / 3.6 |
| The same | Im | $8.8\times10^{12}$ / $2.4\times10^{13}$ | 4.0 / 5.0 |
| Complex $n$ within $10^{-3}$ to $10^{-14}$ of 1, $\phi$ near $\pi/2$, $0 < m < 0.9$ | Re | $6.8\times10^{11}$ / $6.4\times10^{11}$ | 4.4 / 6.9 |
| The same | Im | $1.7\times10^{12}$ / $2.8\times10^{12}$ | 4.2 / 6.4 |
| Complex $m$ within $10^{-3}$ to $10^{-14}$ of 1, $\phi$ near $\pi/2$, $-2 < n < 0.9$ | Re | $3.3\times10^{10}$ / $1.4\times10^{10}$ | 7.5 / 8.1 |
| The same | Im | $1.8\times10^{12}$ / $3.7\times10^{11}$ | 19.8 / 21.6 |

**Table 6.1.** Worst errors in ulps, double float / bigfloat, on the sets where the change matters, before and after, with SBCL.

The other sets, with $\lvert\phi\rvert \le \pi/2$ unless stated:

<a id="t6-2"></a>

<!-- texi-columns: 0.44 0.10 0.23 0.23 -->
| Inputs | Part | Before | After |
|---|---|---|---|
| $0 < n < 1$, $0 < m < 1$ | Re | 7.5 / 10.6 | 3.5 / 4.1 |
| $-10 < n < 0$, $0 < m < 1$ | Re | 5.6 / 8.0 | 3.2 / 3.2 |
| $-5 < n < 1$, $-100 < m < 0$ | Re | 4.3 / 6.1 | 2.6 / 6.1 |
| $1 < n < 10$, $0 < m < 1$ | Re | 269 / 147 | 13.6 / 20.9 |
| The same | Im | 1.4 / 1.6 | 1.4 / 1.6 |
| $-5 < n < 1$, $1 < m < 100$ | Re | 4.3 / 5.4 | 2.6 / 3.7 |
| The same | Im | 5.1 / 5.4 | 3.9 / 3.8 |
| $-5 < n < 1$, $0 < m < 1$, $\lvert\phi\rvert < 50$ | Re | 10.5 / 15.6 | 4.5 / 5.7 |
| Complex $n$, $\phi$ and $m$, with $-5 < \mathrm{Re}\,n < 0.9$, $\lvert\mathrm{Re}\,\phi\rvert < 1.5$, $-3 < \mathrm{Re}\,m < 0.9$ | Re | 6.0 / 33.1 | 18.0 / 29.1 |
| The same | Im | 37.7 / 39.6 | 90.3 / 39.6 |

**Table 6.2.** Worst errors in ulps, double float / bigfloat, on sets away from the cancellations, before and after, with SBCL.

The sum form of $y$ and $p$ makes $0 < n < 1$, $0 < m < 1$ slightly more accurate. The rows with $n > 1$, with $-10 < n < 0$ and with $\lvert\phi\rvert < 50$ improve because of the changes of parameter ([Section 4.6](#s4-6)). The other differences are within the scatter. The errors for complex arguments are cancellations in a part that is much smaller than the other ([Section 9](#s9)).

For `carlson_rj` with real arguments:

<a id="t6-3"></a>

<!-- texi-columns: 0.40 0.10 0.30 0.20 -->
| Inputs | Points | Before | After |
|---|---|---|---|
| $0.01 < x, y, z < 2$, $p = 10^{-k}$, $2 \le k \le 15$ | 60 | $6.2\times10^{5}$ / $3.7\times10^{5}$ | 4.9 / 6.2 |
| $x = 0$, $0.01 < y, z < 2$, $p = 10^{-k}$ | 40 | 4.7 / 7.1 | 4.7 / 7.1 |
| $0.01 < x, y, z < 2$, $0.01 < p < 5$ | 60 | 5.0 / 7.2 | 5.0 / 7.2 |
| $0 < x < 1$, $10^{3} < y < 10^{12}$, $z = 1$, $1 < p < y$ | 60 | 58.5 / 12.3 | 6.3 / 8.9 |
| $x$, $y$, $z$ and $p$ between $10^{-8}$ and $10^{8}$ | 60 | $7.7\times10^{4}$ / $1.3\times10^{4}$ | 6.0 / 6.5 |
| $x = 0$, $y$, $z$ and $p$ between $10^{-6}$ and $10^{6}$ | 60 | 5.5 / 5.2 | 5.5 / 6.8 |

**Table 6.3.** Worst errors in ulps of `carlson_rj`, double float / bigfloat, before and after, with SBCL.

The examples of [Section 3.9](#s3-9) after the change:

<a id="t6-4"></a>

<!-- texi-columns: 0.50 0.32 0.18 -->
| Expression | After | Error (ulps) |
|---|---|---|
| `elliptic_pi(float(1-2^-40), float(%pi/2)-2^-20, 0.5)` | $1164674.2576808748$ | 0.24 |
| `elliptic_pi(0.5, float(%pi/2)-2^-20, float(1-2^-40))` | $27.489278290246297$ | 1.77 |
| `elliptic_pi(4.0, float(%pi/6)-2^-45, 0.5)` | $9.5435107790762892$ | 1.33 |
| `realpart(elliptic_pi(4.0, float(%pi/6)+2^-30, 0.5))` | $6.3354856645734658$ | 1.44 |
| `imagpart(elliptic_pi(0.5, float(%pi/4)+2^-30, 2.0))` | $-5.7544496232928477\times10^{-5}$ | 0.95 |
| `elliptic_pi(4.0, float(%pi/6), 0.5)` | $11.458898371615305$ | 0.45 |
| `carlson_rj(0.5, 1.0, 2.0, float(2^-40))` | $40.526533925441989$ | 2.41 |

**Table 6.4.** The examples of Table 3.2 after the change, with SBCL.

<a id="s7"></a>

## 7. Speed

Time per call of double-float `elliptic_pi` on SBCL, in microseconds, for $\lvert\phi\rvert < \pi/2$. Each time is the best of three runs, each the best of 7 repeats over 300 random points. "Before" is master without any of the changes, and "After" is the branch with all of them:

<a id="t7-1"></a>

<!-- texi-columns: 0.46 0.18 0.18 0.18 -->
| Inputs | Before | After | Change |
|---|---|---|---|
| $0 < n < 1$, $0 < m < 1$ | 116 | 54 | $-53$% |
| $-10 < n < 0$, $0 < m < 1$ | 139 | 60 | $-57$% |
| $1 < n < 10$, $0 < m < 1$ | 148 | 53 | $-64$% |
| $n > 1$, $\phi$ near the pole | 144 | 93 | $-35$% |
| $n$ near 1, $\phi$ near $\pi/2$ | 116 | 56 | $-52$% |
| $m$ near 1, $\phi$ near $\pi/2$ | 175 | 76 | $-57$% |
| $-5 < n < 1$, $1 < m < 100$ | 347 | 111 | $-68$% |
| Complex $n$, $\phi$ and $m$ | 372 | 184 | $-51$% |

**Table 7.1.** Time per call in microseconds of double-float `elliptic_pi` on SBCL, before and after all the changes.

Most of the gain comes from [Section 4.5](#s4-5): the complete integral, which cost about as much as the incomplete one, is no longer evaluated when $k = 0$. For $k \ne 0$ it is still needed, and for $0 < n < 1$ the time is what it was within the variation. The rest of the gain for $n > 1$, $n < -1$ and $m > 1$ comes from the changes of [Section 4.6](#s4-6) and [Section 4.7](#s4-7).

The other changes cost little. Replacing `elliptic-pi` by `bf-elliptic-pi` ([Section 5](#s5)) did not change the speed measurably, since both called the same `bf-rf`, `bf-rj` and `bf-1-m*sin^2`. The extra-precision path of `bf-1-m*sin^2` is the only added work. Near the pole it runs twice, once for the value and once for the pole count, which is why the gain is smallest there.

The run-to-run variation of these timings was about 20 percent, and the load on the machine differed between measurements, so only the comparison within a table is meaningful.

<a id="s8"></a>

## 8. Tests

New tests are added at the end of `tests/rtest_elliptic.mac`, in double float and in bigfloat at `fpprec : 32`. They cover the problems of [Section 3](#s3), including the floating-point numbers next to the pole, `carlson_rj` with small $p$ and with widely separated arguments, the values and the errors for $m = 1$ and $n = 1$, and complex arguments where the duplication algorithm was wrong. Each group fails without the corresponding change.

The inputs are dyadic rationals, or `float` or `bfloat` of exact expressions plus a dyadic rational, so the references, from mpmath at 600 bits or more, are for the exact inputs. For real $n > 1$ the reference uses the change of parameter, which has no pole on the path, with $-i\sigma$ added past the pole. It agrees with mpmath's `ellippi` at $n - i\,2^{-700}$ where both were computed. The real and imaginary parts are checked separately, by relative error.

For complex arguments with a component equal to 0, mpmath's `elliprj` can lose many digits when it integrates: for $R_J(0, y, z, p)$ at one test point it was right to 27 of 40 digits. The references for those tests are therefore from 100 digits.

The double-float results of the quadrature differ between Lisps by a few ulps, since they are sums of several hundred terms with the Lisp's `exp`, `sinh` and complex `sqrt`. Their tolerances are the largest error on any of the Lisps tested.

With all the changes, the tests in `rtest_elliptic.mac` pass on SBCL, CMUCL, CCL and ECL, and on GCL 2.6.14.

**CLISP.** Six of the new tests are expected failures on CLISP:

<a id="t8-1"></a>

<!-- texi-columns: 0.14 0.86 -->
| Problem | Expression |
|---|---|
| 546 | `elliptic_pi(float(1-2^-40), float(%pi/2)-2^-20, 0.5)` |
| 547 | `elliptic_pi(float(1-2^-50), float(%pi/2)-2^-26, 0.25)` |
| 548 | `elliptic_pi(0.5, float(%pi/2)-2^-20, float(1-2^-40))` |
| 549 | `elliptic_pi(-2.0, float(%pi/2)-2^-26, float(1-2^-50))` |
| 555 | `elliptic_pi(float(1-2^-30)+2^-31*%i, float(%pi/2)-2^-15, 0.5)` |
| 556 | `elliptic_pi(0.5, float(%pi/2)-2^-15, float(1-2^-30)+2^-31*%i)` |

**Table 8.1.** The tests that are expected failures on CLISP.

They have $\phi$ near $\pi/2$, where CLISP's double-float `cos` has an absolute error of about $5\times10^{-20}$, which is a relative error of up to $2\times10^{-12}$ at these angles, and with $n$ or $m$ near 1 the result depends directly on $\cos^2\phi$. With CLISP's values of $\sin\phi$ and $\cos\phi$, the SBCL build gives CLISP's results exactly.

**GCL.** With GCL 2.7, the six double-float tests of the corrected $k$ ([Section 4.4.2](#s4-4-2)), problems 653 to 658, are expected failures. Its `round` with a floating-point divisor returns the wrong remainder: `(round 7d0 2d0)` gives a remainder of $-0.5$, where it should be $-1$. So `bf-elliptic-period` does not see that the reduced angle is near $\pi/2$, and $k$ is not corrected. GCL 2.6.14 returns the right remainder.

<a id="s9"></a>

## 9. Known Limitations

These are not addressed by this change.

- **The zero of the real part for $n > 1$.** For $n > 1$ and $0 < m < 1$ the real part has a zero between the pole and $\pi/2$, and near it the error in ulps is large in any formula ([Section 4.6](#s4-6)). On random points the worst errors are 10 to 20 ulps.
- **Each part for complex arguments.** For general complex arguments the two terms of the formula of [Section 2](#s2) are complex, and one part of their sum can cancel while the other does not. That part is then much smaller than the other and loses accuracy. For example, for `elliptic_pi(-4.0-1.375*%i, 0.6875+0.4375*%i, -0.25-2.0*%i)` the two terms are $0.84582 + 0.29413\,i$ and $-0.26830 - 0.29940\,i$, and the exact value is $0.57752580739318120 - 0.0052651806455490598\,i$. The real part is off by 2.6 ulps, and the imaginary part, where the terms cancel to a fiftieth of their size, by 40 ulps in double float and 325 in bigfloat. On random arguments the worst errors of a part are tens of ulps ([Table 6.2](#t6-2)).
- **Speed outside Carlson's conditions.** The test of [Section 4.8.1](#s4-8-1) sends many arguments to the integral for which the duplication algorithm would have been right. For bigfloats each such call takes tens to hundreds of milliseconds, and up to about a second for extreme arguments. Narrowing the test would need a proof of a wider condition.

<a id="s10"></a>

## 10. References

1. NIST Digital Library of Mathematical Functions: [DLMF 19.25.14](https://dlmf.nist.gov/19.25.E14) and [DLMF 19.25.2](https://dlmf.nist.gov/19.25.E2) for $\Pi$ in terms of $R_F$ and $R_J$; [DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14) for $R_J$ with $p < 0$; [DLMF §19.36(i)](https://dlmf.nist.gov/19.36.i) for the duplication method; [DLMF §19.16(i)](https://dlmf.nist.gov/19.16.i) for the definitions of $R_F$, $R_C$ and $R_J$; [DLMF §19.7(iii)](https://dlmf.nist.gov/19.7.iii), with [DLMF 19.7.8](https://dlmf.nist.gov/19.7.E8) and [DLMF 19.7.9](https://dlmf.nist.gov/19.7.E9), for the changes of parameter; [DLMF 19.7.4](https://dlmf.nist.gov/19.7.E4) for the reciprocal-modulus transformation.
2. B. C. Carlson, "Numerical computation of real or complex elliptic integrals," *Numerical Algorithms* 10 (1995), 13–26, [doi:10.1007/BF02198293](https://doi.org/10.1007/BF02198293); preprint [arXiv:math/9409227](https://arxiv.org/abs/math/9409227). The duplication algorithm for $R_J$, with the $R_C(1, 1 + e)$ term.
3. F. Johansson et al., [mpmath](https://mpmath.org/), a Python library for arbitrary-precision arithmetic. Its `ellippi`, `ellipf`, `elliprf` and `elliprj` were used for the reference values, and its `elliprj` for the method of [Section 4.8](#s4-8).
4. H. Takahasi and M. Mori, "Double exponential formulas for numerical integration," *Publications of the Research Institute for Mathematical Sciences* 9 (1974), 721–741, [doi:10.2977/prims/1195192451](https://doi.org/10.2977/prims/1195192451). The tanh-sinh substitution.
5. NIST Digital Library of Mathematical Functions, [§19.2(ii)](https://dlmf.nist.gov/19.2.ii), for the paths of integration of Legendre's integrals.
