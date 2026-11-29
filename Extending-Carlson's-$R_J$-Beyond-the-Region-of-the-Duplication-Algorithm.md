# Extending Carlson's $R_J$ Beyond the Region of the Duplication Algorithm

This note considers how to evaluate

```math
R_J(x, y, z, p) = \frac{3}{2}\int_0^{\infty}\frac{dt}{(t + p)\sqrt{(t + x)(t + y)(t + z)}}
```

for arguments outside the region where Carlson (1995) proves the duplication algorithm correct. It records:

- what Carlson's conditions restrict, and what they don't;
- numerical experiments showing that outside that region the algorithm's error is an exact integer multiple of one residue term;
- three ways of getting that integer in closed form, and why none of them holds for all arguments;
- the method chosen: numerical integration of part of the defining integral, followed by duplication, as in mpmath;
- what the experiments showed about which value is the right one for complex $\phi$, where mpmath and Wolfram differ.

**Outcome.** Quadrature was chosen and implemented, on the branch `bug-5915-extend-carlson-rj` of `github.com/rtoy/maxima`, for bug [#5915](https://sourceforge.net/p/maxima/bugs/5915/) (commits `7a719aafd` and `c772f9b03`), on top of the theta functions of #5909. The implementation and its measurements are in Section 4.8 of `elliptic-pi-accuracy.md`. Sections 6 and 7 of this note describe the closed-form approaches that were examined and not used.

## Contents

1. [Carlson's Conditions](#1-carlsons-conditions)
2. [The Target Function](#2-the-target-function)
3. [The Residue Term](#3-the-residue-term)
4. [Experiments](#4-experiments)
5. [Negative $p$ by Sokhotski–Plemelj](#5-negative-p-by-sokhotskiplemelj)
6. [Ways to Determine $N$](#6-ways-to-determine-n)
7. [Lawden's Formula for $\Pi$](#7-lawdens-formula-for-π)
8. [Theta Functions in Maxima](#8-theta-functions-in-maxima)
9. [The Method Chosen: Quadrature](#9-the-method-chosen-quadrature)
10. [Which Value for Complex $\phi$](#10-which-value-for-complex-φ)
11. [mpmath References With a Zero Argument](#11-mpmath-references-with-a-zero-argument)
12. [Open Questions](#12-open-questions)
13. [References](#13-references)

## 1. Carlson's Conditions

Carlson (1995) defines $R_J$ for every $p \ne 0$, with the Cauchy principal value taken when $p$ is real and negative. The duplication algorithm is stated under narrower conditions (Section 2 of the paper):

- $x, y, z$ have nonnegative real part, at most one of them is $0$, and $\mathrm{Re}\,p > 0$; or
- $p \ne 0$ with $\lvert\mathrm{ph}\,p\rvert < \pi$, and either $x, y, z$ are real and nonnegative, or two of them are nonzero complex conjugates and the third is real and nonnegative.

Carlson says these conditions are sufficient but not necessary. Their purpose is to keep the duplication theorem from carrying the fourth variable to $0$. He gives $R_J(-1 + i, -1 - i, 1, 2)$ as an example that is outside the conditions but still computed correctly.

For $p < 0$ he gives eq. (33), which is [DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14), for real nonnegative $x, y, z$. He says conditions of validity have not been established for complex $x, y, z$.

So the conditions restrict the algorithm, not the function.

mpmath's `elliprj` tests the same conditions, except that it omits "$x, y, z$ real and nonnegative" from the second one. Maxima's test includes it; without it, `elliptic_pi` with real $\phi$, real $m < 1$ and complex $n$ would integrate needlessly, and one existing test (problem 290 of `rtest_elliptic.mac`) lost 3 ulps that way.

## 2. The Target Function

[DLMF 19.16.2](https://dlmf.nist.gov/19.16.E2) defines $R_J$ by the integral above along the straight path $t \in [0, \infty)$, for $x, y, z \in \mathbb{C} \setminus (-\infty, 0]$ with at most one of them $0$, and $p \in \mathbb{C} \setminus (-\infty, 0]$.

For $t \ge 0$ and $x \notin (-\infty, 0]$, $t + x$ never meets $(-\infty, 0]$. So $\sqrt{t + x}\sqrt{t + y}\sqrt{t + z}$, using principal square roots, is the continuous branch along the path. The integrand is then analytic in all four arguments, and $R_J$ is analytic on that whole domain, not only on Carlson's region.

The goal is that `carlson_rj` returns this function wherever it is defined. On $p \in (-\infty, 0)$ it should return the principal value, with the one-sided limits $p \pm i0$ given by [Section 5](#5-negative-p-by-sokhotskiplemelj).

## 3. The Residue Term

Define

```math
Q(x, y, z, p) = \frac{3\pi i}{\sqrt{x - p}\,\sqrt{y - p}\,\sqrt{z - p}} ,
```

with principal square roots. Up to the choice of sign of the square root, $Q$ is $2\pi i$ times the residue of the integrand at $t = -p$.

As a function of $p$, $R_J$ has a cut along $p \in (-\infty, 0)$, where the pole $t = -p$ lies on the path. Its jump across the cut is

```math
R_J(x, y, z, p + i0) - R_J(x, y, z, p - i0) = -Q(x, y, z, p) .
```

This was checked numerically to 13 digits at $p = -3$ and $p = -1$, with $x = 0.7 - 1.2i$, $y = 1.5 + 0.4i$, $z = -0.8 + 0.9i$. It also follows from [Section 5](#5-negative-p-by-sokhotskiplemelj).

## 4. Experiments

The experiments use mpmath's `RJ_calc`. With `integration = 0` it runs Carlson's duplication algorithm only, in the same form as Maxima's `bf-rj1`, with the term $R_C(1, 1 + e_k)$ in step $k$. With `integration = 2` it integrates the definition numerically along a contour that avoids the singularities. The quadrature value is taken as the true value. [Section 4.3](#43-mpmath-compared-with-bf-rj1) lists the differences between mpmath's code and Maxima's.

The ratio $(R_J^{\text{true}} - R_J^{\text{dup}})/Q$ was computed at 25 digits.

### 4.1 The Example in `elliptic-pi-accuracy.md`

Section 3.8 of `elliptic-pi-accuracy.md` gives an example where `bf-rj1` is wrong in every digit:

```math
x = 0.12578216482080001 - 0.1383689394093604\,i, \quad y = 0.049731107268686634 + 0.0065747493803571264\,i,
```

```math
z = 1, \quad p = -2.385580234604479 + 0.13175631851084038\,i .
```

Maxima returned $-2.18169 + 2.68581\,i$. Direct quadrature and mpmath's `elliprj` both give $-1.7750855009772570 - 1.4203366117534529\,i$. Maxima's value minus the true value is $2.0000021\,Q$. The deviation from 2 comes from the 6 digits Maxima printed. mpmath's duplication-only path gives $-2.18169133473256 + 2.68580554770718\,i$, which is Maxima's value.

The whole error is in step 0 of the duplication. The true step term

```math
T_k^{\text{true}} = R_J(x_k, y_k, z_k, p_k) - \tfrac{1}{4} R_J(x_{k+1}, y_{k+1}, z_{k+1}, p_{k+1})
```

was compared with the computed one, $6 R_C(1, 1 + e_k)/d_k$, for $k = 0, \ldots, 3$. In step 0 the true term minus the computed one is exactly $-2Q$. Steps 1 to 3 agree to $10^{-31}$. After step 0, $p_1 = -0.419 - 0.015i$ and $p_2 = 0.092 - 0.051i$.

The multivaluedness of the step term is consistent with this. Since $R_C(1, 1 + e) = \arctan(\sqrt e)/\sqrt e$, moving to another branch of arctan changes the term by a multiple of

```math
\frac{6\pi}{d_k\sqrt{e_k}} = \frac{6\pi}{\sqrt{\delta_k}}, \qquad \delta_k = (p_k - x_k)(p_k - y_k)(p_k - z_k) ,
```

which at $k = 0$ is $2\lvert Q\rvert$ in magnitude.

### 4.2 Random Arguments

<!-- texi-columns: 0.40 0.15 0.45 -->
| Arguments | Points | $(R_J^{\text{true}} - R_J^{\text{dup}})/Q$ |
|---|---|---|
| $x, y, z, p$ uniform in $[-3, 3] + [-3, 3]\,i$, off $(-\infty, 0]$ | 400 | $0$ in 399 cases, $-2$ once |
| $x, y, z$ as above, $\mathrm{Re}\,p \in (-4, 0)$, $\mathrm{Im}\,p \in (-1, 1)$ | 3000 | $0$ in 2885, $+2$ in 59, $-2$ in 56 |
| $x, y, z$ as above, $\mathrm{Re}\,p \in (-4, -1.5)$, $\mathrm{Im}\,p \in (-1, 1)$ | 504 | nonzero in 25 |

**Table 4.1.** The error of the duplication algorithm in units of $Q$.

In every case the ratio was an integer to within $10^{-25}$. Observations:

- The algorithm is correct far outside Carlson's conditions. Most points in the first set have some of $x, y, z$ or $p$ in the left half-plane, and only one failed.
- Every failure had $p$ well into the left half-plane, with $\mathrm{Re}\,p$ between $-1.5$ and $-4$ for $\lvert x\rvert, \lvert y\rvert, \lvert z\rvert$ up to $3\sqrt 2$. By homogeneity, $R_J(\mu x, \mu y, \mu z, \mu p) = \mu^{-3/2} R_J(x, y, z, p)$ for $\mu > 0$, so the boundary of the failing region scales with the size of $x, y, z$.
- The integer was always $\pm 2$. It was $-2$ when $\mathrm{Im}\,p > 0$ and $+2$ when $\mathrm{Im}\,p < 0$.
- For all 25 failures in the third set, the error was in step 0 only, again exactly $\pm 2$ in units of $Q$ for that step's arguments.

The working hypothesis is

```math
R_J^{\text{true}}(x, y, z, p) = R_J^{\text{dup}}(x, y, z, p) + N\,Q(x, y, z, p), \qquad N \in \mathbb{Z} .
```

[Section 6.6](#66-a-closed-form-for-the-integer) proves that the error of each step is an integer multiple of that step's unit.

### 4.3 mpmath Compared with `bf-rj1`

The duplication loops of mpmath's `RJ_calc` and Maxima's `bf-rj1` compute the same recurrences, and agree on the example of [Section 4.1](#41-the-example-in-elliptic-pi-accuracymd). The differences, compared with `bf-rj1` on the #5904 branch:

<!-- texi-columns: 0.22 0.39 0.39 -->
| | mpmath | Maxima |
|---|---|---|
| Validity check | `elliprj` defaults to `integration = 1`. Outside Carlson's conditions, or $p$ equal to one of $x, y, z$, it integrates from $0$ to $N_0 + i\eta$ and shifts the arguments by $N_0$ | Since `7a719aafd`, the same, with the change of [Section 1](#1-carlsons-conditions) to the test and a different $\eta$ ([Section 9](#9-the-method-chosen-quadrature)) |
| Real $p < 0$ | No eq. (33). It integrates above the pole and returns $R_J(p + i0) = \mathrm{PV} - Q/2$ | `bf-rj` uses eq. (33) for real $x, y, z \ge 0$ and returns the principal value |
| $R_C(1, 1 + e)$ | Closed form with acos or acosh, with extra precision when $x \approx y$ | `bf-rc`, Carlson's duplication series |
| $1 + e$ for small $p$ | Computed directly | `bf-rj-rc-arg` avoids the cancellation |
| Final series | Truncated after the degree-5 terms; stops at deviations of about $(r/4)^{1/6}$ | Terms through degree 7; `bferrtol` stops at deviations of $\sqrt{\varepsilon}$ |
| Working precision | 20 extra bits | Working precision |
| Special cases | `inf` for $p = 0$ or two zero arguments; handles inf and NaN | None in `bf-rj1` |

**Table 4.2.** Differences between mpmath's `RJ_calc` and Maxima's `bf-rj1`.

For example, `elliprj(2, 3, 4, -0.5)` is $0.247238197030516 - 0.750984283689055\,i$. The real part is Carlson's principal value, and the imaginary part is $-Q/2$. So `carlson_rj` and `elliprj` differ by $Q/2$ on the whole real $p < 0$ axis with real $x, y, z$, and references taken from `elliprj` there must allow for that.

## 5. Negative $p$ by Sokhotski–Plemelj

Let $p = -q$ with $q > 0$, and let $x, y, z$ satisfy the conditions of [Section 2](#2-the-target-function). Write the integrand as $h(t)/(t - q)$ with

```math
h(t) = \frac{3}{2\sqrt{t + x}\,\sqrt{t + y}\,\sqrt{t + z}} .
```

$h$ is smooth at $t = q$, because $q + x$, $q + y$ and $q + z$ are off $(-\infty, 0]$. Replacing $p$ by $-q \pm i\varepsilon$ puts $t - q \pm i\varepsilon$ in the denominator, and the Sokhotski–Plemelj formula gives

```math
R_J(x, y, z, -q \pm i0) = \mathrm{PV}\!\int_0^{\infty}\frac{h(t)}{t - q}\,dt \mp i\pi\,h(q)
= \mathrm{PV} \mp \frac{3\pi i}{2\sqrt{(x + q)(y + q)(z + q)}} = \mathrm{PV} \mp \tfrac{1}{2}Q .
```

The product of square roots here is the product of principal roots, which is the branch continuous along the path.

Consequences:

- **The imaginary part of $\Pi$ for $n > 1$.** In $\Pi(n;\phi\,|\,m) = s R_F + \tfrac{n}{3}s^3 R_J(c^2, y, 1, p)$, taking $n - i0$ gives $p + i0$. The imaginary part is $\tfrac{n}{3}s^3 \cdot (-Q/2)$. At $n = 1.5$, $\phi = 1.25$, $m = 0.5$ this is $-2.72069904635133\,i$, which is $-i\sigma$ with $\sigma = \tfrac{\pi}{2}\sqrt{n/((n-1)(n-m))}$, as in `elliptic-pi-complex-values.md`.
- **Eq. (33) for complex $x, y, z$.** Where Carlson's eq. (33) is not established, the principal value can be computed as $R_J(x, y, z, p + i0) + Q/2$.

For real $p < 0$ with complex $x, y, z$, the implementation integrates and returns the limit $p + i0$ (the path passes above the pole), as mpmath does. It does not return the principal value there.

## 6. Ways to Determine $N$

If the hypothesis of [Section 4](#4-experiments) holds, the duplication result needs only an integer correction. $Q$ is elementary and can be computed to full precision, so the corrected result keeps the accuracy of the duplication algorithm. None of the methods in this section was used; [Section 6.6](#66-a-closed-form-for-the-integer) explains why the most promising one fails.

### 6.1 Rounding a Low-Precision Estimate

Compute a rough value $R$ of the integral independently, and take $N = \mathrm{round}((R - R_J^{\text{dup}})/Q)$. $R$ needs to be accurate to within $\lvert Q\rvert/2$. For the 25 failures of Table 4.1, quadrature at 10 digits gave the correct $N$ every time.

A variant for $\Pi$ was also tried: estimate the pole-free part of the integral in $t = \sin\theta$ with a fixed Gauss–Legendre rule, and round. On 4000 random complex inputs, 16 points gave an error above a quarter of a unit in one case and 64 points in none. It was rejected as unprincipled: the integer is exact, and a method that guesses it and checks the guess is covering for not knowing it.

### 6.2 Counting Cut Crossings

In the duplication algorithm, $x_k$, $y_k$, $z_k$ and $\lambda_k$ do not depend on $p$. So replacing $p$ by $p + s$, with $s \ge 0$, replaces $p_k$ by $p_k + s/4^k$. Each $p_k$ moves along a horizontal ray to the right. Along that ray, the true step term has no cut, and the computed step term jumps where $e_k$ crosses $(-\infty, -1]$, the cut of $\arctan\sqrt{e}$. [Section 6.6](#66-a-closed-form-for-the-integer) turns this into a closed form.

### 6.3 Changing the Fourth Argument

The transformation behind eq. (33) ([DLMF 19.21.12](https://dlmf.nist.gov/19.21.E12)) relates $R_J(x, y, z, p)$ to $R_J(x, y, z, q)$ with $q = x + (y - x)(z - x)/(p - x)$, plus $R_F$ and one $R_C$ term. It was not tried: it moves only $p$, while Carlson's conditions also need $x$, $y$, $z$ in the right half-plane; nothing guarantees that one of the three choices of $q$ reaches the region; and the branch of its $R_C$ term for complex arguments is the same kind of problem as in the duplication step.

### 6.4 Rotation

By homogeneity with $\lvert\mu\rvert = 1$, $R_J(x, y, z, p) = \mu^{3/2} R_J(\mu x, \mu y, \mu z, \mu p)$, if the rotation sweeps none of $-x, -y, -z, -p$. It helps only when all four arguments lie in a sector narrower than $\pi$. The example of [Section 4.1](#41-the-example-in-elliptic-pi-accuracymd) spans about 225°.

### 6.5 Detecting the Region in `elliptic_pi`

On 300 random complex `elliptic_pi` inputs, using mpmath's duplication against `ellippi`, Carlson's conditions on each $R_J$ call caught every wrong result but rejected 76 percent of the correct ones. In the measurements of `elliptic-pi-accuracy.md` with the final test, 62 percent of random complex-$\phi$ calls and 26 percent of real-$\phi$ calls with complex $n$ and $m$ integrate.

### 6.6 A Closed Form for the Integer

Write $a = \sqrt x$, $b = \sqrt y$, $c = \sqrt z$, $w = \sqrt p$ for one duplication step, $\lambda = ab + ac + bc$, $d = (w + a)(w + b)(w + c)$ and $e = (w - a)(w - b)(w - c)/d$.

**What can be proved.**

1. The true step term $S = R_J(x, y, z, p) - 2R_J(x + \lambda, y + \lambda, z + \lambda, p + \lambda)$ is analytic wherever $p$ and $p + \lambda$ are off the negative real axis. The shifted arguments are never a problem, since $x + \lambda = (a + b)(a + c)$.
2. $S = \frac{6}{d}R_C(1, 1 + e) + n\,\frac{6\pi i}{P}$ with $P = \sqrt{x - p}\,\sqrt{y - p}\,\sqrt{z - p}$ and $n$ an integer that changes only where $e \le -1$. The relation holds near positive arguments and continues as an identity between analytic functions.
3. $1 + e = 2w(p + \lambda)/d$, and $L = \ln 2 + \tfrac12\ln p + \ln(p + \lambda) - \ln(w + a) - \ln(w + b) - \ln(w + c)$, a sum of principal logarithms, is analytic on the whole domain: each $w + a$ has positive real part, and $\ln p$ and $\ln(p + \lambda)$ have their cuts where $S$ does. So $k = (\mathrm{Im}\,L - \mathrm{Arg}(1 + e))/2\pi$ is exactly the net number of times $1 + e$ has gone around 0.

**The formula tried.** Replace the step term by $\frac{6}{d}\left[R_C(1, 1 + e) - \frac{i\pi k}{\sqrt{-e}}\right]$.

| Test, against mpmath | Cases | Plain duplication wrong | Corrected wrong |
|---|---|---|---|
| One step, three argument sets | 1,800 | 24 | 0 |
| $R_J$, three argument sets | 3,000 | 59 | 0 |
| $\Pi$, real $\phi$ | 1,500 | 72 | 0 |
| $\Pi$, complex $\phi$ | 1,650 | 46 | 0 |

**Table 6.1.** The closed-form correction on random arguments.

**Why it is not exact.** With $U = P/d$, $1 + e = (1 + U)(1 - U)$. The correction needs the turns of $1 + U$ minus the turns of $1 - U$; step 3 gives their sum, and the formula assumes only one turns and takes the sign from the principal $\sqrt{-e}$. A counterexample: $x = -527.55 - 26.85\,i$, $y = -768.66 - 252.52\,i$, $z = -492.86 - 23.64\,i$, all within 18° of the negative real axis, with $p$ near $-110 + 270\,i$. At $p = -110.96 + 271.53\,i$ the formula matches the true step to 26 digits; at $p = -108.13 + 269.62\,i$, across the curve where $e$ is real and positive, it is off by a full turn.

Two other forms were built from the factor of $1 + e$ that vanishes at $p = 0$ (A) or at $p = -\lambda$ (B). On 3 million random arguments each, with $x, y, z$ confined to a sector around the positive real axis, the three agreed everywhere within 90° (Carlson's condition on $x, y, z$); within 144°, B was wrong 75 times; within 171°, B was wrong 4,629 times while the original and A still agreed; very near the negative axis, A failed once and the original at the counterexample. A directed search found the factor used in A within 90° of the positive axis whenever $x, y, z$ had nonnegative real part, which suggests a provable lemma extending the duplication algorithm to all $p$ under that condition. It was not proved.

## 7. Lawden's Formula for $\Pi$

### 7.1 The Formula

Lawden (§3.7) defines

```math
\Lambda(u, a, k) = \int_0^u \frac{dv}{1 - \alpha^2\,\mathrm{sn}^2 v}, \qquad \mathrm{sn}\,a = \alpha/k ,
```

so that $\Pi(n;\varphi\,|\,m) = \Lambda(u, a, k)$ with $\alpha^2 = n$ and $u = F(\varphi\,|\,m)$, and expresses it as

```math
\Pi(n;\varphi\,|\,m) = u + \delta\left[u\,Z(a) + \frac12\Bigl(\ln\Theta(u - a) - \ln\Theta(u + a)\Bigr)\right], \qquad \delta = \frac{\mathrm{sn}\,a}{\mathrm{cn}\,a\,\mathrm{dn}\,a} ,
```

where $\Theta$ is Jacobi's theta function and $Z$ is Jacobi's Zeta function. To compute it:

- $\varphi_a = \arcsin\sqrt{n/m}$ is the amplitude of $a$, and $a = F(\varphi_a\,|\,m)$. Then $\delta = \sin\varphi_a/(\cos\varphi_a\sqrt{1 - n})$.
- $Z(a\,|\,m) = E(\varphi_a\,|\,m) - \dfrac{E(m)}{K(m)}\,a$.
- $\Theta(v) = \theta_4(\pi v/2K,\ q)$ with the nome $q = e^{-\pi K'/K}$.
- The complete integral is $K + \delta K Z(a)$.

### 7.2 The Derivation and What It Needs

1. The addition theorems for $Z$ and $\mathrm{sn}$ give $\dfrac{m\,\mathrm{sn}\,a\,\mathrm{cn}\,a\,\mathrm{dn}\,a\,\mathrm{sn}^2v}{1 - m\,\mathrm{sn}^2a\,\mathrm{sn}^2v} = Z(a) + \tfrac12\bigl[Z(v - a) - Z(v + a)\bigr]$. These are identities between meromorphic functions, valid for all complex arguments.
2. Integrating from 0 to $u$ with $Z = \Theta'/\Theta$ gives the two logarithms, each followed continuously along its own path, $v - a$ and $v + a$. The constants cancel because $\Theta$ is even.
3. Combining them into one logarithm of the ratio is valid only modulo $2\pi i$.
4. The path of $v$ is the image under $F$ of the path of $\theta$. So the formula is exact once a path for $\theta$ is chosen, and different paths differ by multiples of $i\pi\delta$, the effect of one pole of the integrand of step 1.

Lawden does not say how the logarithms are determined, and does not restrict the formula to real arguments.

### 7.3 Tests Against mpmath

With the two logarithms followed continuously along the image of the segment from 0 to $\sin\phi$ in $t = \sin\theta$, in 200 steps, the formula matched mpmath's `ellippi` in all 400 random complex cases. In every case of the experiments below, the difference from `ellippi` was an integer multiple of $i\pi\delta$ to 27 digits or better.

### 7.4 The Branch of the Logarithm in Practice

Rules that use only the end values:

<!-- texi-columns: 0.55 0.20 0.25 -->
| Rule | Cases | Off by $\pm i\pi\delta$ |
|---|---|---|
| Principal log of the ratio, $\lvert\mathrm{Re}\,\phi\rvert < 1.5$ | 150 | 18 |
| Two logs, each reduced to the strip $\lvert y\rvert < 1/2$ by the quasi-period, best of four sign variants | 150 | 17 |
| Pole taken out as $\delta\mathrm{artanh}(\sqrt n\sin\phi)$, principal log of the rest: real $\phi$ | 1,000 | 0 |
| The same: complex $\phi$ with $\lvert\sin\phi\rvert < 1$ | 1,617 | 0 |
| The same: complex $\phi$ with $\lvert\sin\phi\rvert > 1$ | 2,383 | 241 |

**Table 7.1.** Ways to choose the branch from the end values only.

The pole term is exact, not a trick: splitting the integrand in $t$ at the poles $t_0 = \pm 1/\sqrt n$ gives $\delta\mathrm{artanh}(\sqrt n\sin\phi)$ from the pole and a remainder with no poles, whose only singularities are the branch points $t = \pm 1$ and $t = \pm 1/\sqrt m$. The remainder is single-valued in the cut $t$ plane; the ambiguity comes only from computing a theta ratio and then a logarithm. The boundary at $\lvert\sin\phi\rvert = 1$ is observed, not derived.

No closed form was found for $\lvert\sin\phi\rvert > 1$. The natural cut of the remaining theta factor is a straight ray in the $u$ plane, while the definition's cut is straight in $t = \sin\theta$, and the two variables are related transcendentally.

### 7.5 Lawden's $\Lambda$ Along a Straight Line in $v$

Taking the path straight in $v$ instead, from 0 to $u$, gives a well-defined function. Followed numerically:

| Region | Cases | Agrees with mpmath |
|---|---|---|
| Carlson's conditions hold | 345 | 345 |
| Outside them, $\lvert\sin\phi\rvert < 1$ | 32 | 31 |
| Outside them, $\lvert\sin\phi\rvert > 1$ | 101 | 96 |

**Table 7.2.** Lawden's $\Lambda$ along the straight line in $v$.

On Wolfram's input 3 of [Section 10](#10-which-value-for-complex-φ) it gives Wolfram's value, to all six digits available. But on inputs 1 and 2, which have real $\phi$ and complex $m$, it differs from mpmath and Wolfram by one unit. For real $\phi$ the integral is over a real interval with a continuous integrand and no choice of path, so this rule gives a wrong value there. It was rejected for that reason.

### 7.6 Accuracy and Speed

Known weak spots of the formula, not analyzed further since it was not used: near the pole, where $u - a$ cancels; $n$ near 1 or near $m$, where $\delta$ blows up; small $n$; small $m$, where $Z$ loses about $\log_2(1/\lvert m\rvert)$ bits; and $m = 0$, where the parameterization fails.

## 8. Theta Functions in Maxima

The theta functions were implemented as `jacobi_theta(j, z, q)` for bug #5909. `jacobi-theta.md` describes the definitions, the modular reduction in $\tau$, the extra precision near zeros, and the accuracy, and supersedes the design notes that were here. They are not used by the $R_J$ fix.

Jacobi's Zeta function was not added. It can be written with existing functions as

```math
Z(u\,|\,m) = \texttt{jacobi\_epsilon}(u, m) - \frac{\texttt{elliptic\_ec}(m)}{\texttt{elliptic\_kc}(m)}\,u
```

([DLMF 22.16.32](https://dlmf.nist.gov/22.16.E32)), and Mathematica's `JacobiZeta[φ, m]` takes the amplitude: $\texttt{JacobiZeta}[\varphi, m] = Z(F(\varphi\,|\,m)\,|\,m)$.

## 9. The Method Chosen: Quadrature

For complex arguments that fail Carlson's conditions, `bf-rj` uses

```math
R_J(x, y, z, p) = \frac32\int_0^{N}\frac{dt}{(t+p)\sqrt{t+x}\,\sqrt{t+y}\,\sqrt{t+z}} + R_J(x+N, y+N, z+N, p+N) .
```

It holds by Cauchy's theorem when the region between the positive real axis, the segment from 0 to $N$, and the horizontal line from $N$ to infinity contains neither $-p$ nor $-x$, $-y$, $-z$; the cuts run left from the branch points, so they cannot enter otherwise. With $\mathrm{Re}\,N$ making every shifted argument have real part at least 1, the second term is in Carlson's region. So the result is the defining integral, with no integer to choose. mpmath's `elliprj` uses the same identity.

Differences from mpmath:

- **The direction of $N$.** mpmath sets $\mathrm{Im}\,N$ to half the imaginary part of the nearest obstacle in one quadrant, which often puts the path close to a singular point. Every point of the region of the identity has positive real part and a slope between 0 and the slope of $N$, so it is enough that no singular point in the right half-plane has a slope in that range. Maxima gives $N$ the slope in the middle of the gap in slopes around 0 that contains no singular point, limited to $\pm45°$. Both paths have the same singular points on the same side. On 150 random arguments the worst errors went from 64.5 / 120.8 ulps to 16.2 / 24.1, double float / bigfloat, and the time roughly halved.
- **The quadrature.** A tanh-sinh rule, generic over double float and bigfloat. It halves the step until two levels agree to $64\varepsilon$, at most 13 times; with the splitting below, 4 to 9 times in practice.
- **Splitting the path.** The segment is split at the point nearest to each of $-x$, $-y$, $-z$, $-p$, which is $\tau N$ with $\tau = \mathrm{Re}(s/N)$, when $0 < \tau < 1$, and tanh-sinh is applied to each piece. mpmath's `quadsubdiv` instead bisects until its error estimate is met, with up to 10 pieces per bit of precision.
- **The validity test,** which includes the case of [Section 1](#1-carlsons-conditions) that mpmath omits.

Splitting was added after finding arguments where the unsplit integral failed: with $x \approx -1.0\times10^{-9} - 1.7\times10^{-11}i$, $z \approx 7.8\times10^{-8} - 2.0\times10^{-8}i$, $y \approx 2.38 + 2.15i$, $p \approx -30.1 + 0.55i$, the path to $N = 32 - 0.020i$ passes $1.7\times10^{-11}$ from $-x$ at $t \approx 10^{-9}$, an angle of 0.017 seen from 0. Tanh-sinh used all 13 halvings and the bigfloat result was right to 19 of 32 digits; in double float such arguments gave up to 148 ulps. On 40 such cases (two of $x, y, z$ with moduli $10^{-12}$ to $10^{-3}$, $p$ near $-30$), splitting cut the evaluations from 6226 / 13089 to 1596 / 4060 and the worst error to 10.9 / 20.5 ulps; on random arguments the evaluations rose 5 to 10 percent and the worst error fell from 16.2 / 24.1 to 8.1 / 9.4. Splitting only at points within 45 degrees of the path was slightly cheaper on random arguments but needs a constant. Splitting only at the single nearest point, tried earlier, saved under 10 percent on the hard cases.

Also tried on those cases and not adopted:

- **Subtracting the singular parts.** With $a$, $b$ the two small arguments and $g$ the rest of the integrand, $g(0)/(\sqrt{t+a}\sqrt{t+b})$ integrates to $2g(0)[\log(\sqrt{N+a}+\sqrt{N+b}) - \log(\sqrt a+\sqrt b)]$, the principal log being continuous because both square roots have nonnegative real part. The pole term $k(-p)/(t+p)$ integrates to $k(-p)\,\mathrm{Log}((N+p)/p)$. Good in double float on two tiny arguments (7 ulps), but the remainder still has a sharp bounded feature at $\lvert t\rvert \approx \lvert a\rvert$ from $-a$ near the path, so bigfloat still failed; worse on three tiny arguments (up to 220 ulps).
- **An exponential substitution** $t = Nd(e^s-1)$, $d = \min\lvert\text{arg}\rvert/\lvert N\rvert$, which makes the $1/t$ region flat in $s$. Fixed the failure only together with the subtraction, and left the pole near the far end as sharp as before.
- **Bulirsch's form.** Same singularities in another variable, and reaching its parameters from complex $x, y, z, p$ reintroduces branch choices.

Two speed-ups were measured and not adopted. Accepting a level when it agrees with the previous one to $\mathrm{tol}^{2/3}$ instead of $\mathrm{tol}$ saved 30 to 40 percent with no loss of accuracy on the samples, but the exponent is empirical; $\mathrm{tol}^{1/2}$ raised the errors to hundreds of ulps.

On the arguments that broke the closed forms of [Section 6.6](#66-a-closed-form-for-the-integer) and [Section 7.4](#74-the-branch-of-the-logarithm), mpmath took up to 1.4 s at 16 digits and 3 s at 32, but is accurate to under 1 ulp because it works with guard digits; Maxima, with the splitting, takes at most 12 ms in double float and 350 ms at `fpprec : 32`, with errors up to about 15 ulps.

## 10. Which Value for Complex $\phi$

For real $\phi$ the integral defining $\Pi$ is over a real interval, and nothing is chosen. For complex $\phi$, the DLMF ([§19.2(ii)](https://dlmf.nist.gov/19.2.ii)) takes the path of integration to be the line segment between the limits, in $\theta$ from 0 to $\phi$ or in $t$ from 0 to $\sin\phi$, with the Cauchy principal value if the pole is on the path. The Carlson form with the true $R_J$ computes this, and so does mpmath's `ellippi`.

Wolfram|Alpha's `EllipticPi[n, φ, m]` was compared on four exactly representable inputs:

<!-- texi-columns: 0.08 0.40 0.26 0.26 -->
| # | Input | mpmath | Wolfram |
|---|---|---|---|
| 1 | $n = 5.375 - 0.375i$, $\phi = 1$, $m = 1.5 + 0.125i$ | $-0.04966 - 1.02509\,i$ | same |
| 2 | $n = 3.625 + 0.125i$, $\phi = 1.375$, $m = 0.875 - 1.875i$ | $0.58179 + 1.21436\,i$ | same |
| 3 | $n = -4.375 + 0.5i$, $\phi = -0.25 + 1.125i$, $m = -1.25 + 1.5i$ | $-0.99644 + 0.42421\,i$ | $0.54863 + 0.16634\,i$ |
| 4 | $n = 3 - 0.125i$, $\phi = -1 + 0.875i$, $m = -1 + 1.25i$ | $-0.33546 + 0.77383\,i$ | same |

**Table 10.1.** mpmath and Wolfram on four complex inputs. Maxima's old duplication result was wrong on 1 to 3.

For input 3 the definition was integrated directly along five paths from 0 to $\phi$. The straight lines in $\theta$, in $\sin\theta$ and in $\tan\theta$, and the path along the real axis and then vertically, all give mpmath's value to 25 digits. The path up the imaginary axis and then across gives Wolfram's value. The pole nearest the path is at $\theta \approx -0.024 + 0.460\,i$, between the two. So neither is in error; they use different paths.

Wolfram's documented branch cuts of `EllipticPi` in the amplitude (`BranchCuts[EllipticPi[n, z, m], z]` on functions.wolfram.com) list only real segments for real $m > 1$ or real $n > 1$, and the vertical lines $\mathrm{Re}\,\phi = \pi/2 + k\pi$. All of them coincide with the cuts of the Carlson form. They give no cut from a complex pole, although input 3 shows that Wolfram has one.

Maxima follows the DLMF definition, which is also what the rest of `ellipt.lisp` cites.

## 11. mpmath References With a Zero Argument

For complex arguments with $x = 0$, mpmath's `elliprj` can lose many digits when it integrates: the $t^{-1/2}$ singularity at the start of the path is not resolved to the requested tolerance. At $x = 0$, $y = 301/256 + 5i/16$, $z = -147/256 - 5i/64$, $p = -175/256 - 411i/256$, against its own 100-digit value:

| Digits requested | Default (integrates) | Duplication only |
|---|---|---|
| 32 | $1.1\times10^{-33}$ | $4.3\times10^{-34}$ |
| 40 | $1.1\times10^{-27}$ | $5.2\times10^{-42}$ |
| 45 | $3.5\times10^{-29}$ | $3.0\times10^{-47}$ |
| 60 | $8.0\times10^{-47}$ | $6.3\times10^{-58}$ |

**Table 11.1.** Relative error of mpmath's `elliprj` at one point with $x = 0$.

Maxima's value at `fpprec : 32` is correct to all 32 digits there, by duplication and by the new quadrature alike. References for arguments with a zero component, including the period term of `elliptic_pi`, should be computed at 100 digits.

## 12. Open Questions

- **A wider validity condition.** The closed form of [Section 6.6](#66-a-closed-form-for-the-integer) never failed when $x$, $y$, $z$ had nonnegative real part. A proof would extend the duplication algorithm to all $p$ there and reduce the number of calls that integrate.
- **Real $p < 0$ with complex $x, y, z$.** The implementation returns the limit $p + i0$, as mpmath does, not the principal value. Whether Maxima should return the principal value there, as it does for real $x, y, z$, has not been decided.
- **$x$, $y$ or $z$ on the negative real axis.** The path passes above the branch point, giving one one-sided value by convention.
- **The two segments of the DLMF.** The DLMF writes the integrals in $\theta$ and in $t = \sin\theta$ as equal; a pole could lie between the two segments for some arguments. Not checked.
- **The convergence test of the quadrature** is a test, not a bound. The measured agreement is the evidence of accuracy.
- **Tolerance per piece.** Each piece is accepted at $64\varepsilon$ relative to the piece, so a tiny piece such as $[0, 10^{-9}]$ is resolved far beyond its share of the sum. A tolerance relative to the whole integral would save evaluations.

## 13. References

- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", *Numerical Algorithms* 10 (1995) 13–26, [doi:10.1007/BF02198293](https://doi.org/10.1007/BF02198293); preprint [arXiv:math/9409227](https://arxiv.org/abs/math/9409227). Section 2 for the conditions of the algorithm, eq. (33) for $p < 0$.
- D. F. Lawden, *Elliptic Functions and Applications*, Springer, 1989. §3.7 for $\Lambda$ and $\Pi$ in terms of $\Theta$ and $Z$.
- H. Takahasi and M. Mori, "Double exponential formulas for numerical integration", *Publ. RIMS* 9 (1974) 721–741, [doi:10.2977/prims/1195192451](https://doi.org/10.2977/prims/1195192451).
- *NIST Digital Library of Mathematical Functions*: [§19.2(ii)](https://dlmf.nist.gov/19.2.ii) for the paths of integration of Legendre's integrals; [DLMF 19.16.2](https://dlmf.nist.gov/19.16.E2) for the definition of $R_J$; [DLMF 19.20.14](https://dlmf.nist.gov/19.20.E14) for $p < 0$; [DLMF 19.21.12](https://dlmf.nist.gov/19.21.E12) for the change of the fourth argument; [DLMF §19.36(i)](https://dlmf.nist.gov/19.36.i) for the duplication algorithm; [DLMF 19.25.14](https://dlmf.nist.gov/19.25.E14) for $\Pi$ in terms of $R_F$ and $R_J$; [DLMF 22.16.32](https://dlmf.nist.gov/22.16.E32) for Zeta.
- Wolfram Research, functions.wolfram.com, [EllipticPi branch cuts](https://functions.wolfram.com/EllipticIntegrals/EllipticPi3/04/05/02/01/).
- N. I. Muskhelishvili, *Singular Integral Equations*, for the Sokhotski–Plemelj formulas.
- F. Johansson et al., [mpmath](https://mpmath.org/), `elliprj`, `RJ_calc`, `ellippi` and `jtheta`.
- `claude/elliptic-pi-accuracy.md` (Section 4.8), `claude/jacobi-theta.md` and `claude/elliptic-pi-complex-values.md` in this project.
