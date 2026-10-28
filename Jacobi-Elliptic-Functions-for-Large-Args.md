# Jacobi sn, cn and dn for Large Arguments

This note compares the ways we tried to fix `jacobi_sn`, `jacobi_cn` and `jacobi_dn` for large arguments in `src/ellipt.lisp`. The problem was found while working on `elliptic_eu` (bug #5715). The conclusion is to halve the argument and use the duplication formulas, only when the argument is large, with a correction after each doubling and, when $\mathrm{Re}\thinspace m > 1/2$, a change of modulus to $1-m$.

## 1 The Problem

For double floats, sn, cn and dn give garbage or signal `FLOATING-POINT-OVERFLOW` when $u$ is large and either $u$ or $m$ is complex. Examples from before any fix:

| Input | Result |
|---|---|
| `jacobi_sn(3000.0, 0.5+0.5*%i)` | about $7.7\times 10^{-60}$; correct is $-1.2185+0.3331i$ |
| `jacobi_sn(5000.0, 0.5+0.5*%i)` | Lisp error |
| `jacobi_sn(700.0*%i, 0.5)` | Lisp error |
| `jacobi_sn(700.0*%i, 3.0)` | Lisp error |
| `jacobi_sn(700.0*%i, -3.0)` | Lisp error |

It is not only complex $m$. Real $m$ with a large imaginary $u$ fails too, and so do the $m > 1$ and $m < 0$ branches, which transform to $0 < m < 1$ and keep a complex argument.

Bigfloats did not fail: `jacobi_sn(3000b0, 0.5b0+0.5b0*%i)` is correct at `fpprec:32`.

## 2 The Cause

The descending Landen transformation divides the argument by $1+\sqrt{\mu}$ at each step and ends with $\sin v$ and $\cos v$, where

$$v = \frac{u}{\prod (1+\sqrt{\mu_n})} = \frac{\pi u}{2K(m)},$$

since $K(m) = \frac{\pi}{2}\prod(1+\sqrt{\mu_n})$. The next step squares $\sin v$, and $|\sin v| \approx e^{|\mathrm{Im}\thinspace v|}/2$, so with doubles $s^2$ overflows once $|\mathrm{Im}\thinspace v|$ exceeds about $\frac{1}{2}\log(\text{most-positive-double-float}) \approx 355$. For larger arguments `sin` itself overflows. For complex $m$ the factor $\pi/(2K(m))$ is complex, so even a real $u$ gives $v$ a large imaginary part. For $m = 0.5+0.5i$ the factor is $0.8939-0.1699i$, and the real-axis failure starts near $u \approx 355/0.1699 \approx 2090$, which is what we saw.

Bigfloats have no exponent limit, so they never overflow.

## 3 Argument Reduction

The first fix reduces $u$ by the periods before the Landen transformation.

### 3.1 Reducing Always

Reduce $u$ to $w = u - j\cdot 2K(m) - k\cdot 2iK(1-m)$, with $j$ and $k$ the rounded lattice coordinates of $u$ (below, $K' = K(1-m)$), then fix the signs with (A&S 16.8.1, [DLMF §22.4(iii)](https://dlmf.nist.gov/22.4.iii))

| | shift by $2K(m)$ | shift by $2iK(1-m)$ |
|---|---|---|
| sn | $-\mathrm{sn}$ | $\mathrm{sn}$ |
| cn | $-\mathrm{cn}$ | $-\mathrm{cn}$ |
| dn | $\mathrm{dn}$ | $-\mathrm{dn}$ |

We used the $2K$, $2iK'$ lattice rather than the common periods $4K$, $4iK'$. With the larger lattice, $w$ can land near $\pm 2iK'$, where the Landen intermediates are huge and cancel.

This fixed every failing case, with errors at the level the conditioning allows. Its drawback is that it also changes results for small arguments: seven existing `rtest_elliptic` tolerances had to be raised. For example, `jacobi_sn(20.0*%i, 0.75)` went from $3.9\times 10^{-15}$ to $4.8\times 10^{-15}$, and the `jacobi_am` bigfloat problems at `u = 1.5b0` went from $2.3\times 10^{-32}$ to $3.5\times 10^{-32}$. Subtracting rounded multiples of $2K$ and $2iK'$ adds error. It also always costs $K(m)$, $K(1-m)$ and a lattice solve.

### 3.2 Reducing Only Large Arguments

A sweep of 12 values of $m$ (complex, real $m > 1$, real $m < 0$, near 0, near 1), with $u$ real, imaginary and diagonal and $|u|$ from 10 to 3000, compared the unreduced code with the reduced code against mpmath:

- Below the overflow point the unreduced code was as accurate as the reduced code, usually within an ulp or two of $u$. It never degrades gradually.
- Every failure had $|\mathrm{Im}\thinspace v| > 400$, and every case with $|\mathrm{Im}\thinspace v| < 355$ was correct. A few cases above 355 happened to come out right, because once $s^2$ is infinite the formulas can still collapse to something finite.

So the reduction is done only when

$$\left|\mathrm{Im}\frac{\pi u}{2K(m)}\right| > \frac{1}{4}\log(\text{most-positive-double-float}) \approx 177,$$

half the overflow point, which keeps $s^2 \le e^{354}$. Below that, `u` is used unchanged. With this, all existing `rtest_elliptic` tests pass with their original tolerances. $K(1-m)$ and the lattice solve are computed only when reducing.

## 4 Duplication Formula

Instead of subtracting periods, halve $u$ the fewest times $n$ that bring $|\mathrm{Im}\thinspace v|$ under the same threshold, evaluate at $u/2^n$, and apply the duplication formulas $n$ times. They follow from [DLMF 22.8.1](https://dlmf.nist.gov/22.8.E1) to [22.8.3](https://dlmf.nist.gov/22.8.E3) with $v = u$:

$$\mathrm{sn}(2u|m) = \frac{2scd}{1-ms^4}, \qquad \mathrm{cn}(2u|m) = \frac{c^2-s^2d^2}{1-ms^4}, \qquad \mathrm{dn}(2u|m) = \frac{d^2-ms^2c^2}{1-ms^4},$$

where $s = \mathrm{sn}(u|m)$, $c = \mathrm{cn}(u|m)$ and $d = \mathrm{dn}(u|m)$.

A rounding error at doubling step $k$ that moves the point along the curve grows by $2^{n-k}$, so the total is about $\varepsilon 2^n|u_0| = \varepsilon|u|$, the same as the problem's own conditioning. Errors that move $(s, c, d)$ off the curve can grow much faster; see [4.1 Keeping the Doubling Stable](#41-keeping-the-doubling-stable). On 381 random cases above the threshold ($m$ in $[-4,4]^2$, $|u|$ from 300 to $10^5$ in random directions), errors in units of $\varepsilon|u|$ were:

| | median | 90th percentile | max |
|---|---|---|---|
| period reduction | 2.75 | 8.1 | 183 |
| halving and doubling | 2.13 | 6.7 | 60 |
| halving and doubling, with projection | 2.07 | 6.6 | 60 |

Each method is occasionally up to about 25 times worse than the other on individual cases, but both stay within the conditioning. On the fixed sweep the worst cases were 139 for doubling and 243 for reduction. For the six double-float regression cases, doubling was more accurate on five; the exception is $u = 700i$, $m = 0.5$, at about $1.6\thinspace\varepsilon|u|$.

Compared with reduction, doubling needs no $K(1-m)$, no lattice solve and no sign corrections. Halving by $2^n$ is exact, and $n$ is small: about 10 for $|u| = 10^5$. It still needs $K(m)$ to choose $n$, because the scale factor depends on $m$, but only for large arguments (see [5.2 Avoiding the Cost of K(m)](#52-avoiding-the-cost-of-km)). And when `ELLIPTIC-SN-DESCENDING` has to double, it must compute cn and dn as well as sn.

One risk that reduction does not have: if an intermediate $2^k u_0$ lands very close to a pole, $1-ms^4$ cancels and $s^4$ can overflow. With doubles that needs $|s| \gtrsim 10^{77}$, which none of the cases came close to. An intermediate exactly on a pole would divide by zero.

### 4.1 Keeping the Doubling Stable

The random sweep above rarely had $m$ near 1 with large $u$, and that is where plain doubling fails. For example, `jacobi_sn(1e8, 0.99+0.0001*%i)` gave $-1.0158+0.0763i$; the correct value is $-0.99036+0.04309i$.

Here $n = 9$, and the Landen evaluation at $u/2^9$ is accurate to $1.5\times 10^{-10}$, consistent with its conditioning. The doubling steps are what fail. From the fourth step on, the error grows about 100 times per step, and the identities $s^2+c^2 = 1$ and $ms^2+d^2 = 1$ drift by the same amount:

| step | relative error of sn | $\lvert s^2+c^2-1\rvert$ | $\lvert 1-ms^4\rvert$ (exact) |
|---|---|---|---|
| 0 | $1.5\times 10^{-10}$ | $4.2\times 10^{-15}$ | 0.92 |
| 3 | $2.3\times 10^{-11}$ | $6.5\times 10^{-12}$ | 0.053 |
| 5 | $1.4\times 10^{-8}$ | $2.7\times 10^{-8}$ | 0.040 |
| 7 | $4.4\times 10^{-5}$ | $8.9\times 10^{-5}$ | 0.011 |
| 9 | $4.2\times 10^{-2}$ | $8.5\times 10^{-2}$ | 0.18 |

For $m$ near 1, sn stays close to $\pm 1$ for most of a period, so the denominator $1-ms^4$ is small at most steps. An error that moves $(s, c, d)$ off the curve is then multiplied by roughly $1/\lvert 1-ms^4\rvert$ per step, instead of 2. Fukushima (2013) reports the same instability for duplication of cn when $m$ is near 1.

The fix is to project back onto the curve after each step: divide $s$ and $c$ by $\sqrt{s^2+c^2}$, which restores $s^2+c^2 = 1$, and correct $d$ by one Newton step for $ms^2+d^2 = 1$:

$$d \leftarrow d - \frac{ms^2+d^2-1}{2d}.$$

Errors along the curve are unaffected and still grow by about 2 per step. For 28 values of $m$ with $\lvert 1-m\rvert$ from 0.3 to $10^{-4}$ in four directions, maximum errors over all $m$, in units of $\varepsilon|u|$:

| $u$ | plain doubling | period reduction | doubling with projection |
|---|---|---|---|
| $10^3$ | 4.2 | 5.4 | 4.2 |
| $10^4$ | 290 | 4.8 | 4.8 |
| $10^5$ | $4.9\times 10^{10}$ | 8.5 | 3.8 |
| $10^6$ | $4.6\times 10^{9}$ | 3.8 | 3.8 |
| $10^8$ | $4.6\times 10^{7}$ | 3.3 | 6.9 |

Projection does not hurt on the random sweep: it is equal to or slightly better than plain doubling (see the table above). It costs one complex `sqrt` and a few divisions per doubling step, and only when $u$ is halved.

#### 4.1.1 Not Near a Pole

Near a pole of sn, $s$ and $c$ are both large while $s^2+c^2 = 1$, so computing $s^2+c^2$ cancels: its relative error is about $\varepsilon|s|^2$. Plain doubling is accurate there, and an unconditional projection destroys the result. With $u$ near a pole of sn (24 cases, 4 values of $m$, $|u|$ from 500 to 12,000), relative errors were:

| $\lvert\mathrm{sn}\rvert$ | conditioning ($\varepsilon$ times condition number) | plain doubling | projection always |
|---|---|---|---|
| $10^6$ | $10^{-7}$ to $2.4\times 10^{-6}$ | $10^{-8}$ to $6\times 10^{-7}$ | $6\times 10^{-5}$ to $7\times 10^{-4}$ |
| $10^9$ | $10^{-4}$ to $2.4\times 10^{-3}$ | $6\times 10^{-5}$ to $2\times 10^{-3}$ | about 1, or a Lisp error |

The plain-doubling column leaves out $m = 0.99+0.0001i$ at $|u| = 9450$, where plain doubling also suffers the $m$-near-1 instability ($3\times 10^{-2}$ and 0.96).

So the projection is done only when $|s| \le 2$. That costs nothing: the instability needs $1-ms^4$ to be small, and for large $|s|$ it is large, so plain doubling is stable there. With the guard, the near-pole cases were within 2.3 times $\varepsilon$ times the condition number and never worse than plain doubling. The random-sweep results were unchanged, and the $m$-near-1 results changed only in the last digits.

Rewriting the normalization as $s/\sqrt{s^2+c^2} = 1/\sqrt{1+(c/s)^2}$ avoids overflow but not the cancellation. Near a pole $c \approx \pm is$, so $1+(c/s)^2 = 1/s^2$ is tiny and computing it from $1 + q$ with $q \approx -1$ has the same relative error, $\varepsilon|s|^2$. With correctly rounded $s$ and $c$, both forms lost accuracy at the same rate, and the rewritten form was about twice as bad. Once $|s|$ is large, $s$ and $c$ in double precision cannot show whether the point is on the curve to better than $\varepsilon|s|^2$, so no rearrangement helps. The same holds for $ms^2+d^2-1$, since $d \approx \pm i\sqrt{m}\thinspace s$ near a pole. Overflow itself is not a concern: squaring overflows only for $|s| \gtrsim 10^{154}$, the doubling already forms $s^4$, and an intermediate $u/2^k$ is a double, so it cannot be close enough to a pole for $|s|$ to approach either limit.

For small $|m|$, $1-ms^4$ is small at $|s| \approx |m|^{-1/4}$, which is above 2 when $|m| < 1/16$, so the guard skips the projection there. This did not matter in tests: for 15 values of $m$ with $|m|$ from 0.05 to $10^{-6}$ and large $u$, plain and guarded doubling were both within 1.6 times $\varepsilon$ times the condition number.

#### 4.1.2 Not Near a Zero of dn

The Newton step for $d$ has the same problem near a zero of dn, at $K + iK'$ plus periods. There $ms^2 \approx 1$, so $ms^2+d^2-1$ has an absolute error of about $\varepsilon$, and dividing it by $2d$ replaces $d$ with noise. The next doubling multiplies that noise into $s$. A doubling of a point near a zero of dn lands near a zero of sn, so the final result is somewhat ill-conditioned, but the error was far beyond that.

This can happen through the ordinary `jacobi_sn` path: $u$ only needs to be $2^p$ times a point near a zero of dn far enough out that halving reaches it. For 312 such cases (6 values of $m$, zeros of dn up to about $300K'$ out, offsets $10^{-6}$ to $10^{-12}$), errors in units of $\varepsilon$ times $\max(|u|, \text{condition number})$ were:

| correction of $d$ | median | 90th percentile | max |
|---|---|---|---|
| always (when $\lvert s\rvert \le 2$) | 8,500 | $4.6\times 10^{9}$ | $1.8\times 10^{11}$ |
| only when $\lvert d\rvert \ge 10^{-3}$ | 0.68 | 1.35 | 1.76 |
| never | 0.67 | 1.38 | 1.71 |
| plain doubling (no projection at all) | 0.67 | 1.32 | 2.28 |

Never correcting $d$ is not an option: for $m$ near 1 the worst error then rises from 2.9 to $1.2\times 10^{8}$. So $d$ is corrected only when $|d| \ge 10^{-3}$. Any threshold from $10^{-5}$ to $10^{-3}$ fixed the dn-zero cases; $10^{-6}$ did not (worst case about 4,000). With the $10^{-3}$ guard every other sweep gave results identical to correcting $d$ always.

The problem was found while working on `elliptic_eu`, which called `DESCENDING-LANDEN-DUPLICATION` with its own $n$ at $u = 2(z_0+10^{-9})$, $z_0 = K+iK'$, $m = 0.5+0.5i$. With $n = 2$ the result was $-7.8\times 10^{-7}-5.6\times 10^{-7}i$ instead of $-2\times 10^{-9}$.

### 4.2 Change of Modulus

For $m$ very close to 1, the projection is not enough. With $|1-m|$ from $10^{-5}$ to $10^{-10}$ (125 cases), the doubling with projection had a 90th percentile of $4\times 10^{3}$ and a worst case of $7.8\times 10^{6}$, in units of $\varepsilon$ times $\max(|u|, \text{condition number})$.

Jacobi's imaginary transformation (A&S 16.20.1 to 16.20.3, [DLMF Table 22.6.1](https://dlmf.nist.gov/22.6.T1)) changes the parameter to $1-m$:

$$\mathrm{sn}(u|m) = -i\thinspace\mathrm{sc}(iu|1-m), \qquad \mathrm{cn}(u|m) = \mathrm{nc}(iu|1-m), \qquad \mathrm{dn}(u|m) = \mathrm{dc}(iu|1-m).$$

It is an identity for all complex $m$. Computing $1-m$ is exact for $m$ in $[1/2, 2]$. The other changes of modulus do not help here: $1/m$ is also near 1, and $m/(m-1)$ is huge.

The instability is not confined to $m$ near 1. Mapping plain doubling over a grid of complex $m$ with $|u|$ up to $10^7$ in four directions, it was unstable roughly where $3/4 \le \mathrm{Re}\thinspace m \le 9/4$ and $|\mathrm{Im}\thinspace m| \le 1$, and stable everywhere with $\mathrm{Re}\thinspace m \le 1/2$. Since $m \mapsto 1-m$ maps $\mathrm{Re}\thinspace m > 1/2$ to $\mathrm{Re} < 1/2$, the transformation is used when $u$ needs halving and $\mathrm{Re}\thinspace m > 1/2$. A cutoff on $|1-m|$ does not work: plain doubling is still unstable at $|1-m| = 0.5$, and if $m$ is moderately close to 1 without being small, $1-m$ can be moderately close to 1 too.

Worst errors, in units of $\varepsilon$ times $\max(|u|, \text{condition number})$:

| sweep | projection | transformation alone | transformation and projection |
|---|---|---|---|
| $\lvert 1-m\rvert$ from $10^{-5}$ to $10^{-10}$ | $7.8\times 10^{6}$ | 2.25 | 2.25 |
| $m$ near 1, $\lvert 1-m\rvert \ge 10^{-4}$ | 2.89 | 2.78 | 2.78 |
| grid of complex $m$ | 2.78 | 3.19 | 2.78 |
| $\lvert 1-m\rvert$ from 0.5 to 100 | 6.17 | 19.4 | 4.58 |
| near poles of sn | 2.32 | 2.15 | 2.15 |
| near zeros of dn | 1.76 | 1.46 | 1.46 |
| random sweep (units of $\varepsilon\lvert u\rvert$) | 59.6 | 59.6 | 59.6 |

The projection columns use the $|d| \ge 10^{-3}$ guard. The combination is best or equal everywhere. The projection is still needed with the transformation: without it the worst case is 19.4, at $m = 0.65-0.36i$ and $u = 10^8$, just past the switch, where the transformed $1-m = 0.35+0.36i$ is still close enough to the unstable region to lose some accuracy.

Some individual results get slightly worse. For example, `jacobi_cn(1e6*%i, 0.99+0.01*%i)` goes from $3.7\times 10^{-11}$ to $9.6\times 10^{-11}$, still under $\varepsilon|u| = 2.2\times 10^{-10}$. Over the sweep of $m$ near 1 the transformation is better on average: the median falls from 0.82 to 0.55.

Dividing by the transformed cn is safe. Its zeros are the poles of sn$(u|m)$, where the result is ill-conditioned anyway, and the near-pole sweep above shows no loss.

## 5 Cost

### 5.1 Timing

Times are the minimum of 7 runs, in each of two separate SBCL processes. "Original" is `master` before the change; "with bound" is the final version, described in the next section.

| | original | doubling, $K(m)$ always | doubling, with bound | sn always via duplication |
|---|---|---|---|---|
| real $m = 0.7$, 200,000 `sn` calls | 0.33–0.36 s | 0.34–0.37 s | 0.36–0.42 s | 0.44–0.46 s |
| real $m = 0.999$, 200,000 `sn` calls | 0.45–0.54 s | 0.49–0.54 s | 0.55–0.57 s | 0.64–0.67 s |
| $m = 0.5+0.5i$, 20,000 `sn` calls | 0.12–0.13 s | 0.94–0.98 s | 0.13–0.18 s | 0.95–1.04 s |

The real-$m$ timings vary by 10–20% between runs. In the real-$m$ rows $u$ is real too, so neither "$K(m)$ always" nor "with bound" computes $K(m)$: both return $n = 0$ from the first test, and their difference is noise. The bound matters only when $u$ or $m$ is complex, as in the last row.

**Routing sn through duplication.** `ELLIPTIC-SN-CN-DN-DESCENDING` always calls the duplication function, so `ELLIPTIC-SN-DESCENDING` could too, and the halving test could move into the duplication function. But `DESCENDING-LANDEN-SN-CN-DN` does three divisions per Landen step instead of one, so every `sn` call would be about 25–35% slower for real $m$, even when nothing is halved. `ELLIPTIC-SN-DESCENDING` therefore calls `DESCENDING-LANDEN-SN` when $n = 0$.

**Computing K(m) on every call.** The first version of `JACOBI-ARG-HALVINGS` computed $K(m)$ on every call with complex $u$ or $m$. For complex $m$, `bf-elliptic-k` costs about 40 µs, about 0.8 s per 20,000 calls on its own, so `sn` became about 7 times slower than before, even for small arguments that are never halved.

### 5.2 Avoiding the Cost of K(m)

$K(m) = \pi/(2\thinspace\mathrm{AGM}(1, \sqrt{1-m}))$, and each step of the AGM produces an arithmetic and a geometric mean, neither larger in modulus than the larger of its two arguments. So

$$|\mathrm{AGM}(1,\sqrt{1-m})| \le \max\left(1, \sqrt{|1-m|}\right),$$

and therefore

$$|\mathrm{Im}\thinspace v| = \left|\mathrm{Im}\frac{\pi u}{2K(m)}\right| \le |u| \thinspace |\mathrm{AGM}(1,\sqrt{1-m})| \le |u| \max\left(1, \sqrt{|1-m|}\right).$$

`JACOBI-ARG-HALVINGS` first checks this bound against the limit, and computes $K(m)$ only when the bound exceeds it. The bound costs a `sqrt` and two `abs`.

The bound only needs to be cheap and never too small. Checked against the exact value for 4,000 random $m$ with $|m|$ from $10^{-3}$ to $10^4$ in all directions, the ratio of exact value to bound was at most 0.99975, so the bound never skips a needed halving. The median ratio was 0.36 and the 10th percentile 0.08. So for some $u$ near the limit $K(m)$ is computed unnecessarily, but no result changes: the fixed and random sweeps give results identical to computing $K(m)$ every time.

With the bound, complex $m$ is back to within about 10–50% of the original time.

## 6 Bigfloats

At `fpprec:32`, a sweep of 9 values of $m$ with $|u|$ up to $10^5$ showed the unreduced path is better on every count:

- **Accuracy.** Worst error 8.7 units of $\varepsilon|u|$ unreduced against 11.6 reduced. At $u = 10^{20}i$, $m = 0.5+0.5i$, the relative error is $2.4\times 10^{-13}$ unreduced and $7.7\times 10^{-13}$ reduced, with $\varepsilon|u| = 1.2\times 10^{-12}$. Reducing adds the rounding errors in $K(m)$ and $K(1-m)$.
- **Time.** About 8 ms per call from $u = 10^5 i$ to $10^{12} i$. `DESCENDING-BASE-P` needs $|m| < \varepsilon e^{-2|\mathrm{Im}\thinspace u|}$, so large arguments take extra Landen steps, but only about $\log|\mathrm{Im}\thinspace u|$ of them, and `exp` of a huge bigfloat costs nothing special.

So bigfloats are never reduced, and likewise never halved with the duplication formula. The test is `CL:NUMBERP`, because `NUMBERP` is shadowed in the `bigfloat` package and true for bigfloats there.

## 7 Code Structure

The fix lives inside `ELLIPTIC-SN-DESCENDING` and `ELLIPTIC-SN-CN-DN-DESCENDING`, so `sn`, `cn`, `dn` and `elliptic-eu` call them unchanged:

- The recursive Landen functions are renamed `DESCENDING-LANDEN-SN` and `DESCENDING-LANDEN-SN-CN-DN`, changing only the `defun` lines and the recursive calls. Keeping them as global functions rather than local `labels` functions avoids reindenting their bodies.
- `JACOBI-ARG-HALVINGS` returns $n$: 0 for bigfloats, for real $u$ with real $m$, and when the cheap bound is below the threshold. Otherwise it computes $K(m)$ and the exact $n$.
- `DESCENDING-LANDEN-DUPLICATION` evaluates at $u/2^n$, using `SCALE-FLOAT` on the real and imaginary parts, and doubles $n$ times, projecting back onto the curve after each step when $|s| \le 2$. A real $u$ is scaled as a real number. CL's `complex` returns a complex float such as `#C(0.5d0 0.0d0)` even when the imaginary part is zero, so scaling every $u$ as complex would make real results complex and run the real path in complex arithmetic.
- `DESCENDING-LANDEN-DUPLICATION` corrects $d$ only when $|d| \ge 10^{-3}$.
- `ELLIPTIC-SN-CN-DN-DESCENDING` uses the imaginary transformation when $n > 0$ and $\mathrm{Re}\thinspace m > 1/2$. It computes $(s, c, d)$ at $(iu, 1-m)$, with its own halving count, and returns $(-is/c, 1/c, d/c)$.
- `ELLIPTIC-SN-DESCENDING` uses `DESCENDING-LANDEN-SN` alone when $n = 0$, for the speed reason in [5.1 Timing](#51-timing). Otherwise it calls `ELLIPTIC-SN-CN-DN-DESCENDING`, so that the transformation is used for sn too. That computes $K(m)$ a second time, but only for large arguments.

## 8 Conclusion

Use halving and doubling only when $|\mathrm{Im}(\pi u/(2K(m)))|$ exceeds the threshold, and never for bigfloats. After each doubling, project $s$ and $c$ back onto the curve when $|s| \le 2$, and $d$ when also $|d| \ge 10^{-3}$. When $\mathrm{Re}\thinspace m > 1/2$, use Jacobi's imaginary transformation to the parameter $1-m$. With these it is as accurate as period reduction, including for $m$ very close to 1. It needs less code and leaves every small-argument result unchanged. It needs only $K(m)$, and the cheap bound means that is computed only for large arguments, so small arguments cost about what they did before.

All `rtest_elliptic` tests pass, and the full suite with share tests has only the unrelated `rtestprintf` problem 38 failure, which also fails without the change. The new tolerances were set from SBCL and still need checking on CMUCL.

## 9 References

- [DLMF §22.4(iii)](https://dlmf.nist.gov/22.4.iii), translation by half or quarter periods
- [DLMF §22.6(iv)](https://dlmf.nist.gov/22.6.iv), Jacobi's imaginary transformation
- [DLMF §22.8](https://dlmf.nist.gov/22.8), addition theorems
- T. Fukushima, "Precise and fast computation of Jacobian elliptic functions by conditional duplication", *Numer. Math.* 123 (2013), 585–605.
