# Jacobi sn, cn and dn for Large Arguments

This note compares the ways we tried to fix `jacobi_sn`, `jacobi_cn` and `jacobi_dn` for large arguments in `src/ellipt.lisp`. The problem was found while working on `elliptic_eu` (bug #5715). The conclusion is to halve the argument and use the duplication formulas, and only when the argument is large.

## The Problem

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

## The Cause

The descending Landen transformation divides the argument by $1+\sqrt{\mu}$ at each step and ends with $\sin v$ and $\cos v$, where

$$v = \frac{u}{\prod (1+\sqrt{\mu_n})} = \frac{\pi u}{2K(m)},$$

since $K(m) = \frac{\pi}{2}\prod(1+\sqrt{\mu_n})$. The next step squares $\sin v$, and $|\sin v| \approx e^{|\mathrm{Im}\thinspace v|}/2$, so with doubles $s^2$ overflows once $|\mathrm{Im}\thinspace v|$ exceeds about $\frac{1}{2}\log(\text{most-positive-double-float}) \approx 355$. For larger arguments `sin` itself overflows. For complex $m$ the factor $\pi/(2K(m))$ is complex, so even a real $u$ gives $v$ a large imaginary part. For $m = 0.5+0.5i$ the factor is $0.8939-0.1699i$, and the real-axis failure starts near $u \approx 355/0.1699 \approx 2090$, which is what we saw.

Bigfloats have no exponent limit, so they never overflow.

## Argument Reduction

The first fix reduces $u$ by the periods before the Landen transformation.

### Reducing Always

Reduce $u$ to $w = u - j\cdot 2K(m) - k\cdot 2iK(1-m)$, with $j$ and $k$ the rounded lattice coordinates of $u$ (below, $K' = K(1-m)$), then fix the signs with (A&S 16.8.1, [DLMF §22.4(iii)](https://dlmf.nist.gov/22.4.iii))

| | shift by $2K(m)$ | shift by $2iK(1-m)$ |
|---|---|---|
| sn | $-\mathrm{sn}$ | $\mathrm{sn}$ |
| cn | $-\mathrm{cn}$ | $-\mathrm{cn}$ |
| dn | $\mathrm{dn}$ | $-\mathrm{dn}$ |

We used the $2K$, $2iK'$ lattice rather than the common periods $4K$, $4iK'$. With the larger lattice, $w$ can land near $\pm 2iK'$, where the Landen intermediates are huge and cancel.

This fixed every failing case, with errors at the level the conditioning allows. Its drawback is that it also changes results for small arguments: seven existing `rtest_elliptic` tolerances had to be raised. For example, `jacobi_sn(20.0*%i, 0.75)` went from $3.9\times 10^{-15}$ to $4.8\times 10^{-15}$, and the `jacobi_am` bigfloat problems at `u = 1.5b0` went from $2.3\times 10^{-32}$ to $3.5\times 10^{-32}$. Subtracting rounded multiples of $2K$ and $2iK'$ adds error. It also always costs $K(m)$, $K(1-m)$ and a lattice solve.

### Reducing Only Large Arguments

A sweep of 12 values of $m$ (complex, real $m > 1$, real $m < 0$, near 0, near 1), with $u$ real, imaginary and diagonal and $|u|$ from 10 to 3000, compared the unreduced code with the reduced code against mpmath:

- Below the overflow point the unreduced code was as accurate as the reduced code, usually within an ulp or two of $u$. It never degrades gradually.
- Every failure had $|\mathrm{Im}\thinspace v| > 400$, and every case with $|\mathrm{Im}\thinspace v| < 355$ was correct. A few cases above 355 happened to come out right, because once $s^2$ is infinite the formulas can still collapse to something finite.

So the reduction is done only when

$$\left|\mathrm{Im}\frac{\pi u}{2K(m)}\right| > \frac{1}{4}\log(\text{most-positive-double-float}) \approx 177,$$

half the overflow point, which keeps $s^2 \le e^{354}$. Below that, `u` is used unchanged. With this, all existing `rtest_elliptic` tests pass with their original tolerances. $K(1-m)$ and the lattice solve are computed only when reducing.

## Duplication Formula

Instead of subtracting periods, halve $u$ the fewest times $n$ that bring $|\mathrm{Im}\thinspace v|$ under the same threshold, evaluate at $u/2^n$, and apply the duplication formulas $n$ times. They follow from [DLMF 22.8.1](https://dlmf.nist.gov/22.8.E1) to [22.8.3](https://dlmf.nist.gov/22.8.E3) with $v = u$:

$$\mathrm{sn}(2u|m) = \frac{2scd}{1-ms^4}, \qquad \mathrm{cn}(2u|m) = \frac{c^2-s^2d^2}{1-ms^4}, \qquad \mathrm{dn}(2u|m) = \frac{d^2-ms^2c^2}{1-ms^4},$$

where $s = \mathrm{sn}(u|m)$, $c = \mathrm{cn}(u|m)$ and $d = \mathrm{dn}(u|m)$.

A rounding error at doubling step $k$ grows by $2^{n-k}$, so the total is about $\varepsilon 2^n|u_0| = \varepsilon|u|$, the same as the problem's own conditioning. On 381 random cases above the threshold ($m$ in $[-4,4]^2$, $|u|$ from 300 to $10^5$ in random directions), errors in units of $\varepsilon|u|$ were:

| | median | 90th percentile | max |
|---|---|---|---|
| period reduction | 2.75 | 8.1 | 183 |
| halving and doubling | 2.13 | 6.7 | 60 |

Each method is occasionally up to about 25 times worse than the other on individual cases, but both stay within the conditioning. On the fixed sweep the worst cases were 139 for doubling and 243 for reduction. For the six double-float regression cases, doubling was more accurate on five; the exception is $u = 700i$, $m = 0.5$, at about $1.6\thinspace\varepsilon|u|$.

Compared with reduction, doubling needs no $K(1-m)$, no lattice solve and no sign corrections. Halving by $2^n$ is exact, and $n$ is small: about 10 for $|u| = 10^5$. It still needs $K(m)$ to choose $n$, because the scale factor depends on $m$, but only for large arguments (see [Avoiding the Cost of K(m)](#avoiding-the-cost-of-km)). And when `ELLIPTIC-SN-DESCENDING` has to double, it must compute cn and dn as well as sn.

One risk that reduction does not have: if an intermediate $2^k u_0$ lands very close to a pole, $1-ms^4$ cancels and $s^4$ can overflow. With doubles that needs $|s| \gtrsim 10^{77}$, which none of the cases came close to. An intermediate exactly on a pole would divide by zero.

## Cost

### Timing

Times are the minimum of 7 runs, in each of two separate SBCL processes. "Original" is `master` before the change; "with bound" is the final version, described in the next section.

| | original | doubling, $K(m)$ always | doubling, with bound | sn always via duplication |
|---|---|---|---|---|
| real $m = 0.7$, 200,000 `sn` calls | 0.33–0.36 s | 0.34–0.37 s | 0.36–0.42 s | 0.44–0.46 s |
| real $m = 0.999$, 200,000 `sn` calls | 0.45–0.54 s | 0.49–0.54 s | 0.55–0.57 s | 0.64–0.67 s |
| $m = 0.5+0.5i$, 20,000 `sn` calls | 0.12–0.13 s | 0.94–0.98 s | 0.13–0.18 s | 0.95–1.04 s |

The real-$m$ timings vary by 10–20% between runs. In the real-$m$ rows $u$ is real too, so neither "$K(m)$ always" nor "with bound" computes $K(m)$: both return $n = 0$ from the first test, and their difference is noise. The bound matters only when $u$ or $m$ is complex, as in the last row.

**Routing sn through duplication.** `ELLIPTIC-SN-CN-DN-DESCENDING` always calls the duplication function, so `ELLIPTIC-SN-DESCENDING` could too, and the halving test could move into the duplication function. But `DESCENDING-LANDEN-SN-CN-DN` does three divisions per Landen step instead of one, so every `sn` call would be about 25–35% slower for real $m$, even when nothing is halved. `ELLIPTIC-SN-DESCENDING` therefore calls `DESCENDING-LANDEN-SN` when $n = 0$.

**Computing K(m) on every call.** The first version of `JACOBI-ARG-HALVINGS` computed $K(m)$ on every call with complex $u$ or $m$. For complex $m$, `bf-elliptic-k` costs about 40 µs, about 0.8 s per 20,000 calls on its own, so `sn` became about 7 times slower than before, even for small arguments that are never halved.

### Avoiding the Cost of K(m)

$K(m) = \pi/(2\thinspace\mathrm{AGM}(1, \sqrt{1-m}))$, and each step of the AGM produces an arithmetic and a geometric mean, neither larger in modulus than the larger of its two arguments. So

$$|\mathrm{AGM}(1,\sqrt{1-m})| \le \max\left(1, \sqrt{|1-m|}\right),$$

and therefore

$$|\mathrm{Im}\thinspace v| = \left|\mathrm{Im}\frac{\pi u}{2K(m)}\right| \le |u| \thinspace |\mathrm{AGM}(1,\sqrt{1-m})| \le |u| \max\left(1, \sqrt{|1-m|}\right).$$

`JACOBI-ARG-HALVINGS` first checks this bound against the limit, and computes $K(m)$ only when the bound exceeds it. The bound costs a `sqrt` and two `abs`.

The bound only needs to be cheap and never too small. Checked against the exact value for 4,000 random $m$ with $|m|$ from $10^{-3}$ to $10^4$ in all directions, the ratio of exact value to bound was at most 0.99975, so the bound never skips a needed halving. The median ratio was 0.36 and the 10th percentile 0.08. So for some $u$ near the limit $K(m)$ is computed unnecessarily, but no result changes: the fixed and random sweeps give results identical to computing $K(m)$ every time.

With the bound, complex $m$ is back to within about 10–50% of the original time.

## Bigfloats

At `fpprec:32`, a sweep of 9 values of $m$ with $|u|$ up to $10^5$ showed the unreduced path is better on every count:

- **Accuracy.** Worst error 8.7 units of $\varepsilon|u|$ unreduced against 11.6 reduced. At $u = 10^{20}i$, $m = 0.5+0.5i$, the relative error is $2.4\times 10^{-13}$ unreduced and $7.7\times 10^{-13}$ reduced, with $\varepsilon|u| = 1.2\times 10^{-12}$. Reducing adds the rounding errors in $K(m)$ and $K(1-m)$.
- **Time.** About 8 ms per call from $u = 10^5 i$ to $10^{12} i$. `DESCENDING-BASE-P` needs $|m| < \varepsilon e^{-2|\mathrm{Im}\thinspace u|}$, so large arguments take extra Landen steps, but only about $\log|\mathrm{Im}\thinspace u|$ of them, and `exp` of a huge bigfloat costs nothing special.

So bigfloats are never reduced, and likewise never halved with the duplication formula. The test is `CL:NUMBERP`, because `NUMBERP` is shadowed in the `bigfloat` package and true for bigfloats there.

## Code Structure

The fix lives inside `ELLIPTIC-SN-DESCENDING` and `ELLIPTIC-SN-CN-DN-DESCENDING`, so `sn`, `cn`, `dn` and `elliptic-eu` call them unchanged:

- The recursive Landen functions are renamed `DESCENDING-LANDEN-SN` and `DESCENDING-LANDEN-SN-CN-DN`, changing only the `defun` lines and the recursive calls. Keeping them as global functions rather than local `labels` functions avoids reindenting their bodies.
- `JACOBI-ARG-HALVINGS` returns $n$: 0 for bigfloats, for real $u$ with real $m$, and when the cheap bound is below the threshold. Otherwise it computes $K(m)$ and the exact $n$.
- `DESCENDING-LANDEN-DUPLICATION` evaluates at $u/2^n$, using `SCALE-FLOAT` on the real and imaginary parts, and doubles $n$ times. A real $u$ is scaled as a real number. CL's `complex` returns a complex float such as `#C(0.5d0 0.0d0)` even when the imaginary part is zero, so scaling every $u$ as complex would make real results complex and run the real path in complex arithmetic.
- `ELLIPTIC-SN-DESCENDING` uses `DESCENDING-LANDEN-SN` alone when $n = 0$, for the speed reason in [Timing](#timing).

## Conclusion

Use halving and doubling, only when $|\mathrm{Im}(\pi u/(2K(m)))|$ exceeds the threshold, and never for bigfloats. It is as accurate as period reduction, needs less code, and leaves every small-argument result unchanged. It needs only $K(m)$, and the cheap bound means that is computed only for large arguments, so small arguments cost about what they did before.

All `rtest_elliptic` tests pass, and the full suite with share tests has only the unrelated `rtestprintf` problem 38 failure, which also fails without the change. The new tolerances were set from SBCL and still need checking on CMUCL.

## References

- [DLMF §22.4(iii)](https://dlmf.nist.gov/22.4.iii), translation by half or quarter periods
- [DLMF §22.8](https://dlmf.nist.gov/22.8), addition theorems
