# Computing elliptic_eu(u, m) for complex m

This note explains the complex-$m$ case of `elliptic-eu` in `src/ellipt.lisp`
(branch `bug-5715-elliptic-eu-inaccurate`).  It computes

```math
E(u \mid m) = \int_0^u \mathrm{dn}^2(t \mid m)\thinspace dt
```

for complex $m$ and real or complex $u$, in floats and bigfloats.  Real $m$ is
handled by the other two clauses of `elliptic-eu`, which are unchanged.

## Notation

* $E(u \mid m)$ is `elliptic_eu(u, m)`.
* $E(m)$ is `elliptic_ec(m)` and $K(m)$ is `elliptic_kc(m)`.
* $K(m)$, $E(m)$, $K(1-m)$ and $E(1-m)$ are `ell-k`, `ell-e`, `ell-kp` and
  `ell-ep` in the code: principal values from `bf-elliptic-k` and
  `bf-elliptic-ec` (Carlson's $R_F$ and $R_D$).
* $\mathrm{sn}$, $\mathrm{cn}$, $\mathrm{dn}$ are taken at parameter $m$.

## 1. Outline

1. Reduce $u$ by the periods $2K(m)$ and $2iK(1-m)$ to a point $w$ near the
   origin (section 2).
2. Compute $\mathrm{sn}(w \mid m)$, $\mathrm{cn}(w \mid m)$,
   $\mathrm{dn}(w \mid m)$ with one call to `elliptic-sn-cn-dn-descending`.
3. Evaluate Carlson's forms.  They give $E(w' \mid m)$ exactly, for a point
   $w'$ with $\mathrm{sn}(w' \mid m) = \mathrm{sn}(w \mid m)$ that need not be
   $w$ (section 3).
4. Recover $E(w \mid m)$ from $E(w' \mid m)$ (section 4), and add back the
   reduction.

The parameter $m$ is never changed; only $u$ is reduced.

## 2. Reduction by the periods

$\mathrm{dn}^2(u \mid m)$ has periods $2K(m)$ and $2iK(1-m)$, and $E(u \mid m)$
is quasi-periodic:

```math
E(z + 2K(m) \mid m) = E(z \mid m) + 2E(m),
```

```math
E(z + 2iK(1-m) \mid m) = E(z \mid m) + 2i\bigl(K(1-m) - E(1-m)\bigr).
```

These hold for $0 < m < 1$.  Both sides are analytic in $m$ off the cuts of
$K(m)$, $E(m)$ (on $[1, \infty)$) and of $K(1-m)$, $E(1-m)$ (on
$(-\infty, 0]$), so they hold for every non-real $m$ by analytic continuation.
For complex $m$ the periods $\omega_1 = 2K(m)$ and $\omega_2 = 2iK(1-m)$ are
complex, so the lattice they span is skewed relative to the real and imaginary
axes.

`lattice-coords` solves $z = a\thinspace\omega_1 + b\thinspace\omega_2$ for real
$a$, $b$, a $2 \times 2$ real linear system with determinant

```math
\Delta = \mathrm{Re}\thinspace\omega_1\thinspace\mathrm{Im}\thinspace\omega_2 - \mathrm{Re}\thinspace\omega_2\thinspace\mathrm{Im}\thinspace\omega_1 .
```

With $j = \mathrm{round}(a)$ and $k = \mathrm{round}(b)$ for $z = u$, let
$w = u - j\thinspace\omega_1 - k\thinspace\omega_2$.  Then

```math
E(u \mid m) = E(w \mid m) + 2jE(m) + 2ik\bigl(K(1-m) - E(1-m)\bigr),
```

which is `lattice-e`.

### Why the reduction is needed

Section 4 works for any $w$, so the reduction is not needed for correctness.
It is needed because Maxima's $\mathrm{sn}$, $\mathrm{cn}$ and $\mathrm{dn}$
are not accurate for complex $m$ and large arguments.  The descending Landen
transformation in `elliptic-sn-cn-dn-descending` scales the argument by
$1/\prod_n (1 + \sqrt{\mu_n})$, which is complex when $m$ is.  For
$m = 0.5 + 0.5i$ the factor is $0.894 - 0.170i$, so the final call to $\sin$
gets an argument whose imaginary part is about $0.17\thinspace u$:

| $u$ | final argument of $\sin$ | $\lvert\sin\rvert \approx e^{\lvert\mathrm{Im}\rvert}$ |
|---|---|---|
| $100$ | $89.4 - 17.0i$ | $2\times10^{7}$ |
| $1000$ | $893.9 - 169.9i$ | $6\times10^{73}$ |
| $3000$ | $2681.8 - 509.6i$ | $2\times10^{221}$ |
| $5000$ | $4469.6 - 849.3i$ | overflow |

At $u = 3000$, $\sin^2$ in the next Landen step overflows, and
`jacobi_sn(3000.0, 0.5+0.5*%i)` returns about $7.7\times10^{-60}$ instead of
$-1.2185 + 0.3331i$.  Without the reduction:

| | `elliptic_eu(3000.0, 0.5+0.5*%i)` |
|---|---|
| reference (50 digits) | $2349.5013343334482 - 545.45726453403568i$ |
| no reduction | $2351.4185907138053 - 545.33050331162400i$ |
| with the reduction | $2349.5013343334476 - 545.4572645340356i$ |

The error without the reduction is about $8\times10^{-4}$ relative; with it,
about $2\times10^{-16}$.  Along the real axis the unreduced code is accurate up
to about $u = 2000$ and wrong from about $2500$.  With a large imaginary part
it fails sooner; $u = 700i$ overflows.  Bigfloats do not have this problem
because of their exponent range.  Fixing large arguments in `jacobi_sn` and
friends is a separate task.

## 3. Carlson's idea

With $s = \mathrm{sn}(w \mid m)$, $c = \mathrm{cn}(w \mid m)$,
$d = \mathrm{dn}(w \mid m)$, let

```math
w' = s\thinspace R_F(c^2, d^2, 1),
```

```math
e = s\thinspace R_F(c^2, d^2, 1) - \frac{m}{3}\thinspace s^3 R_D(c^2, d^2, 1).
```

Since $c^2 = 1 - s^2$ and $d^2 = 1 - m s^2$, these are Carlson's forms of
$F(\phi \mid m)$ and $E(\phi \mid m)$ with $\sin\phi = s$.  Carlson [1],
eqs. (59) and (60), gives

```math
F(\phi, k) = \sin\phi\thinspace R_F(\cos^2\phi, 1 - k^2\sin^2\phi, 1) = R_F(c - 1, c - k^2, c),
```

```math
E(\phi, k) = R_F(c - 1, c - k^2, c) - \frac{k^2}{3} R_D(c - 1, c - k^2, c),
\qquad c = \csc^2\phi .
```

The $\sin\phi$ form of $E$ follows from homogeneity: $R_F$ has degree $-1/2$,
$R_D$ has degree $-3/2$, and
$(c - 1, c - k^2, c) = \csc^2\phi\thinspace(\cos^2\phi, 1 - k^2\sin^2\phi, 1)$.
This is also the form in the comment above `bf-elliptic-e`.

So $w'$ and $e$ are

```math
\int_0^s \frac{dt}{\sqrt{(1-t^2)(1-mt^2)}}
\quad\text{and}\quad
\int_0^s \frac{\sqrt{1-mt^2}}{\sqrt{1-t^2}}\thinspace dt
```

along the same path, with the branches that $R_F$ and $R_D$ use.  Substitute
$t = \mathrm{sn}(v \mid m)$, $dt = \mathrm{cn}(v \mid m)\thinspace\mathrm{dn}(v \mid m)\thinspace dv$.
The first integral becomes $\int_0^{w'} dv$ and the second
$\int_0^{w'} \mathrm{dn}^2(v \mid m)\thinspace dv$, so

```math
e = E(w' \mid m), \qquad \mathrm{sn}(w' \mid m) = s .
```

$w'$ is the principal inverse of $\mathrm{sn}$, and it need not be $w$.
Example: $u = 3 - 2i$, $m = 2 + i$ reduces to $w \approx 1.0830 + 1.2432i$,
but $w' \approx 1.4830 + 0.5755i$, and there $w + w' - 2K(m) = 0$.  Using $e$
directly as $E(w \mid m)$ gives $0.4805 - 0.6271i$ instead of
$1.5016 - 1.0105i$.

## 4. From $E(w' \mid m)$ to $E(w \mid m)$

$\mathrm{sn}(z \mid m)$ is elliptic of order 2 with periods $4K(m)$ and
$2iK(1-m)$.  So $\mathrm{sn}(w' \mid m) = \mathrm{sn}(w \mid m)$ means that,
for some integers $p$ and $q$, either

```math
w = w' + 2pK(m) + 2iqK(1-m)
```

or

```math
w = 2K(m) - w' + 2pK(m) + 2iqK(1-m).
```

With the quasi-periodicity of section 2 and
$E(2K(m) - z \mid m) = 2E(m) - E(z \mid m)$, which follows from the oddness of
$E(z \mid m)$, the two cases give

```math
E(w \mid m) = e + 2pE(m) + 2iq\bigl(K(1-m) - E(1-m)\bigr),
```

```math
E(w \mid m) = 2E(m) - e + 2pE(m) + 2iq\bigl(K(1-m) - E(1-m)\bigr).
```

The code computes the lattice coordinates of $w - w'$ and of $w + w' - 2K(m)$
and uses the case whose coordinates are integers (`off-lattice` picks the one
closer to integers).  The choice is clear-cut: $w'$ is computed to a few ulps,
while the two candidates differ by $2w - 2K(m)$, which is $O(1)$ in lattice
coordinates unless $w$ is congruent to $K(m)$, where both cases are valid and
give the same value.

Both cases occur in practice.  In 1600 evaluations at random $u$ and $m$, the
second case occurred about 19% of the time, and the first with $w - w'$ a
nonzero period about 4% of the time.

The result is

```math
E(u \mid m) = E(w \mid m) + 2jE(m) + 2ik\bigl(K(1-m) - E(1-m)\bigr).
```

Cost: $K(m)$, $E(m)$, $K(1-m)$, $E(1-m)$; one call to
`elliptic-sn-cn-dn-descending`; one each of $R_F$ and $R_D$.  The single call
returns the same $s$, $c$ and $d$ as `sn`, `cn` and `dn` (bit for bit), which
for complex $m$ would each run the descending recursion.

## 5. Things that were tried and are not needed

### A shift by $\pm iK(1-m)$ away from the poles

$E(u \mid m)$ has simple poles at $iK(1-m) + 2pK(m) + 2iqK(1-m)$.  An earlier
version also shifted $w$ by $\pm iK(1-m)$, using

```math
E(w + s\thinspace iK(1-m) \mid m) = E(w \mid m) + \frac{\mathrm{cn}(w \mid m)\thinspace\mathrm{dn}(w \mid m)}{\mathrm{sn}(w \mid m)} + s\thinspace i\bigl(K(1-m) - E(1-m)\bigr),
\qquad s = \pm 1,
```

to keep $w$ away from them.  It does not improve accuracy.  At distance
$\delta$ from the pole, both versions have relative error about
$\varepsilon\thinspace\lvert u\rvert/\delta$, which is the conditioning of
$E(u \mid m)$ near a pole:

| $\delta$ | with the shift | without (current code) |
|---|---|---|
| $10^{-2}$ | $8.7\times10^{-15}$ | $1.8\times10^{-14}$ |
| $10^{-4}$ | $8.7\times10^{-13}$ | $3.3\times10^{-13}$ |
| $10^{-6}$ | $8.7\times10^{-11}$ | $2.3\times10^{-10}$ |
| $10^{-8}$ | $8.7\times10^{-9}$ | $1.9\times10^{-8}$ |

($m = 0.5 + 0.5i$, $u = iK(1-m) + \delta(1 + i)$, so
$\varepsilon\thinspace\lvert u\rvert/\lvert\delta(1+i)\rvert$ is about
$1.3\times10^{-14}$, $10^{-12}$, $10^{-10}$, $10^{-8}$.  Both columns follow it
to within a factor of a few.)

### $E(\mathrm{am}(u \mid m) \mid m)$

For real $u$ and $0 \le m < 1$, $E(u \mid m) = E(\mathrm{am}(u \mid m) \mid m)$,
and the real-$m$ code uses this on its reduced argument.  For complex $u$ or
$m$ it does not hold globally, even with a correct $\mathrm{am}$: $\mathrm{am}$
follows Mathematica's branch cuts and jumps by $\pm\pi$ across them, and
$E(\phi + \pi \mid m) = E(\phi \mid m) + 2E(m)$, so
$E(\mathrm{am}(u \mid m) \mid m)$ jumps by $\pm 2E(m)$ where $E(u \mid m)$ is
continuous.  On a reduced region, $E(\mathrm{am}(w \mid m) \mid m)$ and $e$ are
the same principal-branch construction; they agreed to a few ulps on a grid
for 17 values of $m$ and fail at the same points, so $\mathrm{am}$ would not
avoid section 4.

### Lawden's formula

The real-$m$ clause for complex $u$ uses Lawden's formula, the addition
theorem with $\mathrm{sn}(iv \mid m) = i\thinspace\mathrm{sc}(v \mid 1-m)$ and
Jacobi's imaginary transformation of $E$.  It holds for complex $m$ too
(checked against quadrature to 25 digits), but it reduces complex $u$ to
$E(\mathrm{Re}\thinspace u \mid m)$ and $E(\mathrm{Im}\thinspace u \mid 1-m)$.
For complex $m$ those still need a method for real $u$ and complex $m$, which
the real-$m$ code cannot provide: there is no real period to reduce by, and
`(> m 1)` and `(< m1 1)` have no method for complex numbers.  The complex-$m$
clause handles real and complex $u$ directly.

## 6. Round-off

The reduction loses about $\lvert u\rvert\thinspace\varepsilon$ in absolute
terms: $K(m)$ and $K(1-m)$ have relative errors of a few ulps, multiplied by
$j, k \approx \lvert u\rvert$, and the subtraction cancels.  The lattice terms
$2jE(m)$ and $2ik(K(1-m) - E(1-m))$ add about as much.  But $E(u \mid m)$ grows
linearly in $u$, so the relative error stays $O(\varepsilon)$.  This matches
the conditioning: rounding $u$ to a double changes $E(u \mid m)$ by about
$\varepsilon\thinspace\lvert u\thinspace\mathrm{dn}^2(u \mid m)\rvert$, the
same size.

Measured relative error, doubles, 128 points in four directions for
$m = 0.5+0.5i$, $2+i$, $-3+0.5i$, $0.9+0.05i$, against 50-digit references:

| $\lvert u\rvert$ | max | median |
|---|---|---|
| $10$ | $3.8\times10^{-15}$ | $4.6\times10^{-16}$ |
| $10^2$ | $3.5\times10^{-15}$ | $4.5\times10^{-16}$ |
| $10^3$ | $7.8\times10^{-15}$ | $3.4\times10^{-16}$ |
| $10^4$ | $2.8\times10^{-15}$ | $5.3\times10^{-16}$ |
| $10^5$ | $3.8\times10^{-15}$ | $3.7\times10^{-16}$ |
| $10^6$ | $9.6\times10^{-15}$ | $5.3\times10^{-16}$ |
| $10^7$ | $8.7\times10^{-15}$ | $5.2\times10^{-16}$ |
| $10^8$ | $8.8\times10^{-15}$ | $4.2\times10^{-16}$ |

If one component of the result is much smaller than
$\lvert E(u \mid m)\rvert$, it still gets an absolute error of about
$\lvert u\rvert\thinspace\varepsilon$, so its own relative error can be large.
Doing better for exact $u$ would need the reduction in extra precision.

## 7. Validation

* Quadrature references: $\int_0^u \mathrm{dn}^2(t \mid m)\thinspace dt$ by
  mpmath along two different pole-free paths, accepted only when they agree.
  This works because $\mathrm{dn}^2$ has zero residues, so any two pole-free
  paths give the same integral.  119 points, 12 values of $m$ (including
  $3 + 10^{-3}i$ and $-2 - 10^{-3}i$ near the cuts) by 11 values of $u$ up to
  $\lvert u\rvert \approx 14$: worst relative error $1.3\times10^{-14}$, most a
  few ulps.  The larger errors come with $\lvert m\rvert$ from 5 to 7 and are
  probably from $\mathrm{sn}$, $\mathrm{cn}$, $\mathrm{dn}$.
* Large $u$: the table in section 6.
* Bigfloats at `fpprec:32`: relative errors $10^{-33}$ to $10^{-31}$ against
  45-digit references.
* Jump test: 800 random $(u, m)$ with $\lvert m\rvert$ from 0.01 to 30 in all
  directions and $\lvert u\rvert$ up to 17.  At each, compare
  $E(u+h \mid m) - E(u \mid m)$ with $\int_u^{u+h}\mathrm{dn}^2$ for
  $\lvert h\rvert = 0.05$.  A wrong branch anywhere would show as a jump of a
  period constant.  None found.
* `tests/rtest_elliptic.mac` has float and bigfloat tests for complex $m$: $u$
  not reduced with $w' = w$, for complex and for real $u$; $u$ reduced with
  $w + w' - 2K(m) = 0$; $u$ reduced with $w' = w$; and $u = 3000$, which needs
  the reduction.  Tolerances are the errors observed with SBCL.

## 8. Limitations

* The clause is selected by `complexp m`.  A Lisp complex with zero imaginary
  part takes it; at $m = 1$ it would hit `elliptic_kc(1) is undefined`.  The
  simplifier passes real $m$ as a real, so this does not happen from Maxima.
* For $m$ just off the cuts ($m > 1$ or $m < 0$ with a tiny imaginary part),
  $K(m)$ and $K(1-m)$ jump across the cut, but each side gives a valid pair of
  periods, and $E(u \mid m)$ is analytic in $m$ there.  Tested at
  $3 + 10^{-3}i$ and $-2 - 10^{-3}i$.
* Accuracy for large $\lvert m\rvert$ is limited by $\mathrm{sn}$, $\mathrm{cn}$,
  $\mathrm{dn}$.
* `jacobi_sn`, `jacobi_cn` and `jacobi_dn` themselves are still wrong for
  floats with complex $m$ and large arguments (section 2).  That is a separate
  task.

## References

1. B. C. Carlson, "Numerical computation of real or complex elliptic
   integrals," *Numerical Algorithms* 10 (1995), 13–26,
   [doi:10.1007/BF02198293](https://doi.org/10.1007/BF02198293); preprint
   [arXiv:math/9409227](https://arxiv.org/abs/math/9409227).  Eqs. (59), (60)
   (numbered as in the arXiv version).
2. NIST Digital Library of Mathematical Functions,
   [§19.25(i)](https://dlmf.nist.gov/19.25), eq. 19.25.5.
