# Mathematical Derivations for Quantum-Dot Single-Particle Orbitals

**Project:** Charge-carrier complexes in two-dimensional circular
semiconductor quantum dots\
**Implementation reference:** `OrbitalTest3.py`\
**Purpose:** Record the mathematical construction of the Type-I and
Type-II single-particle trial orbitals, their radial derivatives, and
the spatial gradients and Laplacians used by the QMC implementation.

---

## 1. Model, notation and scope

The orbitals developed here are radially symmetric functions in a
two-dimensional circular quantum dot. The position of a carrier is

$$
\mathbf r=(x,y),
\qquad r=|\mathbf r|=\sqrt{x^2+y^2},
$$

and the dot radius is $R$. Circular symmetry means that the
single-particle orbital depends on position only through $r$:

$$
\phi(\mathbf r)=\phi(r).
$$

These are **single-particle orbitals**. They are not, by themselves, the
complete correlated many-particle trial wavefunction used for an
exciton, trion or biexciton. In a QMC calculation, the orbitals form
part of the many-particle wavefunction, alongside the appropriate
antisymmetry and correlation factors.

The construction follows the physical requirements recorded during the
project:

- Type-I electrons and holes are confined to the dot.
- In the Type-II model considered here, the hole is confined inside
    the dot and the electron is excluded from the dot.
- The orbital should vanish at the hard-wall boundary.
- The confined orbital should have a physically motivated
    zero-parameter limit.
- The Type-II electron orbital should decay at large radius.
- The variational forms should avoid unwanted nodes; a Padé
    denominator must also remain non-zero.
- The orbital and its derivatives should be well behaved within each
    region where the potential is finite.

The hard-wall model is an idealised model choice. It should not be
interpreted as a universal description of every real Type-I or Type-II
heterostructure.

### Notation used in the code

| Symbol | Meaning |
|---|---|
| $R$ | Dot radius |
| $A$ | Amplitude of the Type-I Bessel contribution |
| $j_{0,1}$ | First positive zero of $J_0$, approximately $2.4048255576957728$ |
| $k=j_{0,1}/R$ | Radial wave number for the confined ground-state Bessel solution |
| $b_n$ | Type-I variational coefficients |
| $s=r-R$ | Distance outside the dot for a Type-II electron |
| $d>0$ | Exponential decay parameter |
| $a_n$ | Type-II polynomial numerator coefficients |
| $a_i,b_j$ | Type-II Padé numerator and denominator coefficients |

The numerical values in `OrbitalTest3.py` ($R=1$, $A=1$,
$b=[0.2,0.1]$, $d=1$, `a_poly=[0.2,0.1]`, `a_pade=[0.2]`,
`b_pade=[0.3,0.1]`) are example input parameters, not optimised physical
results.

---

## 2. Confined orbital: solution of the two-dimensional circular well

### 2.1 Starting from the Schrödinger equation

For a particle of effective mass $m^*$ in a circular region with
constant potential $V_{\mathrm{in}}$, the stationary
single-particle Schrödinger equation is

$$
-\frac{\hbar^2}{2m^*}\nabla^2\psi(\mathbf r)
+V_{\mathrm{in}}\psi(\mathbf r)
=E\psi(\mathbf r).
$$

Rearranging gives

$$
\nabla^2\psi+
\frac{2m^*(E-V_{\mathrm{in}})}{\hbar^2}\psi=0.
$$

In two-dimensional polar coordinates,

$$
\nabla^2\psi=
\frac{1}{r}\frac{\partial}{\partial r}
\left(r\frac{\partial\psi}{\partial r}\right)
+\frac{1}{r^2}\frac{\partial^2\psi}{\partial\theta^2}.
$$

The orbitals in this project are chosen to be rotationally symmetric, so
there is no angular dependence:

$$
\psi(r,\theta)=\psi(r), \qquad
\frac{\partial^2\psi}{\partial\theta^2}=0.
$$

Defining

$$
k^2=\frac{2m^*(E-V_{\mathrm{in}})}{\hbar^2},
$$

the radial equation becomes

$$
\frac{1}{r}\frac{d}{dr}
\left(r\frac{d\psi}{dr}\right)+k^2\psi=0,
$$

or, equivalently,

$$
\boxed{
\frac{d^2\psi}{dr^2}
+\frac{1}{r}\frac{d\psi}{dr}
+k^2\psi=0.
}
$$

This is the Bessel differential equation of order zero.

### 2.2 Bessel-function solution and boundary conditions

The general order-zero solution is

$$
\psi(r)=A J_0(kr)+B Y_0(kr),
$$

where $J_0$ and $Y_0$ are Bessel functions of the first and second
kinds. The $Y_0$ solution diverges logarithmically at the origin, so a
finite ground-state orbital requires $B=0$. Thus,

$$
\psi(r)=A J_0(kr).
$$

For an infinite circular well, the orbital must vanish at the boundary:

$$
\psi(R)=0 \quad\Longrightarrow\quad
J_0(kR)=0.
$$

For the lowest radial state, choose the first positive zero $j_{0,1}$
of $J_0$:

$$
kR=j_{0,1}, \qquad \boxed{k=\frac{j_{0,1}}{R}},
$$

where

$$
j_{0,1}\simeq 2.4048255576957728.
$$

The confined ground-state solution is therefore

$$
\boxed{
\psi_0(r)=
\begin{cases}
A J_0\!\left(j_{0,1}r/R\right), & 0\le r<R,\\
0, & r\ge R.
\end{cases}
}
$$

This provides the physically motivated starting point for the Type-I
electron and hole orbitals, and for the confined Type-II hole orbital.

---

## 3. Type-I orbital with variational freedom

The Bessel solution is a useful starting point, but a QMC trial orbital
benefits from adjustable parameters. The code adds terms that vanish at
the dot boundary while allowing the radial shape to change:

$$
\boxed{
\phi_{\mathrm I}(r)=
\begin{cases}
A J_0(kr)+
\displaystyle\sum_{n=1}^{N_b}
b_n\left[1-\left(\frac rR\right)^2\right]^{n+1},
& r<R,\\[1.2ex]
0,&r\ge R.
\end{cases}
}
$$

Here $k=j_{0,1}/R$. Each variational term vanishes at $r=R$, because
the factor in square brackets becomes zero. The Bessel term also
vanishes there by construction. The parameters $b_n$ therefore alter the
shape inside the dot without changing the boundary value.

For the current code, the example coefficients are $b_1=0.2$ and
$b_2=0.1$, so

$$
\phi_{\mathrm I}(r) =A J_0(kr)
+b_1\left[1-(r/R)^2\right]^2
+b_2\left[1-(r/R)^2\right]^3
$$

inside the dot.

The electron and hole orbitals may require different parameters because
their effective masses and therefore their single-particle confinement
scales need not be the same. The implementation shown uses one shared
parameter set as a test implementation; separate optimised
species-dependent parameters should be used where the CASINO input and
calculation require them.

### 3.1 Compact polynomial notation used in the implementation

Set

$$
u=1-\left(\frac rR\right)^2, \qquad
P(u)=\sum_{n=1}^{N_b}b_n u^{n+1}.
$$

Then

$$
\phi_{\mathrm I}(r)=A J_0(kr)+P(u).
$$

In `OrbitalTest3.py`, Horner evaluation is applied to the coefficient
list `[0.0, 0.0] + b`. This represents the polynomial with zero constant
and linear terms, followed by $b_1u^2+b_2u^3+\cdots$.

### 3.2 First radial derivative

By the chain rule,

$$
\frac{du}{dr}=-\frac{2r}{R^2}.
$$

Using the Bessel identity

$$
\frac{dJ_0(z)}{dz}=-J_1(z),
$$

the derivative of the Bessel contribution is

$$
\frac{d}{dr}\left[A J_0(kr)\right]=-AkJ_1(kr).
$$

For the variational contribution,

$$
\frac{dP}{dr} =\frac{dP}{du}\frac{du}{dr}
=-\frac{2r}{R^2}P'(u).
$$

Combining the terms,

$$
\boxed{
\phi_{\mathrm I}'(r)
=-AkJ_1(kr)-\frac{2r}{R^2}P'(u),
\qquad r<R.
}
$$

Writing the polynomial explicitly gives

$$
P'(u)= \sum_{n=1}^{N_b}(n+1)b_nu^n,
$$

and hence

$$
\phi_{\mathrm I}'(r)= -AkJ_1(kr)
-\frac{2r}{R^2} \sum_{n=1}^{N_b}(n+1)b_nu^n.
$$

### 3.3 Second radial derivative

Differentiate the first derivative again. The Bessel equation or the
Bessel recurrence identities give

$$
J_0''(z)=-\frac12\left[J_0(z)-J_2(z)\right].
$$

Therefore,

$$
\frac{d^2}{dr^2}\left[A J_0(kr)\right]=-\frac{Ak^2}{2}
\left[J_0(kr)-J_2(kr)\right].
$$

For the polynomial term, differentiate

$$
-\frac{2r}{R^2}P'(u).
$$

Using $du/dr=-2r/R^2$,

$$
\frac{d^2P}{dr^2} =-\frac{2}{R^2}P'(u)
+\frac{4r^2}{R^4}P''(u).
$$

Thus,

$$
\boxed{
\phi_{\mathrm I}''(r)=
-\frac{Ak^2}{2}\left[J_0(kr)-J_2(kr)\right]
-\frac{2}{R^2}P'(u)
+\frac{4r^2}{R^4}P''(u).
}
$$

For the explicit variational polynomial,

$$
P''(u)= \sum_{n=1}^{N_b}n(n+1)b_nu^{n-1}.
$$

These are the expressions implemented by `first_derivative` and
`second_derivative`.

---

## 4. Type-II confined hole orbital

In the Type-II model used here, the hole remains confined within the
dot. Its orbital can therefore use the same confined
Bessel-plus-variational construction as the Type-I orbital:

$$
\phi_{h,\mathrm{II}}(r)=
\begin{cases}
A_h J_0(k_h r)+
\displaystyle\sum_{n=1}^{N_b}b_{h,n}
\left[1-(r/R)^2\right]^{n+1},&r<R,\\
0,&r\ge R.
\end{cases}
$$

The hole's amplitude, wave number and variational coefficients may be
chosen independently of the electron's. In the infinite-well
ground-state construction,

$$
k_h=\frac{j_{0,1}}{R},
$$

with the effective mass entering the associated energy eigenvalue. The
radial shape is represented by the same Bessel form, while
species-dependent parameters allow the orbitals to differ.

The current Python selection logic sends Type-II holes through the
confined Type-I orbital functions. This is the implementation's intended
model distinction: the special outside-only orbital is used for Type-II
electrons, not Type-II holes.

---

## 5. Type-II electron orbital: outside-only construction

A Type-II electron is excluded from the interior of the dot in the
hard-wall model. Its orbital is zero for $r\le R$, and is
defined outside the dot. Introduce the non-negative outside coordinate

$$
s=r-R,\qquad r>R.
$$

The factor $s$ ensures that the orbital approaches zero linearly as the
boundary is approached from outside. An exponential factor gives the
required long-range decay.

### 5.1 Polynomial form

The polynomial trial form is

$$
\boxed{
\phi_{\mathrm{II,poly}}(r)=
\begin{cases}
0,&r\le R,\\
s e^{-ds}F(s),&r>R,
\end{cases}
}
$$

where

$$
F(s)=1+\sum_{n=1}^{N_a}a_ns^n, \qquad d>0.
$$

For the example parameters in the code,

$$
F(s)=1+0.2s+0.1s^2.
$$

The three factors have distinct purposes:

- $s$ enforces the zero at $r=R$.
- $e^{-ds}$ controls the asymptotic decay.
- $F(s)$ supplies variational flexibility.

If $F(0)=1$, then close to the boundary

$$
\phi_{\mathrm{II,poly}}(r) =s
e^{-ds}F(s)\sim s,
$$

so the orbital vanishes linearly. For $d>0$, the exponential controls
the large-$s$ behaviour, provided the polynomial does not grow quickly
enough to overcome the exponential.

### 5.2 First radial derivative: polynomial form

Since $ds/dr=1$, differentiate

$$
\phi(s)=s e^{-ds}F(s).
$$

Using the product rule,

$$
\begin{aligned}
\phi'(r)
&=e^{-ds}F(s)
+s(-d)e^{-ds}F(s)
+s e^{-ds}F'(s)\\
&=e^{-ds}\left[(1-ds)F(s)+sF'(s)\right].
\end{aligned}
$$

Therefore,

$$
\boxed{
\phi_{\mathrm{II,poly}}'(r)
=e^{-ds}\left[(1-ds)F+sF'\right].
}
$$

### 5.3 Second radial derivative: polynomial form

Differentiate the first derivative:

$$
\phi'(r)=e^{-ds}\left[(1-ds)F+sF'\right].
$$

Applying the product rule to the exponential and the bracket gives

$$
\boxed{
\phi_{\mathrm{II,poly}}''(r)
=e^{-ds}\left[
(d^2s-2d)F
+2(1-ds)F'
+sF''
\right].
}
$$

For $F(s)=1+\sum a_ns^n$,

$$
F'(s)=\sum_{n=1}^{N_a}na_ns^{n-1}, \qquad
F''(s)=\sum_{n=2}^{N_a}n(n-1)a_ns^{n-2}.
$$

These expressions correspond to `first_derivative_type_II_1` and
`second_derivative_type_II_1`.

---

## 6. Type-II electron orbital: Padé form

The alternative Type-II form replaces the polynomial factor with a
rational function (Padé approximant):

$$
\boxed{
\phi_{\mathrm{II,Pad\acute e}}(r)=
\begin{cases}
0,&r\le R,\\
s e^{-ds}\dfrac{N(s)}{D(s)},&r>R,
\end{cases}
}
$$

where

$$
N(s)=1+\sum_{i=1}^{N_a}a_i s^i, \qquad
D(s)=1+\sum_{j=1}^{N_b}b_j s^j.
$$

Define

$$
F(s)=\frac{N(s)}{D(s)}.
$$

Then the orbital and its derivatives have the same outer structure as
the polynomial case:

$$
\phi(s)=s e^{-ds}F(s),
$$

$$
\boxed{
\phi'(r)=e^{-ds}\left[(1-ds)F+sF'\right],
}
$$

$$
\boxed{
\phi''(r)=e^{-ds}\left[
(d^2s-2d)F+2(1-ds)F'+sF''
\right].
}
$$

The difference lies in how $F,F'$ and $F''$ are evaluated.

### 6.1 Derivatives of the rational function

Starting from

$$
F=\frac ND,
$$

the quotient rule gives

$$
\boxed{
F'=\frac{N'D-ND'}{D^2}.
}
$$

Differentiating $N=FD$ twice gives

$$
N''=F''D+2F'D'+FD'',
$$

so

$$
\boxed{
F''=\frac{N''-2F'D'-FD''}{D}.
}
$$

The implementation calculates the reciprocal denominator once,

$$
D^{-1}=\frac1D,
$$

then evaluates

$$
F=N D^{-1}, \qquad F'=(N'-FD')D^{-1},
$$

$$
F''=(N''-2F'D'-FD'')D^{-1}.
$$

This avoids repeatedly calculating powers of $D$ and reuses intermediate
quantities.

### 6.2 Boundary and asymptotic behaviour

At the boundary, $s=0$, and therefore the explicit factor $s$ makes the
orbital zero, provided $D(0)\ne0$. Here $N(0)=D(0)=1$, so
$F(0)=1$, and the zero is linear.

The denominator must not vanish in the physical region $s\ge0$,
otherwise the orbital has a pole. The code requires non-negative Padé
coefficients. With the constant denominator term equal to one,
non-negative coefficients ensure

$$
D(s)=1+\sum_j b_js^j\ge1
\qquad(s\ge0),
$$

so the denominator cannot vanish there. Non-negative numerator
coefficients also keep $N(s)$ positive for $s\ge0$, avoiding
additional zeros in the numerator.

The exponential factor with $d>0$ provides decay at large distance. The
polynomial and Padé forms are alternative variational ansätze; neither
should be described as superior without a controlled comparison using
consistently optimised calculations and comparable statistical
uncertainties.

---

## 7. From radial derivatives to the Cartesian gradient

CASINO requires spatial derivatives, not only derivatives with respect
to the radial coordinate. For a radial function $\phi(r)$,

$$
r=\sqrt{x^2+y^2}, \qquad
\frac{\partial r}{\partial x}=\frac{x}{r},
\qquad
\frac{\partial r}{\partial y}=\frac{y}{r}.
$$

By the chain rule,

$$
\frac{\partial\phi}{\partial x}
=\frac{d\phi}{dr}\frac{x}{r}, \qquad
\frac{\partial\phi}{\partial y}
=\frac{d\phi}{dr}\frac{y}{r}.
$$

Hence,

$$
\boxed{
\nabla\phi(r)
=\phi'(r)\left(\frac{x}{r},\frac{y}{r}\right)
=\frac{\phi'(r)}{r}(x,y),
\qquad r>0.
}
$$

The code calculates the common factor $\phi'(r)/r$ once and
multiplies it by $x$ and $y$. This is implemented in `gradient_type_I`,
`gradient_type_II_1` and `gradient_type_II_2`.

### 7.1 Behaviour at the origin

The expression above contains $1/r$, so it should not be evaluated
directly at $r=0$. For a smooth radially symmetric orbital, symmetry
requires the gradient at the centre to vanish:

$$
\boxed{\nabla\phi(0,0)=(0,0).}
$$

The Type-I gradient function handles this explicitly.

---

## 8. The two-dimensional radial Laplacian

The Cartesian Laplacian is

$$
\nabla^2\phi=
\frac{\partial^2\phi}{\partial x^2}
+\frac{\partial^2\phi}{\partial y^2}.
$$

For a radial function in two dimensions, the polar-coordinate expression
is

$$
\nabla^2\phi
=\frac{1}{r}\frac{d}{dr}
\left(r\frac{d\phi}{dr}\right).
$$

Expanding the derivative,

$$
\nabla^2\phi =\frac{1}{r}
\left(\phi'(r)+r\phi''(r)\right).
$$

Therefore,

$$
\boxed{
\nabla^2\phi(r)=\phi''(r)+\frac{\phi'(r)}{r},
\qquad r>0.
}
$$

This is the two-dimensional result. In three dimensions the radial
expression would instead contain $2\phi'(r)/r$; using the
three-dimensional expression here would be incorrect.

### 8.1 Behaviour at the origin

For a smooth radial function, expand around the origin:

$$
\phi(r)=\phi(0)+\frac12\phi''(0)r^2+O(r^4),
$$

where the linear term vanishes by radial symmetry. Thus,

$$
\phi'(r)=\phi''(0)r+O(r^3).
$$

Taking the limit,

$$
\lim_{r\to0}\left[\phi''(r)+\frac{\phi'(r)}r\right]=\phi''(0)+\phi''(0).
$$

Consequently,

$$
\boxed{
\nabla^2\phi(0)=2\phi''(0).
}
$$

This is why `laplacian_type_I` returns `2 * second_derivative(x, y)` at
the origin. The Type-II electron orbital is outside-only and does not
include the origin in its allowed region.

---

## 9. Boundary treatment and differentiability

The current implementation uses piecewise hard-wall orbitals:

- Type-I orbital: $\phi_{\mathrm I}=0$ for
    $r\ge R$.
- Type-II electron orbital: $\phi_{\mathrm{II}}=0$
    for $r\le R$.

The orbital itself is continuous at the boundary because both interior
and exterior expressions approach zero there. However, the one-sided
radial derivatives are generally non-zero and need not match the
derivative of the zero function on the excluded side. The piecewise
orbital is therefore not differentiable at $r=R$ in the ordinary
pointwise sense.

The code explicitly raises an error if a gradient, Laplacian or radial
derivative is requested exactly at $r=R$. This is a deliberate boundary
treatment, not a claim that the derivative is defined there.

The requirement is that the orbital be sufficiently regular within each
region where the potential is finite. One should not impose derivative
continuity across an ideal infinite potential barrier as though it were
a finite potential step.

---

## 10. Horner's method and efficient polynomial evaluation

The implementation uses Horner's method to evaluate polynomials. A
polynomial

$$
P(z)=c_0+c_1z+c_2z^2+\cdots+c_nz^n
$$

can be rewritten as

$$
P(z)=c_0+z\left(c_1+z\left(c_2+\cdots+zc_n\right)\right).
$$

This reduces the number of explicit powers and is efficient to evaluate.
It also avoids separately calculating $z^2,z^3,\ldots$.

The routine `polynomial_derivatives` evaluates the polynomial and its
first two derivatives together. For each coefficient, it updates the
running values in the order

$$
P''_{\mathrm{new}}=zP''_{\mathrm{old}}+2P'_{\mathrm{old}},
$$

$$
P'_{\mathrm{new}}=zP'_{\mathrm{old}}+P_{\mathrm{old}},
$$

$$
P_{\mathrm{new}}=zP_{\mathrm{old}}+c.
$$

The order matters: the derivative updates use the previous iteration's
values. This gives the value, first derivative and second derivative in
one pass.

The code also reuses quantities such as $1/R$, $1/R^2$, $1/D$, $F$ and
$F'$. These choices reduce repeated arithmetic in functions that may be
evaluated many times during a QMC calculation.

---

## 11. Finite-difference validation of the analytical derivatives

The code includes an independent numerical comparison between the
analytical gradient and Laplacian and central finite-difference
estimates.

For a small displacement $h$, the central-difference approximation to
the first derivative in the $x$ direction is

$$
\frac{\partial\phi}{\partial x} \approx
\frac{\phi(x+h,y)-\phi(x-h,y)}{2h},
$$

and similarly,

$$
\frac{\partial\phi}{\partial y} \approx
\frac{\phi(x,y+h)-\phi(x,y-h)}{2h}.
$$

The numerical gradient is therefore

$$
\boxed{
\nabla\phi_{\mathrm{FD}}\approx
\begin{pmatrix}
[\phi(x+h,y)-\phi(x-h,y)]/(2h)\\
[\phi(x,y+h)-\phi(x,y-h)]/(2h)
\end{pmatrix}.
}
$$

For the second derivatives,

$$
\frac{\partial^2\phi}{\partial x^2} \approx
\frac{\phi(x+h,y)-2\phi(x,y)+\phi(x-h,y)}{h^2},
$$

$$
\frac{\partial^2\phi}{\partial y^2} \approx
\frac{\phi(x,y+h)-2\phi(x,y)+\phi(x,y-h)}{h^2}.
$$

Adding them gives the two-dimensional finite-difference Laplacian:

$$
\boxed{
\nabla^2\phi_{\mathrm{FD}}\approx
\frac{\phi(x+h,y)-2\phi(x,y)+\phi(x-h,y)}{h^2}
+
\frac{\phi(x,y+h)-2\phi(x,y)+\phi(x,y-h)}{h^2}.
}
$$

The code compares these numerical estimates with the analytical
functions and reports absolute errors.

### 11.1 Why the test position must not cross the boundary

The finite-difference stencil evaluates the orbital at displaced
positions. If the central point is close to $r=R$, one or more displaced
points may lie on the other side of the piecewise boundary. The stencil
would then sample across a point where the derivative is undefined, so
it would not provide a valid local check of the analytical derivative.

The implementation therefore checks the radii of all four displaced
positions and rejects a test if any reaches or crosses the boundary. It
also rejects $h\le0$ and non-finite coordinates or step sizes.

### 11.2 Interpreting the errors

The absolute gradient error is calculated component by component:

$$
\epsilon_{\nabla,i}
=\left|(\nabla\phi_{\mathrm{FD}})_i
-(\nabla\phi_{\mathrm{analytic}})_i\right|,
$$

and the Laplacian error is

$$
\epsilon_{\nabla^2}
=\left|\nabla^2\phi_{\mathrm{FD}}
-\nabla^2\phi_{\mathrm{analytic}}\right|.
$$

A finite-difference comparison is a numerical check, not a proof. It
should be repeated at representative positions and with several step
sizes. If $h$ is too large, truncation error becomes important; if it is
too small, floating-point cancellation can dominate. The contemporary
record describes this test as an independent check of the derivative
implementation.

---

## 12. Summary of the implemented orbital families

| Carrier and geometry | Orbital used | Region where non-zero |
|---|---|---|
| Type-I electron | Bessel plus variational polynomial | $r<R$ |
| Type-I hole | Bessel plus variational polynomial | $r<R$ |
| Type-II hole | Confined Bessel plus variational polynomial | $r<R$ |
| Type-II electron, polynomial | $s e^{-ds}F(s)$ | $r>R$ |
| Type-II electron, Padé | $s e^{-ds}N(s)/D(s)$ | $r>R$ |

For all three orbital families, the code provides the orbital value,
Cartesian gradient and two-dimensional Laplacian. The radial derivatives
are intermediate quantities used to construct the spatial derivatives.

---

## 13. Implementation notes and points to verify

This document records the mathematical forms and differentiations
represented in `OrbitalTest3.py`. The following distinctions are
important when using it as project documentation:

1. **Example parameters are not optimised parameters.** The values
    currently assigned in the script are starting/test values.
2. **The two Type-II forms have not been shown to be equivalent or
    ranked.** A fair comparison requires consistent optimisation and
    comparable calculation settings and uncertainties.
3. **The non-negative Type-II coefficient checks have a specific
    purpose.** With $s\ge0$, they keep the polynomial numerator
    non-negative and the Padé denominator positive. This is what
    prevents extra numerator zeros and denominator poles for these
    forms.
4. **The orbitals are not the complete correlated many-particle
    wavefunction.** The Jastrow factor and the rest of the QMC
    wavefunction remain separate considerations.
5. **Finite-difference tests should be documented with their actual
    positions, step sizes and errors.** The existence of a test routine
    alone does not establish that every branch and parameter set has
    passed validation.
6. **Boundary derivatives are deliberately excluded.** The code raises
    an error at $r=R$, where the piecewise hard-wall orbital is not
    differentiable under the present construction.
7. **The current script uses shared demonstration parameters.** In a
    physical calculation, species-specific orbital parameters and the
    exact CASINO interface conventions must be handled consistently.

The derivations above explain the mathematical structure of the current
implementation. They do not claim that the trial orbitals have already
been fully optimised, that every numerical validation has passed, or
that the Type-II polynomial and Padé forms have been conclusively
compared.

---

## 14. Source and development record

This derivation is based on:

- The handwritten Type-I circular-well derivation and
    boundary-condition reasoning in the contemporary record (Week 2–4
    entries).
- The subsequent Type-I variational generalisation and the two Type-II
    electron ansätze (polynomial and Padé) recorded in Week 4.
- The requirements and feedback recorded in the contemporary record:
    radial symmetry, boundary behaviour, long-range decay, avoidance of
    extra nodes and poles, and the need for values, gradients and
    Laplacians.
- The implementation in `OrbitalTest3.py`, including the radial
    derivatives, Cartesian gradients, two-dimensional Laplacians, Horner
    routines and finite-difference test.

**Recommended repository location:** `docs/mathematical_derivations.md`
