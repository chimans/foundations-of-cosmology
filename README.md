# Foundations of Cosmology

An independent research project investigating seven fundamental open problems in cosmology through mathematical physics, theoretical analysis, numerical simulations, and observational data.

Each question has its own research record. We make no assumption that the seven problems share a cause. The full scientific text, assumptions, derivations, numerical results, limitations and references belong in this README. Supporting code and data should be linked from the relevant section.

| Research question | Progress |
|---|---|
| [01 · What drives accelerated expansion?](#01-dark-energy) | FLRW derivation and numerical transition verified in a flat matter and vacuum model |
| [02 · Is general relativity complete on cosmological scales?](#02-modified-gravity) | Open |
| [03 · What is dark matter?](#03-dark-matter) | Open |
| [04 · Did the Universe have a beginning?](#04-quantum-cosmology) | Open |
| [05 · Why is the cosmological constant so small?](#05-cosmological-constant-problem) | Open |
| [06 · Why was the early Universe in a state of low gravitational entropy?](#06-arrow-of-time) | Open |
| [07 · Are space and time fundamental?](#07-emergent-spacetime) | Open |

## 01 Dark energy

**What is the physical origin of the accelerated expansion of the Universe?**

The first task is to distinguish three claims. Supernova surveys measure light curves and redshifts. A cosmological model relates those measurements to an expansion history. A theory of gravity then relates that history to physical sources. Evidence for acceleration alone does not identify its cause.

### 1.1 Geometry and the scale factor

On sufficiently large scales we assume statistical homogeneity (no preferred location) and isotropy (no preferred direction). The corresponding Friedmann–Lemaître–Robertson–Walker metric in cosmic time is

$$
ds^2=-c^2dt^2+a^2(t)\left[
\frac{dr^2}{1-kr^2}+r^2(d\theta^2+\sin^2\theta\,d\phi^2)
\right].
$$

Here $ds^2$ is the spacetime interval, $c$ the speed of light, $t$ cosmic time, $r$ the comoving radial coordinate, and $\theta,\phi$ angular coordinates. We choose a dimensionless scale factor with $a(t_0)=1$ today. In this convention $r$ has units of length and the spatial curvature parameter $k$ has units of inverse length squared.

For a comoving source at fixed radial coordinate $r$, the proper radial distance on a constant-time slice is

$$
D(t)=a(t)\chi,\qquad
\chi=\int_0^r\frac{dr'}{\sqrt{1-kr'^2}}.
$$

For example, consider two comoving galaxies separated today by 100 million light-years. Ignore peculiar motions and local binding.

| Scale factor | Proper separation in millions of light-years |
|---:|---:|
| 0.10 | 10 |
| 0.25 | 25 |
| 0.50 | 50 |
| 1.00 | 100 |
| 2.00 | 200 |

Dots denote derivatives with respect to cosmic time. Since $\chi$ is constant,

$$
\dot D=\dot a\chi=HD,\qquad
\ddot D=\ddot a\chi,\qquad H(t)=\frac{\dot a}{a}.
$$

Expansion means $\dot a>0$. During expansion, $\ddot a<0$ means deceleration, $\ddot a=0$ means instantaneous coasting and $\ddot a>0$ means acceleration. The present question is why $\ddot a(t_0)>0$.

Differentiating $H$ gives $\ddot a/a=\dot H+H^2$. The expansion can therefore accelerate even while $H$ decreases. A useful dimensionless diagnostic is

$$
q=-\frac{a\ddot a}{\dot a^2}=-1-\frac{\dot H}{H^2}.
$$

### 1.2 What the supernovae tell us

Cosmological redshift compares observed and emitted wavelengths. Neglecting peculiar velocities and local gravitational shifts,

$$
z=\frac{\lambda_{\rm obs}-\lambda_{\rm em}}{\lambda_{\rm em}},
\qquad 1+z=\frac{a(t_0)}{a(t_e)},\qquad a(t_e)=\frac{1}{1+z}.
$$

| Redshift | Scale factor at emission |
|---:|---:|
| 0 | 1 |
| 1 | 1/2 |
| 2 | 1/3 |
| 3 | 1/4 |
| 9 | 1/10 |

Redshift alone gives a ratio of scale factors. To infer how the expansion changed, we also need distance information. Type Ia supernova light curves allow us to standardize their luminosities. For luminosity $L$ and observed bolometric flux $F$, the luminosity distance is defined by

$$
F=\frac{L}{4\pi D_L^2}.
$$

In a spatially flat FLRW universe with transparent propagation, a radial light ray obeys $c\,dt=\pm a\,d\chi$. Using $dz/dt=-(1+z)H(z)$ gives

$$
D_L(z)=(1+z)c\int_0^z\frac{dz'}{H(z')}.
$$

For small redshift, $H'(0)=H_0(1+q_0)$, where the prime denotes a redshift derivative. Expanding the integrand and multiplying by $1+z$ yields

$$
D_L(z)=\frac{c}{H_0}\left[z+\frac{1-q_0}{2}z^2+O(z^3)\right].
$$

At fixed $H_0$, a more negative $q_0$ increases the quadratic term. This explains why distances can reveal acceleration. The truncated series is useful near zero redshift. Distant supernovae require the full distance relation.

In 1998, Riess and colleagues analyzed 16 distant and 34 nearby Type Ia supernovae. The distant sample gave distances averaging about 10–15% above the predictions of their low-density comparison model with $\Omega_{m0}=0.2$ and $\Lambda=0$. The percentage depends on the reference model. It is not a percentage measurement of acceleration.

**Primary source 001** — Riess et al. (1998), [Observational Evidence from Supernovae for an Accelerating Universe and a Cosmological Constant](https://arxiv.org/abs/astro-ph/9805201) · [PDF](https://arxiv.org/pdf/astro-ph/9805201). The observational result is reported from the paper. We have not independently fitted its data.

### 1.3 From gravity to acceleration

With metric signature $(-,+,+,+)$, Einstein's equations are

$$
R_{\mu\nu}-\frac12 Rg_{\mu\nu}+\Lambda g_{\mu\nu}
=\frac{8\pi G}{c^4}T_{\mu\nu}.
$$

Here $R_{\mu\nu}$ and $R$ are the Ricci tensor and scalar, $g_{\mu\nu}$ the metric, $G$ Newton's constant and $T_{\mu\nu}$ the stress-energy tensor. For a perfect fluid, $\rho$ denotes mass-equivalent density, $\rho c^2$ energy density and $p$ isotropic pressure. We keep the cosmological constant $\Lambda$ separate from the fluid.

For FLRW geometry the first Friedmann equation and local energy conservation give

$$
H^2=\frac{8\pi G}{3}\rho-\frac{kc^2}{a^2}+\frac{\Lambda c^2}{3},
\qquad
\dot\rho=-3H\left(\rho+\frac{p}{c^2}\right).
$$

For constant $G$ and $\Lambda$, differentiate the first equation and substitute the conservation law.

$$
2H\dot H=\frac{8\pi G}{3}\dot\rho+\frac{2kc^2H}{a^2}
=-8\pi GH\left(\rho+\frac{p}{c^2}\right)+\frac{2kc^2H}{a^2}.
$$

On an expanding interval $H>0$, divide by $2H$ and add $H^2$. The curvature terms cancel, giving the acceleration equation

$$
\boxed{\frac{\ddot a}{a}
=-\frac{4\pi G}{3}\left(\rho+\frac{3p}{c^2}\right)
+\frac{\Lambda c^2}{3}}.
$$

### 1.4 How negative must the pressure be?

Set the explicit $\Lambda$ term to zero. Since $a>0$ and $G>0$,

$$
\ddot a>0
\iff \rho+\frac{3p}{c^2}<0
\iff p<-\frac{\rho c^2}{3}.
$$

For positive total density define $w_{\rm eff}=p/(\rho c^2)$. The condition becomes

$$
\boxed{w_{\rm eff}<-\frac13}.
$$

For multiple fluids, $w_{\rm eff}=\sum_i w_i\rho_i/\sum_i\rho_i$. A component with sufficiently negative pressure must also be abundant enough to overcome the decelerating contributions.

| Positive-density component | Equation of state | Contribution to acceleration |
|---|---|---|
| Nonrelativistic ordinary matter | $w\simeq0$ | Negative |
| Cold dark matter | $w\simeq0$ | Negative |
| Radiation | $w=1/3$ | Negative |
| Vacuum energy | $w=-1$ | Positive |
| Quintessence in its accelerating regime | $-1<w<-1/3$ | Positive |
| Hypothetical phantom component | $w<-1$ | Positive |

A positive cosmological constant can equivalently be represented by $\rho_\Lambda=\Lambda c^2/(8\pi G)$ and $p_\Lambda=-\rho_\Lambda c^2$. Use either this fluid or the explicit $\Lambda$ term to avoid counting the same contribution twice.

### 1.5 Worked calculation · When did acceleration begin?

Assume a flat universe with separately conserved pressureless matter and a positive cosmological constant. Neglect radiation for this late-time example. Conservation gives

$$
\frac{d\rho_m}{\rho_m}=-3\frac{da}{a}
\quad\Longrightarrow\quad \rho_m(a)=\rho_{m0}a^{-3}.
$$

Define $H_0=H(t_0)$, $\Omega_{m0}=8\pi G\rho_{m0}/(3H_0^2)$ and $\Omega_{\Lambda0}=\Lambda c^2/(3H_0^2)$. Flatness gives $\Omega_{m0}+\Omega_{\Lambda0}=1$. Then

$$
H^2(a)=H_0^2\left(\Omega_{m0}a^{-3}+\Omega_{\Lambda0}\right),
$$

$$
\frac{\ddot a}{a}=H_0^2\left(-\frac12\Omega_{m0}a^{-3}+\Omega_{\Lambda0}\right).
$$

At the transition $\ddot a=0$, so

$$
\frac12\Omega_{m0}a_{\rm tr}^{-3}=\Omega_{\Lambda0}
\quad\Longrightarrow\quad
a_{\rm tr}^3=\frac{\Omega_{m0}}{2\Omega_{\Lambda0}}.
$$

With illustrative inputs $\Omega_{m0}=0.3$ and $\Omega_{\Lambda0}=0.7$,

$$
a_{\rm tr}=\left(\frac{0.3}{1.4}\right)^{1/3}\approx0.5984,
\qquad
\boxed{z_{\rm tr}=a_{\rm tr}^{-1}-1\approx0.671}.
$$

As a sign check, $q_0=0.3/2-0.7=-0.55$, whereas in the matter-dominated limit $q\to1/2$. Acceleration starts when $\rho_m=2\rho_\Lambda$, before the two densities become equal. The factor of two comes from the pressure contribution of vacuum energy.

**Interpretation.** This is a conditional prediction of the selected model. The input values were chosen for illustration. We have neither estimated them from data nor established the physical origin of acceleration.

### 1.6 Deriving both Friedmann equations from the metric

Why does pressure enter the acceleration equation with a factor of three? We can trace it to the three spatial directions by computing the curvature and taking the trace of the field equations.

#### Coordinates and inverse metric

Use $x^\mu=(t,r,\theta,\phi)$, so index zero refers to $t$, not $ct$. Greek indices run from 0 to 3 and Latin spatial indices from 1 to 3. Repeated upper and lower indices are summed. Put $F=1-kr^2$ and let $\gamma_{ij}$ denote the time-independent spatial metric before multiplication by $a^2$.

$$
g_{\mu\nu}=\operatorname{diag}\left(-c^2,\frac{a^2}{F},a^2r^2,a^2r^2\sin^2\theta\right),
$$

$$
g^{\mu\nu}=\operatorname{diag}\left(-\frac1{c^2},\frac{F}{a^2},\frac1{a^2r^2},\frac1{a^2r^2\sin^2\theta}\right).
$$

The diagonal entries are reciprocal, so $g^{\mu\alpha}g_{\alpha\nu}=\delta^\mu_\nu$. In particular $g_{ij}=a^2\gamma_{ij}$ and $\partial_0g_{ij}=2Hg_{ij}$.

#### Levi-Civita connection

The torsion-free metric connection has coefficients

$$
\Gamma^\lambda_{\mu\nu}=\frac12 g^{\lambda\sigma}
(\partial_\mu g_{\sigma\nu}+\partial_\nu g_{\sigma\mu}-\partial_\sigma g_{\mu\nu}).
$$

Because $g_{00}$ is constant and $g_{0i}=0$, the nonzero families involving time are

$$
\Gamma^0_{ij}=-\frac12g^{00}\partial_0g_{ij}
=\frac{H}{c^2}g_{ij},\qquad
\Gamma^i_{0j}=\frac12g^{i\ell}\partial_0g_{\ell j}=H\delta^i_j.
$$

In purely spatial components the factors of $a^2$ cancel. For example, $\Gamma^r_{\theta\theta}=-g^{rr}\partial_r g_{\theta\theta}/2=-rF$. The full spatial list, up to exchange of the two lower indices, is

$$
\begin{aligned}
\Gamma^r_{rr}&=kr/F,&\Gamma^r_{\theta\theta}&=-rF,\\
\Gamma^r_{\phi\phi}&=-rF\sin^2\theta,&\Gamma^\theta_{r\theta}&=1/r,\\
\Gamma^\phi_{r\phi}&=1/r,&\Gamma^\theta_{\phi\phi}&=-\sin\theta\cos\theta,\\
\Gamma^\phi_{\theta\phi}&=\cot\theta.
\end{aligned}
$$

#### Riemann curvature and contraction

Fix the sign convention explicitly.

$$
R^\rho{}_{\sigma\mu\nu}=
\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}
+\Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma}
-\Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma}.
$$

Write $A=\ddot a/a=\dot H+H^2$ and $B=H^2+kc^2/a^2$. Both have dimensions of inverse time squared. The time-space terms follow from

$$
R^i{}_{0j0}=-\partial_0(H\delta^i_j)-H^2\delta^i_j=-A\delta^i_j,
$$

$$
R^0{}_{i0j}=\partial_0(Hg_{ij}/c^2)-H^2g_{ij}/c^2
=\frac{A}{c^2}g_{ij}.
$$

For the spatial curvature of $\gamma$, one representative component is

$$
{}^{(3)}R^r{}_{\theta r\theta}
=\partial_r(-rF)+(kr/F)(-rF)-(-rF)/r
=kr^2.
$$

Spatial isotropy gives the same sectional curvature in every plane and homogeneity makes it constant. Thus the spatial connection contributes $k(\delta^i_m\gamma_{jn}-\delta^i_n\gamma_{jm})$. The products with intermediate index zero add $H^2(\delta^i_m g_{jn}-\delta^i_n g_{jm})/c^2$. Together,

$$
R^i{}_{jmn}=\frac{B}{c^2}(\delta^i_m g_{jn}-\delta^i_n g_{jm}).
$$

Components with exactly one time index vanish because $H$ has no spatial gradient and the spatial connection preserves the spatial metric. Contract the first and third indices, $R_{\mu\nu}=R^\lambda{}_{\mu\lambda\nu}$.

$$
R_{00}=-A\delta^i_i=-3A,\qquad R_{0i}=0,
$$

$$
R_{ij}=R^0{}_{i0j}+R^m{}_{imj}
=\frac{A+(3-1)B}{c^2}g_{ij}.
$$

The scalar curvature is

$$
R=g^{00}R_{00}+g^{ij}R_{ij}
=\frac{3A+3(A+2B)}{c^2}=\frac{6(A+B)}{c^2}.
$$

#### Einstein tensor and matter source

Subtracting half the metric times the trace gives

$$
G_{00}=-3A+3(A+B)=3B,\qquad G_{0i}=0,
$$

$$
G_{ij}=\frac{A+2B-3(A+B)}{c^2}g_{ij}
=-\frac{2A+B}{c^2}g_{ij}.
$$

For a comoving perfect fluid, $u^\mu=(1,0,0,0)$ and $u^\mu u_\mu=-c^2$. Hence

$$
T_{\mu\nu}=(\rho+p/c^2)u_\mu u_\nu+p g_{\mu\nu},
\qquad T_{00}=\rho c^4,\quad T_{0i}=0,\quad T_{ij}=p g_{ij}.
$$

The temporal Einstein equation gives $3B-\Lambda c^2=8\pi G\rho$. Substituting for $B$ yields the first Friedmann equation.

$$
\boxed{H^2=\frac{8\pi G}{3}\rho-\frac{kc^2}{a^2}+\frac{\Lambda c^2}{3}}
$$

Equating coefficients of $g_{ij}$ in the spatial equation gives

$$
2A+B=\Lambda c^2-\frac{8\pi Gp}{c^2}.
$$

Eliminate $B$ with the temporal equation.

$$
2A=\Lambda c^2-\frac{8\pi Gp}{c^2}
-\frac{8\pi G\rho+\Lambda c^2}{3},
$$

$$
\boxed{\frac{\ddot a}{a}=-\frac{4\pi G}{3}
\left(\rho+\frac{3p}{c^2}\right)+\frac{\Lambda c^2}{3}}
$$

This independently recovers Section 1.3 without dividing by $H$, so the derivation also applies at a regular instant with $H=0$.

#### Why three pressures?

In the fluid rest frame the mixed tensor is $T^\mu{}_\nu=\operatorname{diag}(-\rho c^2,p,p,p)$. Its trace is $T=-\rho c^2+3p$. In the trace-reversed field equation the temporal source is therefore

$$
T_{00}-\frac12g_{00}T
=\frac{c^4}{2}\left(\rho+\frac{3p}{c^2}\right).
$$

Each spatial direction contributes one pressure term. This explains the coefficient in the acceleration equation. It leaves open the physical origin of the observed acceleration.

**Checks.** With $a$ constant and $k=0$, all curvature components vanish even though some spherical-coordinate connection coefficients remain nonzero. For $k=0$ and $a\propto e^{Ht}$ with constant $H$, $A=B=H^2$ and $R=12H^2/c^2$. A symbolic check with SymPy independently evaluated the connection from the diagonal metric and verified all 16 Ricci components for symbolic $a(t)$, $k$ and $c$.

**Further reading** — David Tong, [General Relativity, Chapter 4, The Einstein Equations](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html). Compare time coordinates and curvature conventions before comparing components.

### 1.7 Numerical experiment 01 · The onset of acceleration

**Question.** Does integrating the acceleration equation recover the transition in Section 1.5 and satisfy the first Friedmann equation throughout the integration?

Use the same flat matter and vacuum model, with $\Omega_{m0}=0.3$, $\Omega_{\Lambda0}=0.7$ and an illustrative $H_0=70$ km/s/Mpc. The last choice sets the conversion to years. The transition redshift at fixed density fractions is independent of this conversion.

Define $\tau=H_0(t-t_0)$ and $v=da/d\tau$. Section 1.5 gives

$$
\frac{da}{d\tau}=v,\qquad
\frac{dv}{d\tau}=\Omega_{\Lambda0}a-\frac{\Omega_{m0}}{2a^2},
\qquad (a(0),v(0))=(1,1).
$$

The initial velocity follows from $H(t_0)=H_0$. We integrate backward from today over 11 Gyr with DOP853. The solver detects the zero of $q=-a(dv/d\tau)/v^2$. The code verifies positive $q$ immediately before the transition in cosmic time and negative $q$ immediately after it.

![Expansion history, Hubble rate and acceleration versus time relative to today](expansion.png)

The dashed line marks the transition. In the shaded interval the scale factor curves upward while the Hubble parameter still falls. The bottom panel shows $\ddot a/H_0^2$, not $\ddot a/(aH_0^2)$. These quantities have the same zero for positive $a$.

#### Independent check of elapsed time

The event equation already fixes the transition scale factor. Agreement in redshift alone would be a weak test of the integration. Instead, use the first Friedmann equation on the expanding branch to compute elapsed time. With $u=\sqrt{\Omega_{\Lambda0}/\Omega_{m0}}\,a^{3/2}$,

$$
H_0\,dt=\frac{\sqrt a\,da}{\sqrt{\Omega_{m0}+\Omega_{\Lambda0}a^3}}
=\frac{2}{3\sqrt{\Omega_{\Lambda0}}}\frac{du}{\sqrt{1+u^2}}.
$$

Choose the integration constant so that the model time vanishes at $a=0$. Only differences of this time enter our comparison.

$$
t(a)=\frac{2}{3H_0\sqrt{\Omega_{\Lambda0}}}
\operatorname{arsinh}\left(\sqrt{\frac{\Omega_{\Lambda0}}{\Omega_{m0}}}a^{3/2}\right).
$$

The analytic lookback time is $t(1)-t(a_{\rm tr})$. Inverting the same expression yields the reference trajectory used at 1,101 evenly spaced times.

| Quantity | Result |
|---|---:|
| Transition scale factor | 0.59840848 |
| Transition redshift | 0.67109931 |
| Lookback time, numerical and analytic to six decimals | 6.137892 Gyr |
| Present deceleration parameter | −0.55 |

The relative constraint residual is the absolute value of $(v/a)^2/(\Omega_{m0}a^{-3}+\Omega_{\Lambda0})-1$. The following diagnostics compare relative solver tolerances of $10^{-6}$ and $10^{-12}$, each with absolute tolerance one hundredth as large.

~~~
a_transition = 0.598408480589
z_transition = 0.671099311655
absolute z error = 0.000e+00
lookback (Gyr), numerical = 6.137892269298
lookback (Gyr), analytic = 6.137892269295
absolute time error (Gyr), coarse = 3.546e-08
absolute time error (Gyr), fine = 3.682e-12
maximum absolute scale factor error = 7.477e-13
maximum relative Friedmann residual = 2.951e-12
q today = -0.550
~~~

The time error decreased as the tolerance tightened. The reported zero redshift difference reflects floating-point rounding. These errors measure numerical consistency within one model. They do not measure observational uncertainty or establish the physical origin of acceleration.

#### Reproduce the calculation

Run with Python 3.12 from the repository root in a virtual environment.

~~~bash
python -m pip install -r requirements.txt
python acceleration.py
~~~

[Source](acceleration.py) · [Dependencies](requirements.txt) · [Sampled history](history.csv) · [Checks](checks.txt) · [Figure](expansion.png)

### 1.8 Research record and next calculation

Three explanations remain under consideration for this question. A constant vacuum term predicts $w=-1$. A dynamical component can have a time-dependent equation of state $w(z)$. A modified gravitational field equation can change the relation between expansion and stress-energy. Matching the background expansion alone may leave these explanations indistinguishable.

**Next calculation:** compare luminosity distances in accelerating and decelerating models at fixed redshift before fitting any supernova data.

Subsequent work will examine the supernova likelihood and systematic uncertainties, and compare model predictions with observations. Record datasets, versions, assumptions, code, tests, uncertainties and negative results alongside each calculation.

## 02 Modified gravity

**Is general relativity complete on cosmological scales?**

First test to develop: given a measured expansion history and explicit assumptions about matter, calculate the predicted growth of structure and gravitational lensing in general relativity. Identify which discrepancies could also arise from uncertainties in the matter model or the measurements.

## 03 Dark matter

**What is the physical nature of dark matter?**

Separate evidence for gravitating mass from evidence for the identity of its constituents. Evaluate particle candidates and primordial black holes independently, allowing each candidate to account for a fraction of the inferred abundance.

## 04 Quantum cosmology

**Did the Universe have a beginning, or did another physical phase precede the hot Big Bang?**

Distinguish a limit of a classical spacetime description from a physical beginning. For each proposed earlier phase, specify the dynamics, boundary conditions and observable predictions that could distinguish it from alternatives.

## 05 Cosmological constant problem

**Why is the effective cosmological constant so small compared with theoretical estimates of vacuum contributions?**

Track the measured effective term, the gravitational parameter and quantum contributions separately. State the units, regularization prescription and assumptions behind each estimate. Examine why a small effective value would persist under quantum corrections.

## 06 Arrow of time

**Why did the early Universe have such low gravitational entropy?**

Begin by defining what counts as gravitational entropy in each model. Examine how near-equilibrium radiation can coexist with a remarkably smooth matter distribution and what assumptions connect that state to the thermodynamic arrow of time.

## 07 Emergent spacetime

**Are space and time fundamental, or do they emerge from a deeper physical structure?**

For each proposal, identify its fundamental degrees of freedom and the limit in which a continuous spacetime, causal relations and gravitational dynamics should appear. Record which properties follow from the model and which must be assumed.
