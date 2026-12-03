# Dimensional analysis and the Buckingham $\Pi$ theorem

ME 106 fluid mechanics notes, worked problems, and Python plots.

## Dimensions and dimensional homogeneity

A dimension identifies the physical type of a quantity. A radius has dimension $L$ and can be measured in meters, centimeters, or feet. Mechanical quantities can usually be expressed in terms of mass $M$, length $L$, and time $T$. For example, pressure has dimensions $ML^{-1}T^{-2}$.

An equation is dimensionally homogeneous when terms added together have matching dimensions and the two sides have the same dimensions. In $F=ma$, both sides have dimensions $MLT^{-2}$.

## Buckingham $\Pi$ theorem

A dimensionally homogeneous relation among $k$ variables can be written using $k-r$ independent dimensionless products, where $r$ is the rank of the dimensional exponent matrix.

1. List the variables, including the output, and write each variable's dimensions.
2. Find $r$ and choose $r$ dimensionally independent repeating variables that span the dimensions of the problem. Leave the output outside this set when the inputs span the required dimensions.
3. Multiply each remaining variable by powers of the repeating variables. Set the net exponent of each base dimension to zero.
4. Write the dimensionless output as a function of the dimensionless inputs.

With two groups, the usual form is $\Pi_1=f(\Pi_2)$. With one group and a single-valued output, the group is constant within the assumed model. Theory or measurements are needed to obtain that constant or the function $f$.

## Lecture and discussion examples

### Poiseuille flow in a circular pipe

Let $G=\Delta p/\ell$ be the positive pressure drop per unit pipe length, $\mu$ the dynamic viscosity, $R$ the pipe radius, and $Q$ the volumetric flow rate. For steady, fully developed laminar flow of a Newtonian fluid, use $\mu,R,Q$ as the repeating variables. In the force–length–time basis,

$$
[G\mu^aR^bQ^c]=F^{1+a}L^{-3-2a+b+3c}T^{a-c}.
$$

The exponents vanish at $a=-1$, $b=4$, and $c=-1$. Therefore,

$$
\frac{GR^4}{\mu Q}=C,
\qquad
G=C\frac{\mu Q}{R^4}.
$$

The Poiseuille solution gives $C=8/\pi$. At fixed $Q$ and $\mu$, halving the radius increases the pressure gradient by a factor of 16.

If density $\rho$ also affects the flow, use the mean velocity $\bar V=Q/(\pi R^2)$ to write

$$
\frac{GR^2}{\mu\bar V}=f\!\left(\frac{\rho\bar V R}{\mu}\right).
$$

The input is a radius-based Reynolds number. On a plot of the scaled pressure gradient versus this Reynolds number, the fully developed laminar result is a plateau at 8 with this normalization.

### Bladder emptying

Model the bladder as a pressurized reservoir draining through a vertical tube. The idealization uses $L$ as both the tube length and vertical drop, $d$ as the tube diameter, and $u$ as the mean outlet speed. The bladder gauge pressure $P$ and gravity drive the flow. The modeled balance is

$$
P+\rho gL
=\frac{1}{2}\rho u^2+\frac{32\mu uL}{d^2}+\frac{4\sigma}{d}.
$$

The right-hand terms are the outlet kinetic energy per volume, Poiseuille viscous pressure loss, and the modeled surface-tension pressure jump. Dividing by $\rho gL$ gives

$$
\frac{P}{\rho gL}+1
=\frac{u^2}{2gL}
+\frac{32\mu u}{\rho gd^2}
+\frac{4\sigma}{\rho gLd}.
$$

With $\mathrm{Re}_d=\rho ud/\mu$ and $\gamma=d/L$, the kinetic and viscous terms combine as $\tfrac12\rho u^2[1+64/(\mathrm{Re}_d\gamma)]$. The factor 64 comes from dividing 32 by $1/2$. Since $\mathrm{Re}_d$ includes $u$, the dimensional balance is simpler to solve directly as a quadratic in $u$.

For an approximately constant outlet speed, $dV/dt=-u\pi d^2/4$, so the time to drain initial volume $V_0$ is

$$
t_{\mathrm{empty}}=\frac{4V_0}{\pi d^2u}.
$$

Under the gravity-dominated scaling $u\propto\sqrt{L}$, the **typed discussion handout** uses $V_0\propto M^{0.97}$, $d\propto M^{0.38}$, and $L\propto M^{0.41}$, where $M$ is body mass. This gives

$$
t_{\mathrm{empty}}\propto M^{0.97-2(0.38)-0.41/2}=M^{0.005}.
$$

The model predicts that a 100-fold increase in body mass raises emptying time by about 2.3%. The estimated increase in discharge rate nearly offsets the increase in initial volume.

### Simple pendulum

An ideal pendulum released from rest has period $T_p$, length $\ell$, gravitational acceleration $g$, and initial angle $\theta_0$. The dimensional rank is two. The angle in radians supplies one group by itself.

$$
\Pi_1=T_p\sqrt{g/\ell},\qquad
\Pi_2=\theta_0,\qquad
T_p=\sqrt{\ell/g}\,f(\theta_0).
$$

For small angles, the linearized equation of motion gives $f(\theta_0)\to2\pi$.

### Schwarzschild radius and Planck length

For a nonrotating, uncharged black hole, the variables $r_s,G,M,c$ yield the dimensionless group $r_sc^2/(GM)$. General relativity gives the coefficient 2, so $r_s=2GM/c^2$, or about 2.95 km per solar mass.

Combining the reduced Planck constant $\hbar$, gravitational constant $G$, and speed of light $c$ into a length gives $\ell_P=\sqrt{\hbar G/c^3}\approx1.62\times10^{-35}\,\mathrm m$. The [discussion notebook](ME106_Dimensional_Analysis_Plots.ipynb) plots the Schwarzschild radius, a hypothetical sensitivity of Planck length to $\hbar$, and bladder emptying time.

![3examples.png](3examples.png)


## Worked problem — Liquid drop breakup

The drag force $F_d$ depends on liquid density $\rho$, drop speed $V$, drop diameter $D$, and surface tension $\sigma$. Surface tension is force per unit length, so $[\sigma]=MT^{-2}$. With $V,D,\rho$ as repeating variables, the two dimensionless groups are

$$
\Pi_1=\frac{F_d}{\rho V^2 D^2},\qquad
\Pi_2=\frac{\sigma}{\rho V^2D}=\frac{1}{\mathrm{We}},
\qquad
\Pi_1=f(\Pi_2).
$$

If $F_{d,1}=0.01\,\mathrm N$ at $3\,\mathrm{m/s}$, doubling the speed while holding $D,\rho,\sigma$ fixed multiplies the force scale by four and divides $\Pi_2$ by four. Thus

$$
F_{d,2}=0.040\,\mathrm N\,
\frac{f(\Pi_{2,1}/4)}{f(\Pi_{2,1})}.
$$

The value is $0.040\,\mathrm N$ if the dimensionless force coefficient is unchanged. One measurement fixes only one point on $f$.

## Problem set

### 1. Pump pressure rise

The output $\Delta p$ depends on fluid density $\rho$, volumetric flow rate $Q$, impeller diameter $D$, and angular speed $\omega$. With $\rho,D,\omega$ as repeating variables, $\omega D$ is a speed scale. Consequently,

$$
\boxed{\frac{\Delta p}{\rho\omega^2D^2}
=f\!\left(\frac{Q}{\omega D^3}\right)}.
$$

The pressure scale is density times speed squared. The flow-rate scale is speed times area.

### 2. Wave energy converter

Power $P$ depends on wavelength $\lambda$, wave amplitude $A$, gravity $g$, density $\rho$, wave period $\tau$, and foil diameter $D$ and length $L$. With $\rho,g,A$ as repeating variables, $[P\rho^a g^b A^c]=M^{1+a}L^{2-3a+b+c}T^{-3-2b}$. Solving gives $a=-1$, $b=-3/2$, and $c=-7/2$. The five groups give

$$
\boxed{
\frac{P}{\rho g^{3/2}A^{7/2}}
=f\!\left(\frac{\lambda}{A},\ \tau\sqrt{\frac{g}{A}},\ \frac{D}{A},\ \frac{L}{A}\right)
}.
$$

Matching all four inputs for a 1:10 model in the same water and gravity gives

$$
\tau_m=\tau_p\sqrt{A_m/A_p}=9/\sqrt{10}=2.85\,\mathrm s,
\qquad
P_p=P_m(A_p/A_m)^{7/2}=(1\,\mathrm W)\,10^{7/2}=3.16\,\mathrm{kW}.
$$

![Wave period and power versus length scale](wave_energy_scale_up.png)

### 3. Turbulent velocity near a wall

The mean velocity $\bar u$ depends on wall shear stress $\tau_w$, distance $y$, density $\rho$, and dynamic viscosity $\mu$. Choose $\tau_w,\rho,\mu$ as repeating variables. The friction velocity $u_{\ast}=\sqrt{\tau_w/\rho}$ and kinematic viscosity $\nu=\mu/\rho$ provide velocity and length scales $u_{\ast}$ and $\nu/u_{\ast}$. Therefore,

$$
\boxed{u^{+} = \frac{\bar{u}}{u_{\ast}} = f(y^{+}), \qquad y^{+} = \frac{y u_{\ast}}{\nu}}
$$

The plot uses two illustrative smooth-wall approximations, $u^+=y^+$ in the viscous sublayer and $u^+=\ln(y^+)/0.41+5.2$ in the log-law region. The shaded buffer layer is the transition between the plotted approximations.

#### Reading the plot

The orange line is the logarithmic law $u^+=\ln(y^+)/\kappa+B$, with $\kappa=0.41$ and $B=5.2$ in the Python script. It appears straight because the horizontal axis is logarithmic. Each tenfold increase in $y^+$ raises $u^+$ by $\ln(10)/\kappa\approx5.62$. On the same axes, the blue viscous-sublayer law $u^+=y^+$ appears curved.

The shaded band marks the approximate buffer layer, $5<y^+<30$. The plot shows the two limiting laws on either side. The continuous model below gives a velocity profile through the shaded region.
![Dimensionless near-wall velocity profile](turbulent_wall_velocity.png)

#### Deriving the viscous and logarithmic laws

Approximate the total shear in the near-wall region by the wall shear stress $\tau_w$. For a mean velocity that increases away from the wall, Prandtl's mixing-length model gives

$$
\tau_w\approx
\underbrace{\mu\frac{d\bar u}{dy}}_{\text{viscous shear}}
+
\underbrace{\rho\ell_m^2\left(\frac{d\bar u}{dy}\right)^2}_{\text{modeled turbulent shear}},
$$

where $\ell_m$ is the mixing length for turbulent momentum transport. Define $S^+=du^+/dy^+$ and $\ell_m^+=\ell_m u_*/\nu$. Because $d\bar u/dy=(u_*^2/\nu)S^+$ and $\tau_w=\rho u_*^2$, dividing the balance by $\tau_w$ gives

$$
1\approx S^++(\ell_m^+S^+)^2.
$$

- **Viscous sublayer.** The turbulent contribution is small, so $S^+\approx1$. Integrating with the no-slip condition $u^+(0)=0$ gives $u^+\approx y^+$.
- **Log layer.** The turbulent contribution dominates, and the mixing length scales with wall distance as $\ell_m^+\approx\kappa y^+$. Taking the positive root gives $S^+\approx1/(\kappa y^+)$. Integration gives $u^+\approx\ln(y^+)/\kappa+B$. The integration constant $B$ is set by fitting the profile or matching it to a near-wall model.

#### Deriving a continuous buffer-layer profile

Retain both shear contributions and use the van Driest damped mixing length:

$$
\ell_m^+(y^+)=\kappa y^+\left(1-e^{-y^+/A^+}\right),
\qquad A^+\approx26.
$$

The exponential damping suppresses turbulent mixing near the wall. Farther out, the damping factor approaches one. With the constant-shear approximation, the balance becomes a quadratic in $S^+$:

$$
(\ell_m^+)^2(S^+)^2+S^+-1=0
\quad\Longrightarrow\quad
S^+=\frac{2}{1+\sqrt{1+4(\ell_m^+)^2}}.
$$

The positive root gives an increasing velocity profile and remains finite at the wall. Integrating from $u^+(0)=0$ gives

$$
\boxed{
u^+(y^+)=\int_0^{y^+}
\frac{2\,d\eta}{1+\sqrt{1+4\left[\kappa\eta(1-e^{-\eta/A^+})\right]^2}}
}.
$$

As $y^+\to0$, the integrand approaches $1$ and the profile approaches the viscous law. Farther out within the inner layer, the integrand approaches $1/(\kappa y^+)$ and the profile approaches a logarithmic law. The damped model sets its own intercept, which can differ from the plotted value $B=5.2$.

[University of Iowa turbulence notes on the mixing-length derivation](https://stern.lab.uiowa.edu/sites/stern.lab.uiowa.edu/files/2025-11/Chapter-8-Bernard-Part-1.pdf#page=30)


### 4. Drag on a smooth sphere

For sphere radius $R$, relative speed $U$, fluid density $\rho$, and dynamic viscosity $\mu$, the two groups can be expressed as the drag coefficient and diameter-based Reynolds number:

$$
C_D=\frac{F_D}{\tfrac12\rho U^2\pi R^2}=f(\mathrm{Re}_D),
\qquad \mathrm{Re}_D=\frac{2\rho UR}{\mu}.
$$

Doubling velocity and density with $R$ and $\mu$ fixed multiplies the force scale by eight and the Reynolds number by four. Hence

$$
\frac{F_{D,2}}{F_{D,1}}=8\frac{C_D(4\mathrm{Re}_{D,1})}{C_D(\mathrm{Re}_{D,1})}.
$$

The force increases eightfold if $C_D$ is effectively constant over that range. In the Stokes limit, $C_D\propto1/\mathrm{Re}_D$, so the same change gives a factor of two.

## Wind turbine — Water-tank similarity

The prototype operates in air and the model operates in water. Subscripts $p$ and $m$ denote the prototype and model, respectively.

#### (a) Dimensionless groups

The nine quantities are the power output $\dot W$ and eight inputs $\rho,\nu,U,l,b,h,N,\Omega$. Here $\rho$ is fluid density, $\nu$ is kinematic viscosity, $U$ is incoming flow speed, $l,b,h$ are blade length, width, and thickness, $N$ is blade count, and $\Omega$ is angular speed. Using $\rho,U,l$ as three dimensionally independent repeating variables gives $9-3=6$ groups:

$$
\frac{\dot W}{\rho U^3l^2},\qquad
\mathrm{Re}=\frac{Ul}{\nu},\qquad
\lambda_{\rm tip}=\frac{\Omega l}{U},\qquad
\frac bl,\qquad\frac hl,\qquad N.
$$

#### (b) Dimensionless power relation

$$
\frac{\dot W}{\rho U^3l^2}
=F\!\left(\frac{Ul}{\nu},\frac{\Omega l}{U},\frac bl,\frac hl,N\right).
$$

The power scale $\rho U^3l^2$ is a mass-flow-rate scale $\rho Ul^2$ multiplied by a kinetic-energy-per-unit-mass scale $U^2$.

#### (c) Match the water model to the air prototype

The prototype has $U_p=5\,\mathrm{m/s}$, $l_p=6\,\mathrm m$, and $\Omega_p=1\,\mathrm{rad/s}$. The model's water speed is $U_m=2\,\mathrm{m/s}$. Use $\nu_{\rm air}=1.5\times10^{-5}\,\mathrm{m^2/s}$ and $\nu_{\rm water}=10^{-6}\,\mathrm{m^2/s}$, with densities $\rho_{\rm air}=1.2\,\mathrm{kg/m^3}$ and $\rho_{\rm water}=1000\,\mathrm{kg/m^3}$.

**Step 1. Match Reynolds numbers to find the model blade length.** Reynolds number compares inertial and viscous effects. The prototype gives

$$
\mathrm{Re}_p=\frac{U_pl_p}{\nu_{\rm air}}=\frac{5(6)}{1.5\times10^{-5}}=2.0\times10^6.
$$

Set the model Reynolds number equal to this value. With the water speed specified, the blade length is the quantity to solve for.

$$
\frac{U_ml_m}{\nu_{\rm water}}=\mathrm{Re}_p
\quad\Longrightarrow\quad
l_m=\frac{\mathrm{Re}_p\nu_{\rm water}}{U_m}
=\frac{(2.0\times10^6)(10^{-6})}{2}
=\boxed{1.0\,\mathrm m}.
$$

The model is at $1:6$ geometric scale. Make its width and thickness one-sixth of the prototype values to preserve $b/l$ and $h/l$. Keep the same blade count $N$.

**Step 2. Match tip-speed ratios to find the model angular speed.** The prototype tip speed is $\Omega_pl_p=6\,\mathrm{m/s}$, which is $6/5=1.2$ times the incoming wind speed. The tip must move at the same multiple of the incoming speed in the water tank.

$$
\lambda_{{\rm tip},m}=\lambda_{{\rm tip},p}=1.2
\quad\Longrightarrow\quad
\Omega_m=\frac{1.2\,U_m}{l_m}
=\frac{1.2(2)}{1}
=\boxed{2.4\,\mathrm{rad/s}}.
$$

The smaller rotor turns faster in angular terms. Its tip still travels more slowly in absolute terms, at $2.4\,\mathrm{m/s}$ versus $6.0\,\mathrm{m/s}$.

**Step 3. Match dimensionless power and convert the measurement.** With Reynolds number, tip-speed ratio, the two geometry ratios, and blade count all matched, the function $F$ has the same value for both turbines.

$$
\frac{\dot W_m}{\rho_mU_m^3l_m^2}
=\frac{\dot W_p}{\rho_pU_p^3l_p^2}.
$$

The dimensional power ratio follows by rearranging:

$$
\frac{\dot W_m}{\dot W_p}
=\frac{\rho_m}{\rho_p}
\left(\frac{U_m}{U_p}\right)^3
\left(\frac{l_m}{l_p}\right)^2
=\frac{1000}{1.2}\left(\frac25\right)^3\left(\frac16\right)^2
\approx\boxed{1.48}.
$$

Water's higher density more than offsets the model's lower incoming speed and smaller blade size. A measured model power of $1.00\,\mathrm W$ therefore corresponds to a prototype power of about $1.00/1.48=\boxed{0.675\,\mathrm W}$ under the stated model.

