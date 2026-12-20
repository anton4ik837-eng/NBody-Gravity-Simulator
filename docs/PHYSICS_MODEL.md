# Physics model: equations, assumptions and implementation roadmap

## Critical prerequisite: coherent units

The current engine uses arbitrary units (G=90, visually chosen masses/radii, application-clock dt). SI-based impact laws cannot be applied correctly until length, mass and time scales are declared. Define L0 metres, M0 kilograms, T0 seconds and G_sim = G_SI*M0*T0^2/L0^3. Convert all positions, radii, velocities, masses, energies and densities consistently. Screen pixels must remain presentation-only.

## Gravity and orbital mechanics

Newtonian pair force:
\[
\mathbf F_{ij}=G\frac{m_i m_j}{r_{ij}^3}(\mathbf r_j-\mathbf r_i)
\]
Acceleration:
\[
\mathbf a_i=\sum_{j\ne i}Gm_j\frac{\mathbf r_j-\mathbf r_i}{r_{ij}^3}.
\]
Current Plummer softening replaces r^2 by r^2+epsilon^2. This is a numerical regularization, not a physical contact law.

Useful diagnostics and derived quantities:
- Kinetic energy: K = sum(1/2 m_i |v_i|^2)
- Gravitational potential: U = -sum(i<j) G m_i m_j / sqrt(r_ij^2+epsilon^2)
- Linear momentum: P = sum(m_i v_i)
- Angular momentum: L = sum(r_i x m_i v_i + I_i omega_i)
- Vis-viva: v^2 = G(M+m)(2/r - 1/a)
- Mutual escape speed: v_esc = sqrt(2G(m1+m2)/(R1+R2))
- Kepler III: P^2 = 4 pi^2 a^3/[G(M+m)]

Velocity-Verlet/KDK is appropriate for gravitational integration. Collisions are discontinuous events: contact detection must not be skipped by a large step. Timestep convergence must be tested; a simple timestep cap does not prove accuracy.

## Rigid-disc contact mechanics (already in current code)

Normal impulse:
\[
J_n=-\frac{(1+e)v_n}{1/m_1+1/m_2}.
\]
For a uniform 2D disk I=1/2 m r^2. Tangential impulse with spin:
\[
J_t=-\frac{v_t}{1/m_1+1/m_2+r_1^2/I_1+r_2^2/I_2},\quad |J_t|\le\mu_f J_n.
\]
This creates bounce, friction and spin. It is not fragmentation and cannot model planetary impact physics.

## Planetary collisions and fragmentation

For target Mt, projectile Mp, total Mtot=Mt+Mp and reduced mass mu=Mt Mp/Mtot:
\[
Q_R=\frac12\frac{\mu}{M_{tot}}v_{imp}^2.
\]
Impact parameter:
\[
b=\frac{|\mathbf r\times\mathbf v|}{(R_t+R_p)|\mathbf v|},\quad 0\le b\le1.
\]
Mutual escape speed:
\[
v_{esc}=\sqrt{\frac{2GM_{tot}}{R_t+R_p}}.
\]

Leinhardt & Stewart (2012) provide gravity-regime scaling laws for catastrophic disruption. The threshold Q*_RD depends on combined radius, density, projectile/target mass ratio and calibrated constants. In the universal-law regime, largest-remnant mass is approximated by:
\[
M_{lr}/M_{tot}=1-\frac12(Q_R/Q^*_{RD}).
\]
This relation must be bounded to its calibration range; super-catastrophic impacts use a separate branch. Oblique impacts also require hit-and-run treatment.

Collision regimes to classify: accretion/graze-and-merge, partial accretion, hit-and-run, cratering/erosion, catastrophic disruption and super-catastrophic disruption.

A real fragmentation implementation must conserve total mass and linear momentum, track angular momentum, and allocate energy to remnant translation, spin and fragment ejecta. Fragment size/velocity distributions need calibrated prescriptions. Arbitrary decorative debris must not be presented as physical.

The published laws are calibrated for 3D gravity-dominated bodies. Applying them to a 2D disc model is an approximation and must be labelled. Detailed impact hydrodynamics requires a 3D SPH solver or validated precomputed impact tables.

## Tides and Roche limit

Leading differential tidal acceleration across radius R at distance r from mass M:
\[
a_{tidal}\approx\frac{2GMR}{r^3}.
\]
Classical fluid Roche limit:
\[
a_R\approx2.456R_p(\rho_p/\rho_s)^{1/3}.
\]
A Roche-limit crossing alone does not determine fragmentation; spin, material strength, internal structure and orbital state matter.

## Planet and star properties

For spherical bodies:
\[
\rho=M/(4\pi R^3/3),\quad g_s=GM/R^2,\quad v_{esc}=\sqrt{2GM/R}.
\]
For blackbody stars:
\[
\lambda_{max}=b_W/T_{eff},\quad L=4\pi R^2\sigma T_{eff}^4.
\]
Wien's law gives peak wavelength, not an exact RGB triplet. Display color should be derived from an approximate blackbody spectrum/chromaticity conversion and marked as visual approximation. Temperature alone does not determine luminosity; radius is also needed.

## Editor properties

Each body should expose type (planet/star/fragment), mass, physical radius, density (derived or editable, not conflicting independent values), composition/material preset, material strength, position, velocity and spin. Stars additionally expose effective temperature and derived blackbody color. Planet surface color is independent of temperature. Show derived density, surface gravity and escape speed. Validate finite positive physical values and preserve all properties in scene JSON.

## Validation

- Circular two-body orbit period vs Kepler prediction.
- Energy/angular momentum drift vs timestep convergence.
- Momentum conservation for isolated systems.
- Escape-speed threshold tests.
- Collision mass, momentum and angular-momentum accounting.
- Collision-regime regression cases against published impact tables.
- Star color monotonicity and Stefan-Boltzmann luminosity scaling.
- Save/load round-trip of all physical properties.

## References

- NASA, Gravity & Mechanics: https://science.nasa.gov/learn/basics-of-space-flight/chapter3-3/
- NASA, Orbits and Kepler's Laws: https://science.nasa.gov/solar-system/orbits-and-keplers-laws/
- NASA GSFC, Radiation Laws: https://lhea.gsfc.nasa.gov/archive/mwmw/mmw_bbody.html
- Leinhardt & Stewart (2012), Collisions Between Gravity-Dominated Bodies I: https://doi.org/10.1088/0004-637X/745/1/79
- Gravity-dominated collision model with hit-and-run and density stratification: https://doi.org/10.3847/1538-4357/ab528d
