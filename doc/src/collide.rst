.. index:: collide

collide command
===============

**Syntax:**


.. code-block:: SPARTA

   collide style args keyword value ...

* style = *none* or *vss* or *fp*
* args = arguments for that style
  
  .. parsed-literal::
  
       none args = none
       vss args = mix-ID file
         mix-ID = ID of mixture to use for group definitions
         file = filename that lists species with their VSS model parameters
       vss/kk args = mix-ID file
         mix-ID = ID of mixture to use for group definitions
         file = filename that lists species with their VSS model parameters
       fp args = mix-ID file
         mix-ID = ID of mixture to use for group definitions
         file = filename that lists species with their VSS model parameters

* zero or more keyword/value pairs may be appended
* keyword = *relax* or (for style *fp* only) *scheme* or *model* or *hybrid* or *nmin* or *interp* or *prandtl*
* for style *fp*, the *relax* keyword must come before the other keywords
  
  .. parsed-literal::
  
       relax value = constant or variable
       scheme value = usp or first
       model value = fpm or esfpm or esfpm+
       hybrid values = no or ktau klambda
         no = use the Fokker-Planck model in all cells
         ktau = cells with dt/tau_c > ktau use the Fokker-Planck model
         klambda = cells with dx/lambda > klambda use the Fokker-Planck model
       nmin value = N = cells with fewer than N particles use DSMC
       interp value = no or random or poly N
         N = order of the polynomial reconstruction, 2 or 4
       prandtl value = vss or eucken



**Examples:**


.. code-block:: SPARTA

   collide none
   collide vss all ../data/air.vss
   collide vss species all.vss relax variable
   collide fp air n2.vss
   collide fp air n2.vss hybrid 0.5 3.0 interp random
   collide fp ar ar.vss interp poly 2
   collide fp air air.vss model esfpm+ hybrid 0.5 3.0

**Description:**

Define what style of particle-particle collisions will be performed by
SPARTA each timestep.  If collisions are performed, particles are
sorted into grid cells every timestep and the appropriate collision
model is invoked on a per-grid-cell basis.  Collisions alter the
velocity of participating particles as well as their rotational and
vibrational energies.  The rotational and vibrational properties of
each species are set in the file read by the :doc:`species <species>`
command.

The collision style determines how many pairs of particles are
considered for collisions, the criteria for which collisions actually
occurs, and the outcome of individual collision, which alters the
velocities of the two particles.  If chemistry is enabled, via the
:doc:`react <react>` command, particles involved in collisions may also
change species, or a particle may be deleted, or a new particle
created.  The :doc:`collide\_modify <collide_modify>` command can also be
used to alter aspects of how collisions are performed.  For example,
it can be used to turn on/off the tracking of vibrational energy and
its exchange in collisions.

A *mix-ID* argument is specified for each collision style.  It must
contain all the species defined for use by the simulation, via the
:doc:`species <species>` command.  The group definitions in the mixture
assign one or more particle species to each group.  These groupings
are used to determine how pairs of particles are chosen to collide
with each other, in the following manner.

Consider a cell with N particles and a mixture with M groups.  Based
on its species, each particle is assigned to one of the M groups.
Each unique pair of groups is considered, including each group paired
with itself.  For each pair of groups a value *Nattempt* 
(see equation 11.3 in `(Bird94) <#Bird94>`_) is calculated  
which is the number of collisions to attempt.  This is a function of
N1 and N2 (the number of particles in each group), the grid cell
volume, and other parameters of the collision style.

For each collision attempt, a random pair of particles is selected,
with one particle from each group.  Whether the collision occurs or
not is a function of the relative velocities of the two particles,
their respective species, and other parameters of the collision
style; see equation 11.4 in `(Bird94) <#Bird94>`_.

NOTE: If you are using the ambipolar approximation with charged
species, as described in `Section 6.11 <Section_howto.html#howto_11>`_,
and you have used the :doc:`collide\_modify ambipolar yes <collide_modify>` command to enable ambipolar collisions (not
required), and you are using a mixture ID with multiple groups, then
the ambipolar electron species must be in a group by itself.


----------


The *none* style means that no particle-particle collisions will be
performed, i.e. the simulation models free-molecular flow.


----------


The *vss* style implements the Variable Soft Sphere (VSS) model for
collisions.  As discussed below, with appropriate parameter choices,
it can also compute the Variable Hard Sphere (VHS) model and the Hard
Sphere (HS) model.  See chapters 2.6 and 2.7 in `(Bird94) <#Bird94>`_ for
details.

In DSMC, the variable-soft-sphere (VSS) interaction of `Koura and Matsumoto <#Koura92>`_ and the variable-hard-sphere (VHS) interaction of
`Bird <#Bird94>`_ are used to approximate molecular interactions.  Both
models yield transport properties proportional to a power (omega) of
the gas temperature.  This temperature dependence of the transport
properties is similar to the Inverse Power Law model (IPL) for which
Chapman-Enskog theory provides closed form solutions for the transport
properties.

Both VSS and VHS interactions define parameters *diam* = molecular
diameter, which is a function of the molecular speed, and *alpha* =
angular-scattering parameter, which relates the scattering angle to
the impact parameter.  Setting *alpha* = 1 produces isotropic (hard
sphere) interactions, which converts the VSS model into a VHS model.

The *file* argument is for a collision data file which contains
definitions of VSS model parameters for some number of species.
Example files are included in the data directory of the SPARTA
distribution, with a "\*.css" suffix.  The file can contain species not
used by this simulation; they will simply be ignored.  All species
currently defined by the simulation must be present in the file.

The format of the file depends of the setting of the optional *relax*
keyword, as explained below.  Comments or blank lines are allowed in
the file.  Comment lines start with a "#" character.  All other lines
must have the following format with parameters separated by
whitespace.

If the *relax* keyword is specified as *constant*\ , which is the
default, then each line has 4 parameters following the species ID:


.. parsed-literal::

   species-ID diam omega tref alpha

The species-ID is a string that will be matched to one of the species
defined by the simulation, via the :doc:`species <species>` command.
The meaning of additional properties is as follows:

* diam = VHS or VSS diameter of particle (distance units)
* omega = temperature-dependence of viscosity (unitless)
* tref = reference temperature (temperature units)
* alpha = angular scattering parameter (unitless)

The methodology for deriving VSS/VHS parameters from these properties
is explained in Chapter 3 of `(Bird94) <#Bird94>`_.  Parameter values for
the most common gases are given in Appendix A of the same book.  These
values are based on the first-order approximation of the
Chapman-Enskog theory.  Infinite-order parameters are described in
`(Gallis04) <#Gallis04>`_.

In the *constant* case rotational and vibrational relaxation during a
collision is treated in the same constant manner for every collision,
using the rotational and vibrational relaxation numbers from the
species data file, as read by the :doc:`species <species>` command.

If the *relax* keyword is specified as *variable*\ , then each line has
8 parameters following the species ID:


.. parsed-literal::

   species-ID diam omega tref alpha Zrotinf T\* C1 C2

The first 4 parameters are the same as above.  Parameters 5 and 6
affect rotational relaxation; parameters 7 and 8 affect vibrational
relaxation.  In this case the rotational and vibrational relaxation
during a collision is treated as a variable and is computed for each
collision.  This calculation is only performed for polyatomic species,
using equations A5 and A6 on pages 413 and 414 in `(Bird94) <#Bird94>`_,
with the modification that the collision temperature is calculated
using energy in the internal mode as well as the translational mode.
Zrotinf and T\* are parameters in the numerator and denominator of eq
A5.  C1 and C2 are in eq A6.  The units of these parameters is as
follows:

* Zrotinf (unitless)
* T\* (temperature units)
* C1 (temperature units)
* C2 (temperature\^(1/3) units)

Note that a collision data file with the 4 extra relaxation parameters
(per species) can be used when the *relax* keyword is specified as
*constant*\ .  In that case, the extra parameters are simply ignored.

For interspecies collisions, the collision parameters default to
the average of the parameters for each involved species.  To override
this default, lines specific to each interspecies pair can be added
anywhere in the collision data file.  The format for these lines is as
described above, with the addition of a second species name.  For
example, with the *relax* keyword specified, an interspecies
collision line would contain the following information for collisions
between species-ID and species-ID1:


.. parsed-literal::

   species-ID species-ID1 diam omega tref alpha Zrotinf T\* C1 C2

In an interspecies line, a specific parameter can be returned to the
default behavior (an average) by making it negative.  For example, to
override only *omega* for the above case, the line could appear as
follows:


.. parsed-literal::

   species-ID species-ID1 -1 omega -1 -1 -1 -1 -1 -1


----------


The *fp* style replaces binary collisions by a Fokker-Planck model of
the collision operator in some or all grid cells.  It is meant for
flows at high density, where the cost of DSMC grows with the
collision rate: the cost of the Fokker-Planck update is proportional
to the number of particles and does not depend on the timestep, so
that it can be much cheaper than DSMC when the timestep exceeds the
mean collision time.

For a single species, the model is the Fokker-Planck-Master (FPM)
model of `(Kim24a) <#Kim24a>`_.  Within a timestep each particle
velocity follows an Ornstein-Uhlenbeck process towards the mean
velocity of its cell,
with an anisotropic (ellipsoidal statistical) diffusion that gives the
Prandtl number set by the *prandtl* keyword.  The continuous rotational
energy of each particle follows a Fokker-Planck process with the same
relaxation time, and its discrete vibrational level follows a master
equation of a harmonic oscillator with transitions to adjacent levels.
Rotational and vibrational energy relax at the Landau-Teller rates
with relaxation times Zrot and Zvib times the mean collision time,
where Zrot = 1/rotrel and Zvib = 1/vibrel are read from the
:doc:`species <species>` file.  The viscosity and the mean collision
time are those of the VSS parameters in the *file* argument.  After
the update, the particles of each cell are corrected so that the cell
momentum and total energy are conserved exactly and the rotational and
vibrational energies take their expected values `(Kim24a) <#Kim24a>`_.
The rotational energy of a particle is sampled from the exact
distribution of its process after the timestep, which is specific to
SPARTA: the Milstein scheme of `(Kim24a) <#Kim24a>`_, `(Kim25a)
<#Kim25a>`_ and `(Kim25b) <#Kim25b>`_ gives the same mean energy, but too
few particles of high rotational energy.  The vibrational levels are
likewise sampled from the exact solution of the master equation of the
harmonic oscillator, which `(Kim24a) <#Kim24a>`_ solves with the algorithm of
Gillespie and `(Kim25b) <#Kim25b>`_ by tau-leaping.

The *scheme* keyword selects the time integration.  For *usp*, which is
the default, the unified stochastic particle scheme of `(Kim25b)
<#Kim25b>`_ is used, which is second-order accurate in time, so that the
viscosity, heat conductivity and relaxation rates do not depend on the
timestep.  For timesteps above twice the rotational or vibrational relaxation
time, the energy exchange of that mode is that of a timestep of twice
the relaxation time, so that the mode ends a timestep past
equilibrium by at most a quarter of its distance from it for the
rotation of a diatomic gas, instead of by up to its full distance.
For timesteps much longer than the mean collision time, the energy that
an internal mode loses per timestep is limited to the relaxed fraction
of the velocity update, which tends to zero, so that a mode hotter than
the translation relaxes more slowly than at the Landau-Teller rate.  If
colder modes take up more energy than that fraction, the fraction is
raised, and the relaxation of the shear stress is unchanged as far as
this fraction allows.
For *first*, the first-order scheme of `(Kim24a) <#Kim24a>`_ is used,
which integrates the model exactly with the cell values frozen over the
timestep.  It is accurate only for timesteps well below the mean
collision time, and meant for verification and for comparison with
published results; use *usp* for everything else.  SPARTA prints a
warning at the end of a run in which the timestep exceeded the mean
collision time of a Fokker-Planck cell with *first*.

If the collision mixture has several species, the mixture model of
`(Kim25a) <#Kim25a>`_ is used instead of the FPM model.  The particles
of each species follow an Ornstein-Uhlenbeck process towards the mass
averaged velocity of the cell plus the diffusion velocity of the
species, with an anisotropic diffusion of their own.  The momentum and
energy exchange between the species follows the production terms of
the Boltzmann collision operator in the 13-moment approximation, and
the rotational and vibrational energies of each species relax at
the Landau-Teller rates as for a single species.  The mixture
temperature is the number-weighted mean of the species temperatures,
which include the kinetic energy of their diffusion velocities.  The
mean collision time of each species is that of the VSS parameters of
all its collision pairs in the *file* argument; as for the *vss*
style, a pair not listed in the file uses the arithmetic means of the
parameters of its two species.
After the update, the rotational and vibrational energy of each species
and the total momentum and energy of the cell are corrected as for a
single species, after a correction of the translational energy of
each species described below.

The *model* keyword selects the kinetic model.  *fpm* is the model of
a single species and the default for it; *esfpm* and *esfpm+* are
mixture models, and *esfpm* is the default for several species.
Selecting a single-species model for a mixture or a mixture model for
a single species is an error.  For *esfpm*, the ellipsoidal
statistical model of `(Kim25a) <#Kim25a>`_ is used, which gives the
shear stress of each species its Boltzmann production term.  For
*esfpm+*, the drift of each species contains in addition the linear
and cubic terms of `(Kim25a) <#Kim25a>`_, so that its heat flux also
relaxes at the rate of the Boltzmann collision operator.  The term
also adds to the second moments of the velocities at second order in
the timestep; in SPARTA, this part is subtracted from the diffusion
tensor of the species, so that it changes neither its shear stress nor
its temperature.  With *scheme first*, a term for which the diffusion
tensor would no longer be positive definite is halved until it is, and
a species of a cell uses the *esfpm* model for a timestep if it has
fewer than 10 particles in the cell, if the linear system for the
coefficients of the term cannot be solved, if its diffusion tensor
cannot take up the second-order part even of the term halved 5 times,
or if the term would change its velocities by more than 0.2 of the
thermal speed over the timestep.  With *scheme usp*, the term has a
simpler form, see below.

With *scheme first*, the mixture model is integrated with the
first-order scheme of `(Kim25a) <#Kim25a>`_, with the vibrational levels
advanced as for the *first* scheme of a single species.  Like the
*first* scheme of a single species, it is accurate only for timesteps
well below the mean collision time: for longer timesteps, the viscosity
and heat conductivity of the mixture decrease with the timestep.  For
timesteps of many mean collision times it is also unstable: the shear
stress of each species changes its sign and grows in each timestep, from
the statistical noise of the particles up to the largest stress the
model allows, even in a gas at rest.

The default *scheme usp* is an extension of the second-order scheme of
`(Kim25b) <#Kim25b>`_ to the *esfpm* and *esfpm+* mixture models, which
is specific to SPARTA:

* The shear stresses of all species after the timestep are those of
  the trapezoidal rule for their production terms in `(Kim25a)
  <#Kim25a>`_, which couple the species.  The thermal velocity of each
  species decays per timestep by the factor of `(Kim25b) <#Kim25b>`_
  for its Prandtl number, or for *esfpm+* for the relaxation rate of its
  heat flux by itself, and its diffusion tensor is chosen so that its
  shear stress after the timestep is that of the trapezoidal rule.
* Its temperature after the timestep is that of the exchange with the
  other species and with the rotational and vibrational modes.
* The momentum and temperature exchange between the species is
  integrated by the trapezoidal rule.  For long timesteps, the weight
  of the new time is raised so that no difference between the species
  changes its sign over the timestep; the shear stresses use the plain
  trapezoidal rule, as for a single species.
* For *esfpm+*, the heat fluxes of all species after the timestep are
  those of the trapezoidal rule for their production terms in `(Kim25a)
  <#Kim25a>`_, and a drift g (C\^2 - <C\^2>), with C the thermal velocity
  of a particle and the vector g the same for all particles of the
  species in the cell, supplies the difference to the heat flux that the
  velocity update gives without it.  The change of the shear stress by the
  drift, of second order, is subtracted from the diffusion tensor if that
  stays positive definite.  The drift is limited to a size of 0.1 of the
  thermal speed.  A species with fewer than 4 particles in the cell or
  a decay factor of magnitude below 0.5 has none.
* If the diffusion tensor is not positive definite, the decayed thermal
  velocities take the part of the shear stress change that it cannot give,
  by a linear map, and the drift above keeps the heat flux of the species
  unchanged by the map.  The velocities likewise take the part of the
  temperature change of the species that is larger than about half of
  the energy of the diffusion, by a scaling.  This is frequent for few
  particles of a heavy species in a light gas.  If the map is not
  possible either, the decay factor is lowered to the largest value for
  which the diffusion tensor is positive definite, as in `(Kim25b)
  <#Kim25b>`_.  For a decay factor of zero, the velocities are sampled
  from the state after the timestep; if even that is not possible, the
  diffusion is isotropic.

The viscosity and heat conductivity of the mixture then depend only
weakly on the timestep.  As for a single species, the energy exchange
of the rotational and vibrational modes per timestep is limited for
timesteps much longer than the mean collision time.

The mixture model differs from `(Kim25a) <#Kim25a>`_ also as follows
(the *interp random* and *interp poly* keywords of the mixture model,
extensions specific to SPARTA, are described below):

* For the first-order scheme, the momentum exchange between the
  species and the temperature exchange between them are integrated
  implicitly (backward Euler) over the timestep, and the relaxation
  temperature of each species is set so that the update makes the
  exchange and gives the heat of friction of the diffusion velocities of
  the full timestep; the relaxation shear stress likewise takes the
  change of the products of the diffusion velocities over the
  timestep, as does the nonlinear drift of ESFPM+.  A species whose
  relaxation temperature comes out negative keeps the change of its
  temperature through a non-negative relaxation temperature or, if the
  update cannot cool it enough with a relaxation temperature of zero,
  through a relaxation temperature of zero and the relaxation time that
  makes its change, as for the decay factor of the second-order scheme,
  and no nonlinear drift; its rotational and vibrational modes keep the
  relaxation time of Eq. (77) of `(Kim25a) <#Kim25a>`_.  `(Kim25a)
  <#Kim25a>`_ drops the negative parts of the relaxation temperature
  instead, which slows the cooling of a hot species with a long
  relaxation time, as a heavy trace species in a light gas.  These
  choices agree
  with `(Kim25a) <#Kim25a>`_ to first order in the timestep, conserve
  momentum and energy, and keep the model stable for timesteps of many
  mean collision times, for which the explicit update of `(Kim25a)
  <#Kim25a>`_ reverses the diffusion velocities.
* In the energy that the friction between the species gives each of
  them, Eq. (48) of `(Kim25a) <#Kim25a>`_, the product of the
  diffusion velocities of two species is taken as the mean of the
  products of the old velocity of one and the new velocity of the
  other.  This agrees with the trapezoidal rule to second order in the
  timestep and stays bounded for timesteps much longer than the decay
  time of the diffusion velocities.
* The energy exchange between the translational mode and the
  rotational and vibrational modes of all species over the timestep
  follows from the trapezoidal rule, as in the second-order scheme of
  `(Kim25b) <#Kim25b>`_ for a single species, with all species sharing
  the mixture temperature.  As in Eqs. (40)-(41) of `(Kim25a)
  <#Kim25a>`_, the modes relax toward the mixture temperature defined
  above.  A species whose temperature differs from that of its
  collision partners, as a hot heavy trace species in a light gas,
  therefore relaxes toward that mean, whereas in DSMC it relaxes toward
  the temperature of the relative translational energy of its
  collisions.  The exchange agrees with `(Kim25a) <#Kim25a>`_ to first
  order in the timestep.  For timesteps above twice the
  relaxation time of a mode, the exchange is that of a timestep of
  twice the relaxation time.  The mode then ends a timestep near
  equilibrium, past it by at most a quarter of its distance for the
  rotation of a diatomic gas, and approaches it in steps of alternating
  sign; the trapezoidal rule itself would move it past equilibrium by
  up to its distance from it.  The scheme of `(Kim25a)
  <#Kim25a>`_ instead moves a mode per timestep by at most the fraction
  of its distance from equilibrium given by the ratio of the velocity
  relaxation time to twice the relaxation time of the mode, so that it
  lags for timesteps of many mean collision times.  A mode that loses
  more energy than the update can take with a relaxation energy of zero
  takes a relaxation energy of zero and the decay factor that makes its
  change; the positivity fix of `(Kim25a) <#Kim25a>`_, Eq. (123),
  drops the exchange instead, which keeps a mode that relaxes much
  faster than the translation of its species, as the rotation of a
  heavy species in a light gas, from releasing its energy.
* For the first-order scheme, where the positivity of the diffusion
  tensor raises the ellipsoidal statistical parameter and shortens the
  relaxation time, `(Kim25a) <#Kim25a>`_, Eqs. (76)-(77), the relaxation
  temperature is taken for the shortened time, so that the species still
  makes the temperature change of the unlimited one.
* The energy released by the rotational and vibrational modes goes to
  the translation of the species in proportion to their number
  densities, so that all species take the same change of temperature,
  as the common mixture temperature of the exchange assumes.  `(Kim25a)
  <#Kim25a>`_ shares it equally per volume, so that a trace species
  takes a large change of temperature, even from the internal energy
  of the other species.  Neither distinguishes the species that release
  the energy or the masses of their collision partners; both agree for
  equal number densities.
* The collision frequency of a species pair, Eq. (59) of `(Kim25a)
  <#Kim25a>`_, uses the cube of the mass ratio, which makes the
  production terms conserve momentum and energy, and the VSS factor
  1/alpha of the viscosity, so that a single species has the viscosity
  of the FPM model.
* The coefficient of the diffusion velocity in Eq. (75) of `(Kim25a)
  <#Kim25a>`_ has the sign that satisfies its consistency relation,
  Eq. (91).
* The production terms of `(Kim25a) <#Kim25a>`_ are those of the VHS
  model `(Hepp20a) <#Hepp20a>`_.  For VSS species pairs, each part of
  them that contains the momentum transfer cross section is scaled by
  (alpha + 2) / (3 alpha), the ratio of the momentum transfer to the
  viscosity cross section `(Koura91) <#Koura91>`_ relative to its VHS
  value.  This affects the momentum and temperature exchange between
  the species and the exchange parts of the stress and heat flux
  production; a single species is unchanged.
* The terms of the stress and heat flux production that are linear or
  quadratic in the temperature difference of two species are
  evaluated for the omega and alpha of the species pair;
  `(Kim25a) <#Kim25a>`_ uses those of hard spheres for all molecules.
  The quadratic terms vanish in the stress, as for hard spheres, and
  in all production terms for Maxwell molecules.
* Before the correction of the cell, the translational energy of each
  species with at least two particles in the cell is set to its mean over
  the random increments of the update, by scaling its velocities
  relative to its mean velocity, or for *scheme usp* only the random
  increments, see below.  The random increments of one
  species then do not change the temperature of the others.  This
  matters for species of very different masses, whose temperatures
  equilibrate slowly: with the correction of the cell alone, the
  temperature of a heavy species in a light one drifts away from that
  of the production terms, the more so for fewer particles per cell.

The *hybrid* keyword selects which cells use the Fokker-Planck model
`(Kim24b) <#Kim24b>`_.  For *no*, which is the default, every cell with
at least *nmin* particles does.  Otherwise, a cell uses the
Fokker-Planck model if dt/tau_c > *ktau* or dx/lambda > *klambda*, and
binary DSMC collisions of the *vss* style otherwise.  Here dt is the
timestep, dx the largest edge of the cell (so a quasi-1d grid should
have cells as wide as they are long), tau_c the mean collision
time and lambda = tau_c (8 k T / pi m)\^(1/2) the mean free path,
both evaluated from the particles in the cell on every timestep.  For
a mixture, 1/tau_c is the mean of the collision rates of the species
weighted by their number fractions, with the collision rate of each
species from Eq. (121) of `(Kim25a) <#Kim25a>`_ at the mixture
temperature, and lambda is the mean of the mean free paths of the
species with the same weights.  The
first condition assigns the Fokker-Planck model to the cells where it
is cheaper than DSMC; the second to the cells that are too large for
DSMC.  `(Kim24b) <#Kim24b>`_ use *ktau* = *klambda* = 0.5, or *ktau* =
0.5 and *klambda* = 3.  The particles carry the same state in both
kinds of cells, so they need no conversion when the model of a cell
changes.

The *nmin* keyword sets the smallest number of particles in a cell for
the Fokker-Planck model, which needs the moments of the particle
velocities in the cell.  Cells with fewer particles use DSMC.  *N* must
be at least 2, the default is 3.

The published models hold for many particles per cell.  For N particles,
their shear stress and heat flux relax too slowly, by a fraction of the
order of 1/N, since the correction that conserves the momentum and energy
of the cell also scales the thermal velocities, and since the mean
velocity of the cell carries a part of the stress and heat flux that
does not relax.  The velocity distribution in equilibrium also has too
few fast particles, since the anisotropic diffusion damps the stress that
the particles of a cell have by chance.  With *scheme usp*, SPARTA
corrects this:

* The random increments of the velocities are made orthogonal to the
  thermal velocities, over the particles of the cell, and only the
  increments are scaled to conserve the energy.  The thermal velocities
  only take the random part of the energy exchange with the internal
  modes and between species, and for a mixture what the increments
  cannot supply.
* The decay factor and the diffusion tensor are those for which the shear
  stress and heat flux of the gas relax at the rates of its viscosity
  and heat conductivity for the N of the cell.
* The thermal velocities decay with a random traceless matrix in
  addition, the same for all particles of the cell, which restores the
  fluctuations of the shear stress in equilibrium.
* The exchange of energy between the translational, rotational and
  vibrational modes, and that of momentum and energy between species,
  have a random part, which restores the fluctuations of the energies
  and diffusion velocities in equilibrium.
* The vibrational mode relaxes toward an energy whose mean over the
  fluctuations of the temperature between cells is that of a harmonic
  oscillator at the temperature of the gas.  The vibrational energy at
  the temperature of the cell would be too large on average for few
  particles, most at temperatures well below that of vibration.

DSMC has no such errors.  The remaining ones are given below.  *Scheme
first* is that of the papers, with viscosities that are too high by a
fraction of about 2/N, e.g. 10% for 20 particles per cell and 2% for 100.

The *interp* keyword sets how the cell values are interpolated to the
particle positions.  For *no*, which is the default, each particle uses
the values of its own cell, so the update is first-order accurate in
space.  For *random*, the random interpolation of `(Kim24b) <#Kim24b>`_
is used: each particle uses the values of the cell that contains the
point displaced from its position by dx (U - 1/2) in each dimension,
with U a uniform random number and dx the size of its cell.  This
realizes a linear interpolation of the cell values on average.  A
displacement across a non-periodic box boundary is not made in that
dimension.  If the point lies in a cell cut by surfaces or a split
cell, or in a cell with fewer than *nmin* particles, the particle
uses the values of its own cell.  Particles in cells cut by surfaces
always use the values of their own cell.  Values of cells owned by
other processors are communicated on every timestep, for the ghost
cells within half the size of the largest cell a processor owns.  If
the point lies beyond the ghost cells, the particle uses the values of
its own cell; on a grid with neighboring cells that differ in size by
more than a factor of 2, set the :doc:`global gridcut <global>` to at
least half the size of the coarser ones, or use its default, to avoid
this.  For the mixture model,
each particle uses the values of its own species in that cell, or
those of its own cell if that cell has fewer particles of its species
than 2 or than its own cell has, up to *nmin*; for *esfpm+* with
*scheme first* the nonlinear drift is centered on the means of the cell
whose values are used.  This extension of `(Kim24b) <#Kim24b>`_ to
mixtures is specific to SPARTA.  The momentum and energy of each cell are
corrected with its own values, as for a single species.

For *poly*, the polynomial reconstruction of `(Kim24c) <#Kim24c>`_ is
used: in each cell, the mean velocity, the relaxation temperature of
the translational mode (the translational temperature for a monatomic
gas), the viscous stress per density and the relaxation targets of the
rotational and vibrational modes, their energies at the relaxation
temperatures, are reconstructed as the tensor product of polynomials
of order *N* in each dimension whose means over the cells of a stencil
equal their cell values, and the particle update uses their values at
the particle position.  For a mixture, the mean velocity of each
species before and after the timestep, its diffusion matrix and the
relaxation targets of its internal modes are reconstructed instead, as
the diffusion matrix depends on the exchange with all other species; a
species uses the values of its own cell if a cell of the stencil has
fewer of its particles than the smaller of *nmin* and its number of
particles in the own cell, but at least 2.  For an axisymmetric model,
the reconstruction in the radial direction keeps the means over the
cell volumes, which grow with the radius.  The stencil holds *N* + 1
cells in each dimension, centered on the cell where possible and
shifted toward the interior where cells are missing, as at a
non-periodic box boundary.  A cell is missing from a stencil if it
differs from the cell in size or position, is split or cut by
surfaces, or has fewer than *nmin* particles; a dimension without a
stencil of order 4 uses one of order 2, and one without a stencil of
order 2, as in a box fewer than 3 cells wide that is not periodic
along it, uses the cell values along it.  Particles in cells cut by
surfaces use the values of their own cell.  The internal modes relax
toward the reconstructed targets, since a relaxation toward the values
of the own cell acts as a numerical heat conduction of first order in
the cell size, which cools a shear flow at coarse resolution.  The
other coefficients of the update are those of the particle's own cell.
A particle whose reconstructed values give a diffusion matrix that is
not positive definite uses the mean velocity and diffusion matrix of
its own cell, and a negative reconstructed internal target is replaced
by that of the own cell, as is, for a mixture, the target of a mode
whose relaxation in the own cell is limited to keep its energy
positive.  The momentum and energy of each cell are corrected with its
own values.  The cell values of other processors are communicated on
every timestep for the ghost cells within *N* cell sizes of the cells
a processor owns, which requires a :doc:`global gridcut <global>` of
at least *N* cell sizes or the default.  The treatment of missing
cells inside the box, the lower order, stencils that follow changes of
the grid and of the cells that use the model, the internal modes, the
positivity, mixtures and axisymmetric models are specific to SPARTA.
`(Kim24c) <#Kim24c>`_ find *N* = 2 more accurate than 4 in a lid-driven
cavity, because of the stencils at the walls.

The *prandtl* keyword sets the Prandtl number of a species, and with it
the heat conductivity, which `(Kim24a) <#Kim24a>`_ takes from the Eucken
formula, the value *eucken*.  For *vss*, which is the default, it is that
of a gas of VSS molecules, whose internal energy is carried by their
self-diffusion, from the theory of `(Mason62) <#Mason62>`_ with the
self-diffusion coefficient of the VSS model `(Koura91) <#Koura91>`_ and
the relaxation times of the internal modes.  This is specific to SPARTA.
For nitrogen with alpha = 1.36, Zrot = 5 and no vibration, the heat
conductivity is 4% larger than with *eucken* and agrees with DSMC.  In a
mixture, the value of each species is that of the pure species.  Both give
2/3 for a monatomic gas.

The Fokker-Planck model pays off if the timestep can exceed the mean
collision time and the cells the mean free path, i.e. if the time and
length scales of the flow are much larger than both.  The cost of DSMC
grows with the number of collisions in a timestep, that of the
Fokker-Planck model hardly does.  For argon with 100 particles per cell
on one processor, an update costs as much as one of DSMC at a timestep
of about 0.2 mean collision times without interpolation, 0.4 with
*interp random* and *poly 2*, and 0.5 with *poly 4*.  With 10 to 20
particles per cell, the coefficients of the cells take most of the time,
and an update costs 3 to 2 times as much per particle.

These numbers are for *particle/reorder* 10 of the :doc:`global <global>`
command.  With many particles per processor, reading them from memory
takes much of the time of both methods, and less if the particles of a
cell are stored together.  Reordering every 10 timesteps is a good choice
for the *fp* style; the default is not to reorder.

The figure and the tables compare both for heated Couette flow of argon
between walls a distance L apart, at 273 K and 546 K and moving at 150
m/s in opposite directions, with 100 particles per cell.  The errors are
those against DSMC with fine cells and timesteps.  They scatter by up to
about 2%.

.. image:: JPG/collide_fp_dsmc.png
   :align: center

With cells of at most 1/3 mean free path and timesteps of at most 0.2
mean collision times, the wall shear stress and energy flux of the
Fokker-Planck model are within 2% of those of DSMC for Knudsen numbers
lambda/L from 0.01 to 10 (a).  DSMC is cheaper there.

The next table gives the errors of the wall shear stress / energy flux in
percent if the cells, in mean free paths, and the timestep, in mean
collision times, grow together:

=====================  ========  ===========  =========  ===============  ===============
cell size = timestep   lambda/L  DSMC         *fp*       *interp random*  *interp poly 2*
=====================  ========  ===========  =========  ===============  ===============
1                      0.1       8 / 3        1 / 1      1 / 1            0 / 0
1                      0.03      9 / 4        1 / 2      -2 / 1           -1 / 0
1                      0.01      6 / 3        1 / 2      -2 / 0           -1 / 0
2                      0.1       24 / 10      7 / 4      3 / 2            1 / 1
2                      0.03      26 / 11      7 / 5      0 / 1            -1 / 1
2                      0.01      27 / 12      4 / 5      -1 / 2           -4 / -1
4                      0.03      85 / 38      37 / 16    8 / 6            0 / 4
4                      0.01      88 / 38      34 / 16    2 / 2            -2 / 2
8                      0.03      207 / 99     151 / 25   53 / 11          19 / 6
8                      0.01      240 / 112    168 / 19   24 / 8           8 / 2
=====================  ========  ===========  =========  ===============  ===============

With *scheme first*, cells of 1/3 mean free path and a Knudsen number of
0.03, the shear stress is 7% too low at a timestep of 0.5 mean collision
times and 30% at 2, while it is within 1% with *scheme usp* (b).

The error from the number of particles, at a Knudsen number of 0.1 with
resolved cells and timesteps, in percent of the wall shear stress:

==================  =====  =====  =====  =====  =====
particles per cell  10     20     50     200    800
==================  =====  =====  =====  =====  =====
DSMC                -0.8   -0.1   0.1    0.0    0.5
*fp*                0.6    0.0    -0.3   -0.5   -0.6
==================  =====  =====  =====  =====  =====

The energy flux is within about 1%.  For nitrogen, against DSMC with
*relax/select single* and *relax/correct yes*, see below, the shear stress
is 1.5% and the energy flux 0.5% too low with 100 particles per cell, and
the energy flux 3% with 10.  With *prandtl eucken*, the energy flux is
another 3% lower.

In a shock tube of argon with a density ratio of 8, cells and timestep are
fixed and the density is scaled.  At the lowest density, they resolve the
mean free path and the mean collision time.  The CPU time in seconds on 4
processors was:

==========================  =====  =====  =====  =====
density of the driver gas   1e22   1e23   1e24   1e25
==========================  =====  =====  =====  =====
timestep / collision time   0.23   2.3    23     230
DSMC                        13     48     307    not run
*fp*                        20     19     18     18
*fp* with *hybrid 0.5 3.0*  17     19     18     18
==========================  =====  =====  =====  =====

The profiles of density, velocity and temperature of all these runs have
similar errors, 0.8 to 3%, against DSMC with fine cells or, for the upper
two densities, the exact solution of the Euler equations.  The hybrid
thus costs about 30% more than DSMC where that is cheaper, and as much as
the Fokker-Planck model elsewhere.

For a mixture of species with different masses, use *model esfpm+*.  For
helium and argon at a Knudsen number of 0.05 and a timestep of 0.2 mean
collision times, the energy flux is 11% too low with *esfpm* and 2% with
*esfpm+*.  The shear stress is within 1% with both.  With *esfpm+* and few
particles per cell, the shear stress stays within 1% at a Knudsen number
of 0.1, but the energy flux is 4% too low with 20 particles of both
species per cell and 12% with 10.  In a gas in equilibrium with 20
particles per cell, the temperatures of the two species differ by 1%.
Use at least about 20 particles per species and cell.

In DSMC cells, internal energy relaxation follows the Landau-Teller
rates of the same collision numbers, since the *fp* style sets
:doc:`collide\_modify <collide_modify>` *relax/select single* and
*relax/correct yes* by default, as is done in the DSMC of `(Kim24a)
<#Kim24a>`_.  With these settings, the corrected relaxation
probabilities of the internal modes of the two particles of a
collision pair must sum to less than 1, which for a diatomic species
with omega = 0.74 requires 1/Zrot + 1/Zvib < 0.32.  The
:doc:`collide\_modify <collide_modify>` command can set them back.

The *fp* style requires *relax constant* and vibrational energy that
is discrete or not tracked (:doc:`collide\_modify <collide_modify>`
*vibrate discrete* or *no*); species with vibrational energy must
have a single vibrational mode.
The :doc:`compute fp/grid <compute_fp_grid>` command outputs which cells
used the Fokker-Planck model and their switching criteria.  There are no
collisions of particles in these cells, so that the collision counts of
the :doc:`statistical output <stats_style>` and the computes
:doc:`gas/collision/grid <compute_gas_collision_grid>` and
:doc:`gas/collision/tally <compute_gas_collision_tally>` only include
those of the DSMC cells.

Gas-phase chemistry with the *fp* style requires the :doc:`react tce
<react>` style.  DSMC cells perform reactions in their collisions, as
for the *vss* style.  In Fokker-Planck cells, the reactions of a
timestep are performed before the velocity update, as a separate process
with the direct method of Gillespie, as in `(Basov25) <#Basov25>`_.  The
choice of the reacting particles is specific to SPARTA.  `(Basov25)
<#Basov25>`_ let single particles react with the mean state of the cell
at the Arrhenius rate of its temperature.  Here, pairs of particles
react with the TCE probability of a collision, so that all cells of a
hybrid simulation have the same reaction rates, also out of equilibrium,
and each reaction conserves momentum and energy:

* Candidate pairs are drawn only from particles whose energies can reach
  the activation energy together, at a rate that adapts to the
  reaction rates of each cell.  The cost thus depends on the number of
  reactions, not on the number of collisions.  Reactions of a TCE
  probability near 1 are as expensive as collisions.
* A particle reacts at most once per timestep.
* If the timestep is longer than the mean collision time, collisions
  replace the energetic particles that react within the timestep.  The
  state of a particle that reacted is given to another random particle of
  its species after a random time with the mean collision time as its
  mean.  All particles of the cell provide the energy and momentum for
  it.
* The *rboost* keyword of the :doc:`react\_modify <react_modify>` command
  applies only to DSMC cells.  There, a boosted probability above 1 is
  cut off, which makes the recombination too slow; use a smaller *rboost*
  value if this happens.

The timestep must resolve the chemistry, i.e. only a small fraction of
the particles of a cell may react per timestep.  The products of a
reaction are only as close to equilibrium after a timestep as the
velocity update makes them.  With *scheme usp*, this takes many
timesteps if the timestep is much longer than the mean collision time.
For dissociation of nitrogen at 8000 K, the number of reactions agrees
with DSMC within about 5% for timesteps up to 100 mean collision times.
With *scheme first*, chemistry needs timesteps below the mean collision
time, see above.  In a shock tube of dissociating air, the number of
oxygen atoms agrees with DSMC within 4% for 24 to 240 particles per cell.


----------


Styles with a *kk* suffix are functionally the same as the
corresponding style without the suffix.  They have been optimized to
run faster, depending on your available hardware, as discussed in the
:doc:`Accelerating SPARTA <Section_accelerate>` section of the manual.
The accelerated styles take the same arguments and should produce the
same results, except for different random number, round-off and
precision issues.

These accelerated styles are part of the KOKKOS package. They are only
enabled if SPARTA was built with that package.  See the `Making SPARTA <Section_start.html#start_3>`_ section for more info.

You can specify the accelerated styles explicitly in your input script
by including their suffix, or you can use the `-suffix command-line switch <Section_start.html#start_7>`_ when you invoke SPARTA.

See the :doc:`Accelerating SPARTA <Section_accelerate>` section of the
manual for more instructions on how to use the accelerated styles
effectively.


----------


**Restrictions:**

The *fp* style is not supported by the KOKKOS package and does not
support the ambipolar approximation.  Of the :doc:`react <react>`
styles, it supports only *tce*.

**Related commands:**

:doc:`collide\_modify <collide_modify>`, :doc:`mixture <mixture>`,
:doc:`react <react>`, :doc:`compute fp/grid <compute_fp_grid>`

**Default:**

Style = none is the default (no collisions).  If the vss style is
specified, then relax = constant is the default.  For the fp style,
the defaults are relax = constant, scheme = usp, hybrid = no, nmin = 3,
interp = no, prandtl = vss, and model = fpm for a single species or
model = esfpm for a collision mixture with several species.


----------


.. _Koura91:

.. raw:: html

   <span id="Koura91"></span>



**(Koura91)** K. Koura and H. Matsumoto, "Variable soft sphere
molecular model for inverse-power-law or Lennard-Jones potential,"
Phys Fluids A, 3, 2459 (1991),
https://doi.org/10.1063/1.858184.

.. _Koura92:

.. raw:: html

   <span id="Koura92"></span>



**(Koura92)** K. Koura and H. Matsumoto, "Variable soft sphere molecular
model for air species," Phys Fluids A, 4, 1083 (1992).

.. _Bird94:

.. raw:: html

   <span id="Bird94"></span>



**(Bird94)** G. A. Bird, Molecular Gas Dynamics and the Direct
Simulation of Gas Flows, Clarendon Press, Oxford (1994).

.. _Gallis04:

.. raw:: html

   <span id="Gallis04"></span>



**(Gallis04)** M. A. Gallis, J. R. Torczynski, and D. J. Rader,
"Molecular gas dynamics observations of Chapman-Enskog behavior and
departures therefrom in nonequilibrium gases," Phys Rev E, 69, 042201
(2004).


.. _Kim24a:

.. raw:: html

   <span id="Kim24a"></span>



**(Kim24a)** S. Kim, E. Jun, "A stochastic Fokker-Planck-Master model
for diatomic rarefied gas flows," Journal of Computational Physics,
506, 112940 (2024),
https://doi.org/10.1016/j.jcp.2024.112940.

.. _Kim24b:

.. raw:: html

   <span id="Kim24b"></span>



**(Kim24b)** S. Kim, E. Jun, "An evaluation of the hybrid
Fokker-Planck-DSMC approach for high-speed rarefied gas flows,"
Computers and Fluids, 285, 106456 (2024),
https://doi.org/10.1016/j.compfluid.2024.106456.

.. _Kim25a:

.. raw:: html

   <span id="Kim25a"></span>



**(Kim25a)** S. Kim, E. Jun, "A stochastic particle method based on
the Fokker-Planck-Master equation for rarefied gas flows of diatomic
mixtures," Physics of Fluids, 37, 036111 (2025),
https://doi.org/10.1063/5.0258301.

.. _Hepp20a:

.. raw:: html

   <span id="Hepp20a"></span>



**(Hepp20a)** C. Hepp, M. Grabe, K. Hannemann, "A kinetic
Fokker-Planck approach for modeling variable hard-sphere gas
mixtures," AIP Advances, 10, 085219 (2020),
https://doi.org/10.1063/5.0017289.

.. _Mason62:

.. raw:: html

   <span id="Mason62"></span>



**(Mason62)** E. A. Mason, L. Monchick, "Heat Conductivity of Polyatomic
and Polar Gases," J Chem Phys, 36, 1622 (1962),
https://doi.org/10.1063/1.1732790.

.. _Kim24c:

.. raw:: html

   <span id="Kim24c"></span>



**(Kim24c)** J. Kim, S. Kim, E. Jun, "A spatial interpolation for a
stochastic particle Fokker-Planck model using a polynomial
reconstruction," Physics of Fluids, 36, 127171 (2024),
https://doi.org/10.1063/5.0247494.

.. _Kim25b:

.. raw:: html

   <span id="Kim25b"></span>



**(Kim25b)** J. Kim, E. Jun, "Improving spatio-temporal accuracy of
the stochastic particle Fokker-Planck model," arXiv:2506.23142 (2025),
https://doi.org/10.48550/arXiv.2506.23142.


.. _Basov25:

.. raw:: html

   <span id="Basov25"></span>



**(Basov25)** L. Basov, G. Oblapenko, M. Grabe, "Modeling of chemical
reactions in rarefied gas flows by the kinetic Fokker-Planck method,"
Phys Fluids, 37, 066126 (2025), https://doi.org/10.1063/5.0271908.


.. _sws: https://sparta.github.io
.. _sd: Manual.html
.. _sc: Section_commands.html
