.. index:: compute fp/grid

compute fp/grid command
=======================

**Syntax:**


.. code-block:: SPARTA

   compute ID fp/grid group-ID

* ID is documented in :doc:`compute <compute>` command
* fp/grid = style name of this compute command
* group-ID = group ID for which grid cells to perform calculation on

**Examples:**


.. code-block:: SPARTA

   compute 1 fp/grid all
   dump 1 grid all 1000 dump.fp id c_1[1] c_1[2] c_1[3]

**Description:**

Define a computation that outputs, for each grid cell, which collision
model the :doc:`collide fp <collide>` style used in the cell on the
most recent timestep, and the values of its switching criterion.  This
shows where a hybrid simulation uses the Fokker-Planck model and where
it uses DSMC.

Only grid cells in the grid group specified by *group-ID* are included
in the calculations.  See the :doc:`group grid <group>` command for info
on how grid cells can be assigned to grid groups.

----------


**Output info:**

This compute calculates a per-grid array with 3 columns:

* 1 = model of the cell: 1 for Fokker-Planck, 0 for DSMC, -1 for a
  cell with fewer than 2 particles or not in the group
* 2 = dt / tau_c, the timestep divided by the mean collision time of
  the cell
* 3 = dx / lambda, the largest edge of the cell divided by the mean
  free path of the cell

The values are those of the last timestep on which collisions were
performed.  Before the first one of a run, and after the grid changed
since then (by load balancing, grid adaptation, or moving or ablating
surfaces), all cells output -1, 0, 0.  Columns 2 and 3 are 0 for cells
with fewer than 2 particles and cells not in the group.  A cell with
fewer particles than the *nmin* setting of :doc:`collide fp <collide>`
uses DSMC whatever its columns 2 and 3 are.

This compute performs calculations for all flavors of child grid cells
in the simulation, which includes unsplit, cut, split, and sub cells.
See `Section 6.8 <Section_howto.html#howto_8>`_ of the manual for
details of how SPARTA defines child, unsplit, split, and sub cells.
Split cells and cells inside closed surfaces contain no particles, so
their model is -1; the particles of a split cell are in its sub
cells.

The array can be accessed by any command that uses per-grid values
from a compute as input.  See `Section 6.4 <Section_howto.html#howto_4>`_
for an overview of SPARTA output options.

----------


**Restrictions:**

This compute requires the :doc:`collide fp <collide>` style, which is
not supported by the KOKKOS package.

**Related commands:**

:doc:`collide <collide>`, :doc:`dump grid <dump>`

**Default:** none
