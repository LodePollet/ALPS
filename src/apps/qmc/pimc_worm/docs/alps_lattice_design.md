# pimc_worm on ALPS lattices: design notes

Status: every step of section 6 is implemented (`alps_lattice.hpp`,
`test/lattice_test.cpp`; couplings by site and bond type, `UNISYS` removed,
section 3): one program, `pimc_worm` (and `pimc_worm_mpi`), runs every
lattice, without Eigen. The ALPS interfaces it names are those of ALPS 3.1.0.
Feedback from the ALPS developers:
the models (Bose-Hubbard, XXZ) stay hard-coded in `model.hpp`; the lattice
should come from the ALPS lattice library (`alps::graph_helper<>`).

## 1. What worm needs from a lattice

Before the port everything went through `lattice.hpp` (now `test/lattice.hpp`)
and was copied into flat tables in the `worm` constructor (`worm.ipp`, around
line 60); `alps_lattice.hpp` now provides the same:

| Worm quantity | In `lattice.hpp` | Used for |
|---|---|---|
| `Nsites`, `get_Nbonds()` | `lattice<DIM,N_BASIS>` | sizes, inhomogeneous parameter vectors |
| `nb[s][d]`, `-1` if absent | per-site map, direction `d < zcmax` | every update, `mAssoc` |
| `opposite_direction[s][d]` | `BondDirections` map | re-linking `mAssoc` on the neighbor |
| `bond_index[s][d]` | `BondIndices` map | non-uniform bond couplings |
| `zcmax` (compile time) | `LATTICE::zcmax` | size of `Element::mAssoc[ZC]` in every vertex |
| `winding_element[d]` | `directions()`, integer crystal vectors | `mWinding += w[d] * dn` in `INSERTKINK`/`DELETEKINK` |
| `get_Ls(i)` | `Lx, Ly, Lz` | `W^2 = mWinding^2 / L^2`, Matsubara k grid |
| `relNumbering(s1,s2)` | translation index, `N_BASIS == 1` only | density matrix, density-density, G(k, omega) |
| `pbcx/y/z`, `n_basis` | parameters | switch off correlation functions unless periodic in every direction (section 2.4) |

## 2. Mapping onto `alps::graph_helper<>`

Construction: `alps::graph_helper<> g(alps::make_deprecated_parameters(parameters));`
(`<alps/ngs/make_deprecated_parameters.hpp>` turns the ALPSCore `alps::params`
worm uses into the `alps::Parameters` the lattice library reads). The lattice is
then selected with the usual `LATTICE`, `L`, `W`, `H`, `LATTICE_LIBRARY`.

### 2.1 Neighbor tables, both directions

Build all three tables in one pass over the bonds, in bond-index order:

```
for each bond b = (s, t):
    ds = deg[s]++ ; dt = deg[t]++
    nb[s][ds] = t ; nb[t][dt] = s
    opposite_direction[s][ds] = dt ; opposite_direction[t][dt] = ds
    bond_index[s][ds] = bond_index[t][dt] = b
    winding[s][ds] = +bond_vector_relative(b) ; winding[t][dt] = -bond_vector_relative(b)
```

- The direction index is just the slot in the site's neighbor list; it no longer
  means "+x". Nothing in the updates relies on a geometric meaning except the
  winding, which gets its own per-(site, slot) table below.
- Open boundaries, depleted or irregular lattices give a smaller `deg[s]`; the
  remaining slots stay `-1`, as worm's pseudo-site already handles.
- The order is deterministic (bond index), so `mAssoc` slots in a checkpoint stay
  meaningful.
- Reject what worm cannot represent: two bonds between the same pair of sites
  (ALPS produces them for periodic extents of 1 or 2, where worm already
  throws) and self-loops. `linkdir` lookups (`nb[isite][zci] == adj_site`) assume
  uniqueness.

### 2.2 `zcmax` and the per-vertex `mAssoc[ZC]`

`ZC` must stay a compile-time constant: a runtime-sized `mAssoc` in every
`Element` would cost an allocation or indirection per vertex. Options:

- **A (chosen, December 2026):** template `Element`/`worm` on `ZC`,
  instantiate 2, 3, 4, 6, 8 and 12 and dispatch at run time to the smallest
  that holds the lattice's maximum degree; a larger degree stops with an
  error. One executable `pimc_worm` (and `pimc_worm_mpi`) replaces the
  per-lattice ones at the same run-time cost. Each `ZC` is instantiated in a
  translation unit of its own (`worm.instance.cpp`), so they compile in
  parallel; whether the build then takes longer than today's seven
  lattices is to be measured.
- B: one CMake option `PIMC_WORM_ZCMAX`, with a run-time check that the
  lattice's maximum degree fits. This is what `pimc_worm_alps` did before A.

A checkpoint stores `ZC` association slots per vertex (`worm.output.ipp`).
The dispatch picks the same `ZC` again on restore, since the checkpoint
carries the lattice. `load` reads the rows with the stride `ZC + 5`, so
`save` records `ZC` and `load` refuses a checkpoint of another `ZC`, and one
of `pimc_worm_alps` from before the dispatch (built for `ZC = 6`), which
does not record it.

### 2.3 Winding numbers

ALPS stores for every bond `bond_vector_relative`: the bond vector in lattice
(crystal) coordinates divided by the extent in that direction
(`latticegraph.h`). Summed over a closed world line it is the winding number
itself.

Step 1 uses instead the bond's displacement in whole cells: the difference of
the cell offsets of its ends plus the extent for each periodic boundary it
crosses (`boundary_crossing_t`). That is exactly worm's own gauge (zero for a
bond inside a cell), so the winding increments match worm's bond for bond and
the division by `L^2` stays. The points below apply if `bond_vector_relative`
is adopted later:

- `mWinding` becomes a run-time vector of doubles of length
  `g.dimension()`: bond vectors are not whole cells on the honeycomb
  lattice, so the integer `winding` of `alps_lattice.hpp` no longer holds
  them.
- `W_i^2 = mWinding_i^2`, without the division by `L_i^2`.
- The gauge differs from worm's for honeycomb (ALPS uses the basis-site
  positions, worm put the whole displacement on the inter-cell bonds). Both
  give the same integers for closed loops, and `measure()` is only called in
  the diagonal sector (`update()` loops until `worm_diag`), so results agree.
  Checkpoints written with the old gauge must not be resumed.
- Winding numbers and the superfluid stiffness need periodic boundaries along
  the Bravais vectors, not translation invariance: hopping and potential terms
  may break it (disorder, superlattices, traps) and the estimator stays valid.
  Gate it on the periodic directions only, never on homogeneity.
- Open directions have no wrapping bonds, so their winding is zero; measure
  only the periodic components and normalize the stiffness by their number.
  The `Stiffness` observable already does this; `Winding_number_squared`
  still has one entry per direction, zero for the open ones.
- A plain `GRAPH` without a lattice has no bond vectors: omit winding and
  stiffness there, measure everything else, and say so in one start-up line
  that names the reason ("no periodic lattice directions", not "no
  translation symmetry"), as `worms` does since #254. `alps_lattice` does
  this: a graph, named by `GRAPH` or by `LATTICE` as `graph_helper` decides,
  is one cell holding all sites, with dimension 0 and zero windings; the
  start-up output says that `Winding_number_squared` and `Stiffness` are not
  measured, and `test/graph_test.cpp` checks the energies and particle
  number on a 4-site graph against ED.
  A site without bonds is refused, since `INSERTKINK` must pick one of its
  bonds.
- The winding estimator no longer depends on uniform couplings: since
  `UNISYS` was removed it is always measured.

### 2.4 Distances and correlation functions

Implemented (December 2026) for lattices periodic in every direction, with
any number of sites in the unit cell. A pair of sites is classed by
`(b1, b2, r)`: their positions in the unit cell and the displacement of their
cells, `relNumbering` (x fastest). `Density_Matrix` and `DensDens_CorrFun`
are vectors indexed by `(b1 * n_basis + b2) * n_cells + r`, each entry the
average over the `n_cells` pairs of the class. With one site per cell this
is the former vector over `r`, bit-identical. The worm's density-matrix
estimator sums over all pairs already, so the basis needs only the factor
`n_basis`; `DensDens_CorrFun` takes its snapshot from the sites of one cell,
O(N n_basis) per measurement, and averages over all pairs, O(N^2), only with a
disorder file, where the cells are not equivalent. Checked against exact
diagonalization on ALPS's honeycomb `L = 2`, clean and with a disorder file.

This is not ALPS's `g.distance()`: ALPS puts the first direction slowest and
the basis pair innermost, `r * n_basis^2 + b1 * n_basis + b2`, and on open
directions or inhomogeneous lattices falls back to all N^2 site pairs. The
layout above was chosen instead, and neither correlation is measured on a
`GRAPH` or a lattice with an open direction (the open chain, `ladder`), with
a start-up warning; with a disorder file they are the translation average,
also with a warning. `G(k, omega_n)` keeps its `Lx * Ly` FFT and one site per
cell; on a 3D lattice `Nfreq > 0` stops with an error. `test/ed_test.cpp` reads the row `b1 = 0` against the exact
values per site.

## 3. `UNIFORM` and the coupling back into the model

Implemented (step 4): one code path. `UNISYS` and the CMake option
`PIMC_WORM_UNIFORM` are gone (`PIMC_WORM_UNIFORM=OFF` in a build cache stops
CMake with a message), and so is the hard-coded `user_set_params()` block.
The model gives occupation-number factors shared by all sites and bonds and
the couplings of each site and bond type (`model.hpp`); `worm` keeps one
coupling record per site (`site_c[s]`: interaction, field) and one per
neighbor slot (`bond_c[s][dir]`: diagonal, off-diagonal), so the updates read
a coupling by the same `[s][dir]` index as `nb`. The records sit in their own
arrays, not in the `nb` entries themselves: that would have changed every use
of `nb`, for at most the few percent of section 3.1. With one coupling for
all bonds the runs are bit-identical to the old `UNISYS` build (four fixed-seed
runs: Bose-Hubbard on square, honeycomb and an open chain, XXZ on square; the
same final configuration and measurements). `t_hop1`, `U_on0`, ... (ALPS: `t1`,
`t'`, `U0`, ...) give a type its own value, the untyped name is the default
(it must be given when typed values leave a type without one), a nonzero
typed value for a type the lattice does not have is refused, and a
negative off-diagonal coupling is gauged away where it can be (below). The translation-invariant estimators
are measured with typed couplings: ALPS's site and bond types are those of
the unit cell, so typed couplings keep the translation symmetry. With a
disorder file (step 5) the correlation functions are averaged over
translations and the Green functions are switched off (below).

Before, `UNISYS` decided three separate things at compile time:

1. **Where couplings come from:** scalars from the parameters, or per-site and
   per-bond vectors filled by `user_set_params()` from values hard-coded in
   `worm.cpp` (a placeholder).
2. **Speed:** with `UNISYS` the weights are precomputed tables
   (`bond_weight_diag[n][m]`), without it every weight is a virtual call.
   Measured today the difference is at most about 5 % (section 3.1).
3. **Which measurements exist:** the translation-invariant ones only with `UNISYS`.

Proposal (all five items are implemented):

- **Couplings indexed by ALPS site and bond types.** The model stays hard-coded,
  but each coupling has a value per type: `t_hop`, `V_nn`, `Jxy`, `Jzz` per bond
  type, `U_on`, `mu`, `h` per site type, read as `t_hop0`, `t_hop1`, ... with the
  untyped name as default (the ALPS `t#`/`J#` convention). `g.site_type(s)` and
  `g.bond_type(b)` are the coupling from lattice to model.
- **Precomputed tables per type:** `site_weight_diag[stype][n]`,
  `bond_weight_diag[btype][n][m]`, and the off-diagonal ones. Same cost as
  `UNISYS` now (one extra index), so the compile-time flag can go. A uniform
  system is the one-type case; ladders (ALPS's `ladder` already gives legs and
  rungs different bond types), anisotropic and superlattice models come for free.
- **Disorder:** ALPS `DISORDER` gives every site/bond its own inhomogeneous
  type, but no values. Random on-site potentials need a value source: a
  per-site/per-bond file (HDF5 or text) named by a parameter, replacing the
  hard-coded `user_set_params()` block. Rather than full tables per site
  (`Nsites * (nmax+1)`), store coefficients per site and bond and keep the
  occupation factors in shared tables (section 3.1). Implemented as the text
  file `disorder_file` (section 7), which overrides `site_c` and `bond_c`.
- **Measurements gated at run time:** `Density_Matrix` and
  `DensDens_CorrFun` need periodic boundaries in every direction (section
  2.4) and are averaged over translations with a disorder file; `G(k, omega_n)`
  also needs one site per cell and no disorder file; energies and densities
  (now `Density_Distribution` on every lattice) stay on, and winding and stiffness stay on whenever the lattice has periodic
  directions (section 2.3).
- **Sign check:** the weights are used as probabilities. `XXZ` returns
  `0.5 * Jpm * ...` and Bose-Hubbard `t * ...` unchanged, so a negative
  off-diagonal coupling silently produces negative weights. On ALPS lattices
  (frustrated ones included) check at start-up: off-diagonal couplings must be
  sign-free, i.e. ferromagnetic `Jxy`/positive `t`, or the lattice bipartite
  (`g.is_bipartite()`, `g.parity(s)`) so the sign can be gauged away.
  Implemented in `worm::set_gauge` for every lattice, not only ALPS's, and
  more generally than bipartiteness: a breadth-first search signs the sites
  so that `sign_i sign_j` is the sign of each bond's coupling, which exists
  exactly when every closed loop of bonds has a positive product of
  couplings (mixed ferro- and antiferromagnetic bonds included); otherwise
  the run is refused. Off-diagonal estimators carry `sign_head sign_tail`.
  Checked against ED: a mixed-sign spin-1 kite, the spin-1/2 Heisenberg
  chain with its alternating density matrix; the frustrated kite is refused.

### 3.1 What non-uniform couplings cost (measured December 2026)

`UNISYS` was introduced because non-uniform couplings used to be much slower,
especially on large lattices. On current hardware the gap is small and does
not grow with the lattice.

Method: `pimc_worm_square` built as usual and a second time without
`-DUNISYS` (same flags otherwise); Bose-Hubbard, `nmax = 2`, `t = 1`, `U = 4`,
`mu = 0.7`, `V = 0` (the values hard-coded in `user_set_params()`), the same
seed, and `Nmeasure2` set huge so the `UNISYS`-only correlation measurements
do not run. Both builds follow the same Markov chain, so equal work means
equal sweeps. Apple M1 Pro (12 MB L2), one run per entry.

| Lattice | beta | Run | Uniform | Non-uniform | Slower by |
|---|---|---|---|---|---|
| 16x16 | 2 | 1e5 sweeps | 112.3 s | 116.1 s | 3.4 % |
| 64x64 | 2 | 5000 sweeps | 90.3 s | 93.6 s | 3.7 % |
| 256x256 | 1 | 300 s | 3838 sweeps | 3640 sweeps | 5.4 % |
| 512x512 | 1 | 300 s | 776 sweeps | 776 sweeps | < 0.2 % |

At 256x256 and 512x512 the processes use about 150 MB and 590 MB, far beyond
the cache, as are the coupling arrays themselves (about 6 and 25 MB at
512x512). The extra reads of `U_on[s]`, `mu[s]`, `t_hop[b]`, `V_nn[b]` are a
few cache misses on top of the many the update already makes in the diagram,
in both builds.

Limits: the 512x512 runs had not reached equilibrium (the kinetic energy was
still falling); differences of a few percent are within run-to-run variation;
one model only; and a cluster node with one process per core has less cache
and memory bandwidth per process than the M1 Pro. One 512x512 pair on the
production machine would settle the last point. Why the gap was once large
is not known; the non-uniform code path in the 2022 history is the same
design (virtual calls and per-site vectors).

Consequence for section 3: one code path, no compile-time switch, with the
layout chosen so that a coupling never costs a cache line of its own:

- **Bond couplings** (t_b and V_b, or the bond type) sit in the neighbor-table
  entry next to the neighbor's index and the bond index, which the update
  reads anyway.
- **Site couplings** (U_s, mu_s) sit together in one small record per site.
- **Occupation factors** (sqrt((n+1) m) and the like, n(n-1)/2) are small
  tables shared by all sites and bonds and stay in cache. A weight is then a
  coefficient times a table entry: `t_b * f(n1, n2, m1, m2)`,
  `U_s * n(n-1)/2 - mu_s * n`, `V_b * n * m`.

A uniform system is the one-type case of the same code: same cache lines as
now plus one multiplication. A disordered system reads nothing extra.

## 4. Parameters and build

- The lattice is named only with ALPS names (decided December 2026):
  `LATTICE` (or `GRAPH`), `L`, `W`, `H`, with the boundary conditions of the
  lattice description. `Lx, Ly, Lz, pbcx, pbcy, pbcz` stop with an error that
  names the replacement; worm's names stay for the couplings and run control.
  There is no default lattice: `pimc_worm_alps` ran a 4-site
  `chain lattice` when an input named none, and a checkpoint of a
  per-lattice program, which carries no `LATTICE`, would have resumed on it,
  so both are refused. Done (step 2.4). Worm's lattices are, in ALPS names: `chain` -> `chain lattice`
  (`open chain lattice`), `square` -> `square lattice` (`open square
  lattice`), `cubic` -> `simple cubic lattice` (`open simple cubic lattice`),
  `ladder` -> `ladder`, `triangular` -> `triangular lattice`, `honeycomb` ->
  `honeycomb lattice` (another torus for `L != W`, section 5a).
- The shipped library has no open triangular or honeycomb lattice and no
  lattice open in some directions only (apart from `ladder`); these need a
  `LATTICE_LIBRARY` file. No test input uses them.
- `PIMC_WORM_LATTICES` disappears, as `PIMC_WORM_UNIFORM` has (done); Eigen
  is no longer required (done, step 2.5).
- The test parameter files are rewritten accordingly (done).

## 5. Validation

1. A unit test that builds each of worm's six lattices and the ALPS
   counterpart and checks that the edge sets agree up to relabeling, and that
   winding increments agree on closed loops. This settles the honeycomb and
   triangular geometries before any physics runs.
2. Bit-for-bit comparison with the current code is lost once the neighbor
   order changes (the updates draw directions at random). Use the ED
   benchmarks in `test/` for all four test cases and all six lattices.
3. New cases the port enables: a two-type ladder and a disordered chain
   against ED. Open boundaries are covered: `test/open_chain_test.cpp` runs
   an open soft-core chain against ED.

## 5a. What step 1 found

- ALPS numbers cells with the last dimension running fastest; worm runs x
  fastest. The adapter keeps ALPS's site numbering and computes
  `relNumbering` from cell offsets, so the correlation functions are indexed
  as before, while per-site output (`Density_Distribution`) comes in ALPS order.
- ALPS's `honeycomb lattice` uses the primitive vectors `a1`, `a2`; worm's
  `honeycomb` uses `a2` and `a2 - a1`. On an `L x L` torus they are the same
  lattice (a worm cell `(x, y)` is the ALPS cell `(-y, x + y)`), but the two
  winding components are taken along different vectors. For `L != W` the tori
  differ.
- The other five lattices agree with ALPS's `chain lattice`, `square lattice`,
  `simple cubic lattice`, `ladder` and `triangular lattice`, including the open
  variants of chain and square.
- `pimc_worm` runs the smallest of `ZC` = 2, 3, 4, 6, 8, 12 that holds
  the lattice (`worm.dispatch.hpp`); a lattice with more than 12 neighbors of
  a site is refused at start-up.

## 5b. Succeeding `worms`

The older worm code in `src/apps/qmc/worms` has no maintainer: its author has
left the collaboration, and only `pimc_worm` is to be maintained. The plan,
stated in the discussion of ALPSim/ALPS#254 (winding numbers on `GRAPH`
lattices, issue #43, merged in November 2026), is to deprecate `worms` once
`pimc_worm` takes its inputs, accepting small fixes to `worms` until then.
`pimc_worm` can in principle simulate every model `worms` reasonably can; what
it must provide before the switch:

- Any ALPS lattice, including a plain `GRAPH`, with the winding behaviour of
  section 2.3 (and the start-up note), tested. Done for `pimc_worm_alps`,
  as `worms` does since #254.
- Couplings by bond and site type with the ALPS names (`t#`, `V#`, `U`, `mu`,
  ...), where an unset type falls back to the untyped value rather than to
  zero. ALPS's `boson Hubbard` defaults unset `t#` to zero, which on
  `honeycomb lattice` (three bond types) silently gives `t1 = t2 = 0`.
  Done for `pimc_worm_alps` (`t#`, `t'`, `V#`, `V'`, `U#`, `mu#`), tested on a
  typed graph against ED, and for ALPS's `spin` model as XXZ (`J#`, `Jz#`,
  `Jxy#`, `J'`, `h#`, `local_S`), antiferromagnetic `Jxy` through the gauge.
- Inhomogeneous and disordered couplings (section 3). Done through
  `disorder_file`; `worms`'s route, coupling expressions in the site
  coordinates `x`, `y`, `z` with ALPS `DISORDER`, is not supported.
- The measurements `worms` reports (energies, densities, correlations,
  winding and stiffness), with names mapped in the docs. Done: the README
  maps each `worms` observable to `pimc_worm`'s, with the index order of the
  correlations and the Sz convention of the spin model. It lists what
  `pimc_worm` does not measure. The mapping was checked by running both codes
  on a 4 x 4 boson Hubbard and a spin-1/2 XXZ model. `worms` has no Green's
  function to match: it refuses `MEASURE[Green Function]` since #366, having
  no working estimator; `pimc_worm`'s density matrix goes beyond it.
- ED benchmarks at a temperature that matches the reference: the honeycomb
  2x2 reference is a ground-state value and needs `beta >= 60` (at
  `beta = 20` both codes sit 3-5 sigma off in the same direction, N = 7.016).
  Done: an independent finite-temperature ED of the grand-canonical
  reference (t = 1, U = 5, mu = 0, nmax = 4) gives the ground state
  E = -12.44487 with N = 7. At beta = 20, E = -12.44107 and N = 7.0172,
  because the N = 8 sector lies only 0.20 above. At beta = 60 the values are
  those of the ground state to 1e-5. So the codes were right and the
  temperature of the test was wrong. `pimc_worm` agrees at beta = 60 with the
  ground state (four runs, native and ALPS names: E = -12.463(36), N = 7)
  and at beta = 20 with the thermal values (E = -12.481(40),
  N = 7.0166(11)). The test input `BoseHubbard_GrandCanonical/honeycomb.ini`
  now runs at beta = 60. The autocorrelation times are longer at beta = 60,
  so it runs twice the sweeps, about 5 minutes. At beta = 20, `compare.py`
  failed five checks there (`Ekin` at 3 sigma). At beta = 60 the energies
  pass, and `DensDens_CorrFun` and `Density_Matrix` have chi^2/n between 0.3
  and 1.7 in each of four runs. A single entry of the eight can still fall
  just beyond 2 sigma in one run. On `honeycomb
  lattice`, `worms` needs `t1` and `t2` as well as `t`; with `t` alone it
  simulates four isolated dimers (N = 4, E = -4). Its runs with every hopping
  given agree within 2.2 sigma, but they reached only a few percent of their
  sweeps in 15 minutes, so they carry little weight. The same check on all
  20 references: an ED of each reproduces its ground-state energy to 5e-5.
  Grand-canonical chain, cubic, ladder, square and triangular, and XXZ
  spin-1/2 honeycomb, were also too warm at beta = 20. There `pimc_worm` sat
  on the thermal value, up to 7 sigma from the reference in N (cubic) and
  3.4 sigma in E (XXZ honeycomb). These now run at beta = 40, where the
  thermal shift is below 0.15 of the error bar, with `runtimelimit = 600`.
  At beta = 40, N agrees with the ground state within 1.7 sigma in all six.
  The canonical references are safe at beta = 20; the gap within one N is
  large. Failures that remain have other causes and are open:
  - The canonical tests need `PIMC_WORM_CWINDOW=ON`. Without it `canonical`
    was ignored, and the run was grand-canonical at the input's `mu`. A build
    without the window now refuses `canonical >= 0`. The XXZ ladder, which
    had `canonical = 8` and always ran grand-canonical, now says so
    (`canonical = -1`). Its ground state at h = 0 has N = 8, so the reference
    holds; as grand-canonical it needs beta = 40, like the six above.
  - The XXZ honeycomb measured the correlations only five times
    (`Nmeasure2 = 1000000` with 5e6 sweeps), so their error bars meant
    nothing. It now measures them every 200 sweeps. The ladder measures none,
    because its rungs are open, whatever its `Nmeasure2`.
  - The same-site entry of `Density_Matrix` was low wherever sites reach
    `nmax`. It is `<n>`, the reference's value. The estimator averages two
    orientations of the worm: `b+ b`, and `b b+` weighted by `n/(n+1)`. Each
    counted half. At `n = nmax` only `b+ b` exists, so half of that
    contribution was lost, and the entry came out as
    `<n> - (nmax/2) P(n = nmax)`. An ED of `P(n = nmax)` predicts 1.43161 on
    the grand-canonical square and 1.32461 on triangular. `pimc_worm` gave
    1.43111(171) and 1.32572(183) there, against `<n>` = 1.44437 and 1.33333.
    Now the orientation that exists alone at either end counts in full. The
    same runs then give 1.44456(183) and 1.33539(187).
    The spin model has its own branch, which counts every same-site worm as
    1/2. That gives `<S+S- + S-S+>`, with no such edge problem. With the
    off-site entries it makes the spin `Density_Matrix` the transverse spin
    correlation `2 <Sx_i Sx_j + Sy_i Sy_j>` throughout, the convention kept
    and documented in the README. The boson reading `<S+_i S-_j>` would
    differ on the same site by `2 <Sz>`.
    `test/open_chain_test.cpp` checks the bosons on a periodic chain where
    `P(n = nmax)` = 0.40, where the old code gave 0.926 against 1.325.
    The off-site entries were right. The XXZ entries that looked 1% high
    were noise. With the error taken from the scatter between seeds, they
    agree with ED within 1.7 sigma on the spin-1 chain (six seeds) and
    within 1 sigma on honeycomb (five, `Nmeasure2 = 200`). On triangular
    the same-site entry of four seeds was 0.99920(26) against 1, 3.1 sigma.
    Sixteen more give 1.00002(16), with every off-site class within
    0.4 sigma, and all twenty give 0.99985(14), within 1.0 sigma. The error
    bars of single runs match the scatter between seeds (0.00072 against
    0.00063). So the first four were a fluctuation.
  - The potential energy of the grand-canonical square (beta = 40) was
    13.78(16) against 14.297, 3.2 sigma low, in the runs with the input's
    seed. It is not a bias. Eight other seeds give 14.326(43), with their
    scatter 0.7 of the reported error bar. The input's seed stays low for
    its first million sweeps and then comes back: 13.86(20) over 0.6M
    sweeps, 14.04(11) over 2.4M. `Potential_Energy` is the energy of the
    single time slice at tau = 0, which a run of 1.2M sweeps cannot always
    average well. The average over all of imaginary time, `Epot_tot`, which
    `test_conf` checks against a full recount, gives 14.2961(111) on that
    seed, and its scatter over five seeds (0.011) matches its error bar.
    That is 15 times smaller than the slice's error bar, and it shows no
    excursion. `Potential_Energy`, `Total_Energy` and `Energy` now use
    `Epot_tot`. The slice is kept as `Potential_Energy_slice`: there are cases
    where it is not the worse estimator.

## 6. Suggested order

1. Lattice adapter: build `nb`, `opposite_direction`, `bond_index`, winding
   table and distances from `graph_helper`, behind worm's current interface;
   keep `UNISYS` and one `ZC` per build. Validate (5.1, 5.2).
2. `ZC` dispatch, one executable (2.2 A), in five commits, the per-lattice
   programs kept until the ALPS path passes every test:
   1. Template `Element`, the diagram and `worm` on `ZC`, the per-lattice
      programs using `worm<LATTICE::zcmax>`; `define_parameters` and
      `code_name` leave the template, as they run before `ZC` is known. The
      seven programs give bit-identical results for the same seed, and the
      `AVL`, `LIST_STACK`, `CWINDOW`, `MATSUBARA` and `DEBUG` builds compile.
      Done: 15 seeded runs on the seven programs (Bose-Hubbard and XXZ on
      every lattice) give identical results.
   2. Run-time dispatch in `pimc_worm_alps`, through one helper shared by the
      serial and MPI drivers and the tests; `PIMC_WORM_ZCMAX` goes. `load`
      refuses a checkpoint whose rows were written with another `ZC`.
      Done: `worm.dispatch.hpp`, one object per `ZC`; the 15 seeded runs
      are again identical, with square at `ZC = 4` and honeycomb at 3 in
      `pimc_worm_alps`.
   3. All ED inputs on ALPS lattices (`test/ed_test.cpp`): the cubic inputs
      become `open simple cubic lattice`, `open_chain_test` uses
      `open chain lattice`, an explicit flag per input says whether
      correlations are measured, and honeycomb maps its reference entries
      with the cell map of `lattice_test` (worm (x, y) is ALPS (-y, x + y));
      `relNumbering` keeps the x-fastest order, so no reference is
      regenerated. One lattice is timed before and after.
      Done: the inputs name ALPS lattices, and the ED tests and
      `open_chain_test` run `pimc_worm_alps`. All 20 ED inputs pass. On the
      honeycomb lattice sites 0, 1 and N/2 cannot tell the cell map from the
      identity, so its whole row is compared. The square Bose-Hubbard input
      takes 200 s on `pimc_worm_alps` against 197 s on `pimc_worm_square`
      (300000 sweeps).
   4. Switch over to `pimc_worm` and `pimc_worm_mpi`: the per-lattice
      programs and `PIMC_WORM_LATTICES` go, `lattice.hpp` moves to `test/` as
      the independent reference of `lattice_test` (the ED tests do not check
      windings), and the inputs, tests, README, tutorials and CHANGELOG use
      the ALPS names (section 4).
      Done: `Lx` ... `pbcz` are refused, also in the parameters of a
      checkpoint of a per-lattice program, and so is an input without
      `LATTICE` or `GRAPH`. Seeded runs of `pimc_worm` on the square and
      honeycomb lattices are identical to those of `pimc_worm_alps`, and the
      tutorial's stiffness scan agrees with `worm` within 1.3 sigma.
   5. Eigen is dropped: the winding vector becomes three integers.
      Done: `winding` in `alps_lattice.hpp`, three integers, also in
      `test/lattice.hpp`; checkpoints keep storing it as doubles, so those
      written before still resume.
3. Correlation functions by basis pair and cell displacement; update
   `compare.py`. Done (section 2.4).
4. Type-indexed coupling tables; remove `UNISYS`. Done.
5. Disorder input from a file. Done (`disorder.hpp`, README).

## 7. Open questions

- Both name sets are kept for the model and the run: `alps_input.hpp`
  translates the ALPS names (`T`, `t`, `U`, ...) to `pimc_worm`'s (`beta`,
  `t_hop`, `U_on`, ...) before the parameters are defined, so `.ini` files
  keep working and pyalps input runs too. The lattice will be named with ALPS
  names only, once there is one executable (section 4). ALPS's `spin` model is XXZ with `Jzz = Jz`, `Jpm = -Jxy`
  (its exchange term is `Jxy (S+S- + h.c.)/2`), the same field sign
  (`-h Sz`) and `nmax = 2 local_S`, checked against ED for spin 1 on a typed
  graph. An antiferromagnetic `Jxy` is taken through the gauge of section 3
  (sign check); `D`, `Gamma` and `K` are refused unless 0.
- ALPS 3.1 reads parameter files for its applications through one reader,
  `alps/parameter_input.hpp` (`read_params_file`: HDF5 `/parameters` or
  parameter text). Should `alps_input.hpp` use it instead of detecting
  pyalps input files itself?
- Format of the disorder file: text, with `# site ...` and `# bond i j ...`
  headers naming the columns by `pimc_worm`'s coupling names, then
  `site s values` and `bond i j values` lines; what the file does not give
  keeps the parameters' value. The text is copied into the parameter
  `disorder` at the start, so checkpoints and output carry the realization.
  Checked against ED on the typed kite, per site.
- `ZC` dispatch (A) or a single compile option (B)? Decided: A (section 2.2).
- Single-reference `DensDens_CorrFun` or an average over pairs? Decided: the
  snapshot from the sites of one cell on clean lattices, the average over all
  pairs with a disorder file (section 2.4).
