# pimc_worm: path integral Monte Carlo with worm-type updates

A continuous-time path integral Monte Carlo code with worm-type updates for
sign-positive Bose-Hubbard and XXZ models, described in

> N. Sadoune and L. Pollet, *Efficient and scalable Path Integral Monte Carlo
> Simulations with worm-type updates for Bose-Hubbard and XXZ models*,
> SciPost Phys. Codebases 9 (2022), [doi:10.21468/SciPostPhysCodeb.9](https://doi.org/10.21468/SciPostPhysCodeb.9).

It is unrelated to the older worm code in [`../worms`](../worms).

## Provenance

Copied from <https://github.com/LodePollet/worm> at commit
`fb738408c5b1c52c0b2a27b614b0285e45b4c554` (2026-08-16). The sources in `src/`
of that repository are the `.cpp`, `.ipp` and `.hpp` files here (its
`lattice.hpp` as `test/lattice.hpp`); `tools/` and
`docs/reset_statistics_on_restore.md` are copied unchanged, `parameter_files/`
with the lattice named as ALPS does, and `test/` holds that repository's `test_mpi/` cases (parameter files and
exact-diagonalization references) without their build scripts; their
`compare.py` scripts are replaced by `test/ed_test.cpp`, and their parameter
files name the lattice as ALPS does (`LATTICE`, `L`, `W`, `H`) in place of
`Lx`, `Ly`, `Lz` and `pbcx`, `pbcy`, `pbcz`.

The upstream repository is licensed under the GPL-3.0. Its copyright holders,
Jonas Greitemann, Nicolas Sadoune and Lode Pollet, relicense the code here
under the MIT License of ALPS. Files added in ALPS in 2026 (`alps_lattice.hpp`,
`alps_input.hpp`, `random_streams.hpp`, `worm.instance.cpp`, `worm.dispatch.hpp` and the tests `test/*_test.cpp` and
`test/mpi_checkpoints.cmake`) are by Lode Pollet alone. Changes made for ALPS:

- MIT/SPDX file headers, and an MIT notice in the start-up banner
  (`copyright.hpp`), which prints the `pimc_worm` entry of the ALPS citation
  catalog (`CITATIONS.yaml`).
- `CMakeLists.txt` rewritten for the ALPS build: it links `ALPS::alps`, whose
  `alps::mcbase`, `alps::params` and accumulators are the ALPSCore ones the
  code was written for, instead of a separate ALPSCore installation.
- `[[maybe_unused]]` on parameters that some lattices or the uniform build
  do not read, so that the code compiles without warnings under
  `-Wall -Wextra`.
- `worm` and the diagram element are templates on `ZC`, the largest number
  of neighbors of a site (`docs/alps_lattice_design.md`, section 2.2):
  `worm.cpp`, `worm.update.cpp` and `worm.output.cpp` are now `worm.ipp`,
  `worm.update.ipp` and `worm.output.ipp`, instantiated in
  `worm.instance.cpp`, and the parameters, which do not depend on `ZC`, are
  defined in `worm.parameters.cpp`. `pimc_worm` chooses `ZC` at run
  time (`worm.dispatch.hpp`); a checkpoint records its `ZC`, and one of
  another `ZC` is refused.
- The lattice comes from the ALPS lattice library (`alps_lattice.hpp`), so
  one program, `pimc_worm`, runs every lattice, where worm built one program
  per lattice. worm's hand-written lattices are kept as the reference of
  `test/lattice_test.cpp` (`test/lattice.hpp`).
- A detailed-balance fix in `DELETEKINK` (`worm.update.ipp`): its acceptance
  ratio used the coordination number of the site the worm head leaves, where
  the reverse `INSERTKINK` picks the bond with 1/(coordination number of the
  site the head lands on). The two differ only with open boundaries or mixed
  coordination; there soft-core bosons were biased (5 % in the kinetic
  energy of an open four-site chain), periodic lattices were not affected.
- Per-rank random streams (`random_streams.hpp`): MPI rank k was seeded with
  `seed + k`, so it repeated the serial run with `seed + k`, and jobs with
  consecutive seeds shared their random numbers. Rank k > 0 now seeds the
  Mersenne twister from a `std::seed_seq` of (`seed`, k); rank 0 and serial
  runs are unchanged.
- Per-rank periodic checkpoints: the checkpoint written every `Nsave`
  updates went to the same file on every MPI rank, so ranks collided on the
  HDF5 file lock and runs aborted (4 of 10 four-rank runs with the default
  `Nsave`). Each rank now writes the file it also writes at the end,
  `job.clone.h5` on rank 0 and `job.clone.h5.<rank>` on the others.

## Building

`pimc_worm` is built with the ALPS applications when Eigen 3.3 or newer is
found, and `pimc_worm_mpi` as well when `ALPS_ENABLE_MPI=ON`. It takes its
lattice from the ALPS lattice library (`alps_lattice.hpp`): any lattice whose
sites have at most 12 neighbors. The number of neighbors sizes every diagram
element, so the program is compiled for 2, 3, 4, 6, 8 and 12 neighbors and
runs the smallest that holds the lattice (`worm.dispatch.hpp`). The lattice
is named as in ALPS, with `LATTICE`, `L` and, where the lattice has them, `W`
and `H`; an input that names no lattice is refused:

```ini
LATTICE = "triangular lattice"
L = 3
W = 3
```

worm's own names, `Lx`, `Ly`, `Lz` and `pbcx`, `pbcy`, `pbcz`, are refused,
and so are checkpoints of the programs that had them (`pimc_worm_chain`,
...). Open boundaries come with an open lattice of the library (`open chain
lattice`, `open square lattice`, `open simple cubic lattice`; `ladder` has
open rungs). worm's lattices are, in ALPS names: chain -> `chain lattice`,
square -> `square lattice`, cubic -> `simple cubic lattice`, ladder ->
`ladder`, triangular -> `triangular lattice`, honeycomb -> `honeycomb
lattice`. The library has no open triangular or honeycomb lattice and no
lattice open in some directions only (apart from `ladder`); these need a
`LATTICE_LIBRARY` of one's own.

The lattice library is found as in other ALPS programs, or through
`LATTICE_LIBRARY`; in a build tree, set `ALPS_XML_PATH` to
`src/alps/resources`. Sites are numbered as in the ALPS lattice, with the last
dimension running fastest, where worm's lattices ran x fastest, so per-site
output is ordered differently from worm's; the correlation functions are
indexed by cell displacements as below. ALPS's `honeycomb lattice` has the
primitive vectors `a1` and `a2` where worm's `honeycomb` had `a2` and
`a2 - a1`, so the two winding-number components differ from worm's, while
the lattices agree on an `L x L` torus. See
[docs/alps_lattice_design.md](docs/alps_lattice_design.md).

A `GRAPH` from the library, named by `GRAPH` or by `LATTICE`, is also taken.
It has no lattice directions, so `Winding_number_squared` and `Stiffness` are
not measured, as the start-up output says; every site needs at least one
bond.

The couplings can depend on the site and bond types of the lattice or graph:
`t_hop1` is the hopping of bonds of type 1, `U_on0` the interaction of sites
of type 0 (`t_hop#`, `V_nn#`, `U_on#`, `mu#`; `Jpm#`, `Jzz#`, `h#` for XXZ),
or with ALPS names `t1`, `U0`, and `t'` and `V'` for bond type 1. A type
without a value of its own takes the untyped one (`t_hop`, `t`), where ALPS's
`boson Hubbard` gives bond types from 1 on hopping 0: on ALPS's `ladder`,
whose rungs are bond type 1, `t = 1` alone gives `pimc_worm` hopping 1 on the
rungs where `worms` has none. A typed coupling given for some types needs
the untyped one given as well when other types have none of their own, rather
than leaving them `pimc_worm`'s defaults (`t_hop = 1`, `U_on = 4`, ...). The
start-up output lists the coupling of every type. A nonzero typed coupling
for a type the lattice does not have is refused (0, as in a generic `t' = 0`,
is accepted).

**Negative hopping.** A negative off-diagonal coupling (`t_hop < 0`, or
`Jpm < 0`, an antiferromagnetic exchange) would give negative weights. At
start-up every site gets a sign so that each bond with a negative coupling
joins sites of opposite sign and each bond with a positive one sites of
equal sign. The gauge transformation `b_i -> sign_i b_i` then makes every
coupling positive and leaves the spectrum, the energies, densities,
density correlations and windings unchanged; the off-diagonal estimators
(`Density_Matrix`, `Greenfun_*`) are measured with the factor
`sign_i sign_j` and so are those of the model as given. This works on any
lattice, with any mix of signs, as long as the couplings around every closed
loop of bonds have a positive product; otherwise (antiferromagnetic exchange
on the triangular lattice, on a triangle of a graph, or across a periodic
direction of odd length) there is a genuine sign problem, and the run is
refused.

**Disorder from a file.** `disorder_file` names a text file that sets the
couplings of single sites and bonds; everything it does not give keeps the
value of the parameters:

```
# site mu            a header: the couplings of the site lines below
site 0  0.71         site 0 gets mu = 0.71
site 5 -0.20
# bond i j t_hop V_nn
bond 0 1  0.9 0.1    the bond between sites 0 and 1
```

A `#` line whose first word is `site` or `bond` is a header naming, by
`pimc_worm`'s names (`U_on`, `mu`, `t_hop`, `V_nn`; `h`, `Jzz`, `Jpm`),
the couplings of the lines of that kind that follow (for `MODEL = "spin"`,
`Jpm = -Jxy`); other `#` lines are comments. Sites are counted from 0 in the order of `Density_Distribution`,
which is ALPS's numbering (vertex 1 of a `GRAPH` is site 0). A bond line sets the bond in
both directions; a bond between sites that are not neighbors, a coupling of
a site or bond given twice, an unknown coupling, a number that does not parse
(or is not finite), a line before its header and a file without site or bond
lines are refused, and so is a bond on a lattice so small that
two sites are joined twice. Negative hoppings from the file go through the
gauge above. The file is read once, when the run starts, and its text is
kept as the parameter `disorder`, in the checkpoint and in the output: a
restored run keeps its couplings when the file changes. With a file,
`Density_Matrix` and `DensDens_CorrFun` are averaged over translations (the
lattice no longer has that symmetry, and a start-up warning says so;
`DensDens_CorrFun` then sums over all pairs of sites, O(N^2) work every
`Nmeasure2` updates, so raise `Nmeasure2` on large lattices), and the
Green functions are not measured; energies, densities, `Density_Distribution`
and the winding numbers are measured as without a file.

**Correlation functions.** `Density_Matrix` and `DensDens_CorrFun` are
measured on lattices periodic in every direction, with any number of sites
in the unit cell. A pair of sites falls into the class `(b1, b2, r)`: the
positions `b1` and `b2` of its sites in their unit cells and the
displacement `r` of the second cell from the first, counted as the cells are,
`x` running fastest. The class is entry `(b1 * n_basis + b2) * n_cells + r`:
an `n_basis x n_basis` matrix of vectors over the `n_cells` cells, each entry
the average over the `n_cells` pairs of the class of `<b+_i b_j>` and of
`<n_i n_j>`. With one site per cell this is the vector over `r` of before.
For bosons `Density_Matrix` is `<b+_i b_j>`, so its same-site entries
(`b1 = b2`, `r = 0`) are the density `<n_i>`. For the spin model it is the
transverse spin correlation `2 <Sx_i Sx_j + Sy_i Sy_j>` =
`<S+_i S-_j + S-_i S+_j>`, the same-site entries included. Off the site
this is `2 <S+_i S-_j>`; on the site it is not the boson reading
`2 <S+_i S-_i>`, which exceeds it by `2 <Sz_i>`.
On a `GRAPH` and on lattices with an open direction (the open chain,
`ladder`) neither is measured, and a start-up warning says so.
`Density_Distribution`, the density of every site, is measured on every
lattice. The Green functions need one site per cell, periodic boundaries
in every direction and no disorder file; otherwise they are not measured.

| CMake option | Default | Effect |
|---|---|---|
| `PIMC_WORM_DSTRUC` | `LIST` | Diagram data structure: `AVL`, `LIST` or `LIST_STACK` |
| `PIMC_WORM_CWINDOW` | `OFF` | Canonical window for the Green's function: the particle number stays near `canonical`, which must then be given (≥ 0); without it a `canonical` ≥ 0 is refused. The tests in `test/BoseHubbard_Canonical` need it |
| `PIMC_WORM_MATSUBARA` | `OFF` | `G(k, omega_n)` and binned `G(k=0, tau)` measurements; `Nfreq > 0` stops with an error on a 3D lattice |
| `PIMC_WORM_DEBUG` | `OFF` | Check the configuration after every update |
| `PIMC_WORM_ED_TESTS` | `OFF` | Test the inputs of `test/*/parameter_files` against their exact diagonalization, about an hour (see Tests) |

## Running

```sh
pimc_worm parameter_files/BoseHubbard.ini
mpiexec -n 4 pimc_worm_mpi parameter_files/BoseHubbard.ini
```

A run resumes from its checkpoint with `pimc_worm job.clone.h5`;
`--reset-statistics` discards the measurements while keeping the restored
configuration. Results are written to `job.out.h5`.

With MPI, each rank checkpoints to its own file (`job.clone.h5` on rank 0,
`job.clone.h5.<rank>` on the others) and `mpiexec -n 4 pimc_worm_mpi
job.clone.h5` resumes every rank from its own. `sweeps` is the number of
sweeps of the whole job, summed over the ranks, as `alps::mcmpiadapter`
combines their progress.

### From pyalps, and with ALPS parameter names

`pimc_worm` also takes its input the way ALPS's other programs do
(`alps_input.hpp`), so the same runs can be driven from pyalps:

```python
files = pyalps.writeInputH5Files('parm', [{'LATTICE': 'square lattice', 'L': 4,
    'MODEL': 'boson Hubbard', 'T': 0.1, 't': 0.05, 'U': 1.0, 'mu': 0.5, 'Nmax': 2,
    'SWEEPS': 500000, 'runtimelimit': 600}])
pyalps.runApplication('pimc_worm', files)
data = pyalps.loadMeasurements(pyalps.getResultFiles(prefix='parm'), 'Stiffness')
```

- An HDF5 file whose `/parameters` group has no ALPSCore attributes, as
  `pyalps.writeInputH5Files` writes it, is an input file, not a checkpoint.
  `parm.taskN.in.h5` writes `parm.taskN.out.h5` and checkpoints to
  `parm.taskN.clone.h5`; values on the command line take precedence.
- The arguments `runApplication` adds are understood: `-T n` is
  `runtimelimit`, `--Tmin`/`--TMax` go to the MPI driver's schedule, and
  `--write-xml` is ignored. With `MPI=n`, run `pimc_worm_mpi`; the
  serial program refuses `--mpi` rather than run n copies writing the same
  files. XML input (`writeInputFiles`) is not read.
- The ALPS names are accepted in input files, `.ini` files and on the command
  line alike; giving both an ALPS name and the `pimc_worm` name it stands for
  is an error.

| ALPS | `pimc_worm` |
|---|---|
| `MODEL = "boson Hubbard"` | `model = "BoseHubbard"` |
| `T` | `beta` = 1/`T` |
| `t`, `t0`, `t1` or `t'`, ... | `t_hop`, `t_hop0`, `t_hop1`, ... |
| `V`, `V0`, `V1` or `V'`, ... | `V_nn`, `V_nn0`, `V_nn1`, ..., as for `t` |
| `U`, `U0`, ..., `mu`, `mu0`, ... | `U_on`, `U_on0`, ..., `mu`, `mu0`, ... |
| `Nmax` | `nmax` |
| `MODEL = "spin"` | `model = "XXZ"` |
| `Jz`, `Jz0`, `Jz1`, ... (default `J`, for type 1 `Jz'`, `J'`, `J1`) | `Jzz`, `Jzz0`, `Jzz1`, ..., as for `t` |
| `Jxy`, `Jxy0`, `Jxy1`, ... (default `J`, for type 1 `Jxy'`, `J'`, `J1`) | `Jpm` = -`Jxy`, `Jpm0`, `Jpm1`, ..., as for `t` |
| `h`, `h0`, ... | `h`, `h0`, ... |
| `local_S` (`1/2`, `1`, ...) | `nmax` = 2 `local_S` |
| `SWEEPS`, `THERMALIZATION`, `SEED` | `sweeps`, `thermalization`, `seed` |
| `LATTICE`, `GRAPH`, `L`, `W`, `H`, `LATTICE_LIBRARY` | read as ALPS reads them; `pimc_worm` has no names of its own for the lattice |

ALPS's `spin` model is `pimc_worm`'s XXZ model: its exchange term `Jxy (S+_i
S-_j + h.c.)/2` is XXZ's `-Jpm (S+_i S-_j + h.c.)/2`. An antiferromagnetic
`Jxy > 0` gives `Jpm < 0` (see "Negative hopping" above). `D`, `Gamma` and `K`
are refused unless 0; all sites have the spin `local_S` (a typed `local_S1`
only if equal to it), and `Nmax` is refused. A bond type from 1 on needs both
`Jz` and `Jxy` of its own, or neither. The spin names are read with `MODEL =
"spin"` only, and the boson Hubbard ones (`t`, `U`, ...) are then refused. A
model named by `MODEL` starts from ALPS's defaults (`U = mu = 0`; `J = h =
0`), not from `pimc_worm`'s (`U_on = 4`, `mu = 0.7`; `Jpm = Jzz = 1`, `h =
0.2`), except for `Nmax`, which ALPS leaves unbounded and `pimc_worm` sets to
10: with `U = 0`, give it. Couplings must be numbers; expressions such as
`-1/2` or `0.5*J`, which ALPS evaluates, are refused. A `pimc_worm` sweep is
one worm cycle, not a sweep over the lattice, and a run also ends after
`runtimelimit` seconds (default 60).

### The observables of ALPS's older `worm`

`pimc_worm` measures three observables under the names of ALPS's older
`worm`: `Energy` (= `Total_Energy`), `Density` (= `Number_of_particles` /
number of sites) and `Stiffness` = Σ_d ⟨W_d²⟩ / (d β). Here `W_d` is the
integer winding number in direction `d` and `d` the number of periodic
directions. `Stiffness` is the superfluid stiffness in two dimensions; multiply
it by L^(2-d) otherwise. The table gives the rest of `worm`'s observables in
terms of `pimc_worm`'s, with N the number of sites and S = `local_S`. An
average `⟨...⟩` is that of the observable.

| `worm` | `pimc_worm` |
|---|---|
| `Energy` | `Energy`, `Total_Energy` (`Kinetic_Energy` + `Potential_Energy`) |
| `Energy Density` | `Total_Energy` / N |
| `Density` | `Density` |
| `Density^2` | `Number_of_particles_squared` / N |
| `Compressibility` (from `worm_evaluate`) | β (⟨`Number_of_particles_squared`⟩ − ⟨`Number_of_particles`⟩²) / N |
| `Stiffness` | `Stiffness` |
| `Winding number^2` | `Winding_number_squared`: ⟨W_d²⟩ for each direction |
| `Local Density` | `Density_Distribution`, measured without `MEASURE[Local Density]` |
| `Density Correlations` | `DensDens_CorrFun`, measured without `MEASURE[Correlations]`; see below for the order |
| `Magnetization` (spin) | ⟨`Number_of_particles`⟩ − N S |
| `Magnetization Density` (spin) | ⟨`Density`⟩ − S |
| `Magnetization^2` (spin) | ⟨`Number_of_particles_squared`⟩ − 2 N S ⟨`Number_of_particles`⟩ + (N S)² |
| `Susceptibility` (spin) | β `Magnetization^2` / N; like `worm`'s, without subtracting `Magnetization`² |
| `Local Magnetization` (spin) | `Density_Distribution` |
| `Spin Correlations` (spin) | `DensDens_CorrFun` |

For `MODEL = "spin"`, `Number_of_particles` and `Density` count the bosons
n = Sz + S, but `Density_Distribution` and `DensDens_CorrFun` hold Sz itself:
they are `Local Magnetization` and `Spin Correlations` without a shift.

`Kinetic_Energy` and `Potential_Energy` are averages over imaginary time, and
`Total_Energy` and `Energy` are their sum. `Potential_Energy_slice` is the
potential energy of the time slice at τ = 0, the estimator `Potential_Energy`
used before; it estimates the same quantity and is kept as a cross-check.
`Number_of_particles`, `Density_Distribution` and `DensDens_CorrFun` are also
taken on the slice at τ = 0.

`worm` averages its correlations over ALPS's distance classes, the first
coordinate running slowest; `DensDens_CorrFun` averages over the same pairs on
a lattice with one site per cell, with x running fastest. On the L x L
`square lattice`, `worm`'s entry `x L + y` is `DensDens_CorrFun`'s entry
`x + L y`. On lattices with several sites per cell, see the correlation
functions above. With an open direction `pimc_worm` does not measure
`DensDens_CorrFun`, while `worm` does, over ALPS's classes of pairs. With an
open direction, `worm` also divides its `Stiffness` by the lattice dimension
instead of the number of periodic directions.

`pimc_worm` does not measure `worm`'s
`Sign` (it refuses models with a sign problem), `|Magnetization|`,
`Magnetization^4` and their densities, the staggered magnetization, the
checkerboard charge order, the structure factors, `Site Type Density`,
`Integrated Local Density Correlations`, `Local Density * Global Density`,
`Bond Type Stiffness`, `CBS Order`, `Chain density` (`CHAIN_KAPPA`), the
winding-number histogram of `USE_1D_STIFFNESS`, the update statistics
(`Statistics`, `Time interval`, ...) and the custom measurements
`MEASURE_AVERAGE[...]`, `MEASURE_LOCAL[...]`, `MEASURE_CORRELATIONS[...]` and
`MEASURE_STRUCTURE_FACTOR[...]`. A run asking for one of these stops with an
error; it accepts `MEASURE[Correlations]`, `MEASURE[Local Density]` and
`MEASURE[Local Magnetization]`, which it measures anyway, and any
`MEASURE[...] = false`. `Density_Matrix` and the Green functions have no counterpart
in `worm`, which refuses `MEASURE[Green Function]`.

These relations were checked by running `worm` and `pimc_worm` on the
same input. The inputs were the 4 x 4 `square lattice` with the boson
Hubbard model (t = 1, U = 4, μ = 1.5, `Nmax` = 3, T = 0.5) and with the
spin-1/2 XXZ model (`Jxy` = −1, `Jz` = 0.5, h = 0.3, T = 0.5). All entries
agree within 2σ, apart from one component of `worm`'s `Winding number^2` at
2.9σ, whose x and y components differ more than their error bars allow. The
compressibility, compared without error bars, agrees to 3%.

A checkpoint written before `Energy`, `Density`, `Stiffness` and
`Potential_Energy_slice` were added still resumes; they then hold only the
measurements made after the resume. In a checkpoint written before `Potential_Energy`,
`Total_Energy` and `Energy` averaged over imaginary time, they hold
measurements of the slice at τ = 0; the resumed run adds averages over
imaginary time to them. The mean stays right, but the error bar of the
mixture is not, so resume such a checkpoint with `--reset-statistics`.

A checkpoint of `pimc_worm_alps` written before it chose the number of
neighbors at run time does not record it and is refused; start such a run
anew.

[tutorials/mc-10-pimc-worm](../../../../tutorials/mc-10-pimc-worm) computes
the stiffness of the Bose-Hubbard model both ways.

## Tests

`test/lattice_test.cpp` checks that `alps_lattice` reproduces each of worm's
former hand-written lattices (`test/lattice.hpp`): the same bonds, the same winding increment of every
hop, neighbor tables that agree from both ends of a bond, and the same
relative numbering. `test/input_test.cpp` checks the pyalps input, the
ALPS parameter names and that worm's names of the lattice are refused, `test/random_streams_test.cpp` the random streams of
the MPI ranks. `test/open_chain_test.cpp` runs `pimc_worm` on a
soft-core Bose-Hubbard chain with open boundaries (`open chain lattice`) for
about 20 s and compares its energies and particle number with exact
diagonalization; sites with fewer
neighbors are where the `DELETEKINK` fix matters. `test/graph_test.cpp` runs
`pimc_worm` on a four-site `GRAPH` against exact diagonalization, once
with one coupling for all bonds and once with couplings by bond and site
type, saves its results and checkpoint, and checks that a resumed run keeps
the typed couplings and that impossible ones are refused. All five are registered
with CTest when `ALPS_BUILD_TESTING=ON`; with `ALPS_ENABLE_MPI=ON`,
`test/mpi_checkpoints.cmake` also runs `pimc_worm_mpi` on four ranks
with frequent checkpoints and requires one checkpoint file per rank:

```sh
ctest -R pimc_worm
```

Each directory in `test/` holds inputs (`parameter_files/`) and their exact
diagonalization (`ED_*/`). The inputs name their lattice as ALPS does
(`LATTICE`, `L`, `W`, `H`), and `test/ed_test.cpp` runs each with
`pimc_worm` and compares the energies and a few entries of
`Density_Matrix` and `DensDens_CorrFun` (the whole row of site 0 on the
honeycomb lattice) with the exact values. One input takes up to a quarter of an hour, all of
them about an hour, so these tests are built only with
`PIMC_WORM_ED_TESTS=ON` and carry the label `extensive`:

```sh
cmake -DPIMC_WORM_ED_TESTS=ON .
ctest -L pimc_worm -LE extensive   # without them
ctest -R pimc_worm_ed -j6          # only them
```

The inputs in `test/BoseHubbard_Canonical` run only in a build with
`PIMC_WORM_CWINDOW=ON`, and the others only in a build without it.

## Not yet integrated

The models stay in `model.hpp`: `MODEL` selects one of them, and ALPS's model
library is not read. The winding vectors still use Eigen
([docs/alps_lattice_design.md](docs/alps_lattice_design.md), section 6).
