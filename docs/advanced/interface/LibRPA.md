# LibRPA exports with SOC and magnetic symmetry

The LCAO RI exporter writes the ABACUS states and auxiliary-basis data needed
by a compatible LibRPA reader. The reader constructs orbital and k-space
rotation matrices from the spatial operations, lattice, atomic coordinates,
and basis-shell conventions; no `symrot_*` sidecar files are part of this
interface.
Enabling an export does not certify symmetry equivalence of a downstream
RPA/GW calculation.

## Producer settings

For an otherwise complete, converged LCAO SOC input, the relevant settings are:

```text
basis_type                  lcao
nspin                       4
lspinorb                    1
symmetry                    1
rpa                         1
out_ri_cv                   1
out_wfc_lcao                1
out_mat_xc                  1
out_librpa_reader_version   1
```

Set the intended magnetic moments in `STRU`. With `symmetry=1`, an all-zero
initial magnetic configuration stays zero; it is not automatically replaced
by nonzero starting moments. A nonmagnetic SOC system uses a grey group,
whereas an ordered magnetic system uses the operations preserving that
configuration, possibly combined with time reversal. For an on/off comparison,
use a common converged density and keep the structure, basis, k mesh and
numerical thresholds fixed.

Set `rpa_cal_exx 0` when exporting LibRPA inputs for GW/QSGW without needing
ABACUS's post-SCF `rpa_lcao_exx` / `Etot_without_rpa` energy. The default is
`rpa_cal_exx 1`, which preserves legacy RPA energy output and is automatically
forced on if `ABACUS_DUMP_EXX_AO` is set.

## Common symmetry operation block in `stru_out`

The existing physical lattice/position units and spatial `row` convention
are retained. After the atom records, symmetry-enabled output contains:

```text
N row
<9 integer rotation entries and 3 fractional translations, repeated N times>
```

The same spatial-operation format is used for scalar space groups and for the
spatial part of a magnetic group. Magnetic operations are written after the
unitary operations in the same 12-field rows. For `nspin=4`, the producer then
appends an explicit `spin_symmetry <grey_group> <spin_source>` block. Each row
contains an antiunitary flag and, when `spin_source=1`, the eight real and
imaginary components of the corresponding SU(2) spin rotation. This keeps the
spatial block compatible with scalar and magnetic groups while giving a SOC-
aware LibRPA reader the complete operation table. Readers that do not consume
the optional spin block can stop after the spatial rows.

## Optional periodic Hartree files for scalar and collinear QSGW

For a small 3D or 2D-supercell LCAO calculation built with LibRI, use a fresh output directory,
a single charge grid and a full unshifted mesh containing Gamma. For example,
add these settings to a scalar SCF input (using `exx_ewald_dimension 2` for strict-2D GW).

```text
basis_type                  lcao
nspin                       1
symmetry                   -1
gamma_only                  0
kpar                        1
rpa                         1
out_librpa_reader_version   1
exx_ewald_dimension         3   # or 2 for strict-2D GW
out_librpa_hartree          1
```

When `exx_ewald_dimension` is `2`, the exporter still writes the bare 3D periodic
supercell Gamma metric without `G=0`, matching ABACUS's periodic DFT Hartree potential
(equivalent up to a constant potential shift to open-boundary 2D Hartree for neutral,
zero-dipole symmetric slabs; polar slabs with a net out-of-plane dipole remain outside
this scope).

The default is off. The exporter also supports collinear `nspin=2`.
The one-pool condition applies at export. LCAO solvers with temporary
diagonalization pools restore the full grid before this check.
Use a different directory for each MPI layout or basis choice. Disabling
the switch leaves files from previous runs in place. The native AO output
`out_mat_h_vh` is independent of this switch.

The additional files use the existing reader-v1 layouts. The exporter saves
the fitted coefficients before folding physical lattice translations onto
the Born–von Karman mesh. For the active fit it writes exactly one
`v1_coulomb_hartree_iq_<iq>_rank0.dat` at the one-based Gamma index.
The metric sums the Fourier products of the same auxiliary functions with
weight `4*pi/(volume*|G|^2)` in Hartree units on the charge grid, omitting
G=0. Every rank holds a dense real matrix. The work scales as the number
of plane waves times the square of the active auxiliary dimension.

| LibRPA setting | Full basis | Shrunk active basis |
| --- | --- | --- |
| `prefix_lri_coeff_hartree` | `v1_Cs_hartree_data_` | `v1_Cs_hartree_shrinked_data_` |
| `prefix_coul_hartree` | `v1_coulomb_hartree_iq_` | `v1_coulomb_hartree_iq_` |

With shrink enabled, the exporter also keeps the parent physical coefficients.
Pair the active metric with the active coefficients. Set the ordinary v1
prefixes `prefix_lri_coeff_shrink = v1_Cs_shrinked_data_` and
`prefix_shrink_sinvS = v1_shrink_sinvS_` in a compatible LibRPA driver.
Keep the ordinary folded Cs and full and cut Coulomb files for GW.

For a small deterministic case, run the unmodified producer and both switch
settings with identical inputs and MPI layout. Pass the three output directories
to the regression checker. An optional `--reference` on the enabled run checks
a matched independent Hartree dataset across rank layouts.

```bash
python3 tests/integrate/tools/check_librpa_hartree.py off/OUT.librpa --baseline base/OUT.librpa --off
python3 tests/integrate/tools/check_librpa_hartree.py on/OUT.librpa --baseline base/OUT.librpa
```

## Native AO Hartree reference

For a scalar or collinear LCAO calculation on a single charge grid,
`out_mat_h_vh 1` writes the grid-integrated AO Hartree operator in Ry.
The SCF output directory contains `vh1_nao.csr` and, for two spins,
`vh2_nao.csr`. The dense files follow the existing `vhkk<k>_nao.txt`
naming convention with `s1` and `s2` suffixes on the k index for two spins.
The total charge generates the same Hartree potential for both spins.
The Fourier convention is `V(k) = sum_R exp(+2 pi i k.R) V(R)` for reduced k.
The CSR writer keeps its existing sparsity threshold. The dedicated LibRPA
coefficients and auxiliary metric are independent of these native files.

For a small full-mesh SCF run with the LibRPA sampling file, check the
Fourier sum with the following command. Append `--nspin 2` for both spin files.

```bash
python3 tests/integrate/tools/check_native_hartree.py OUT.example OUT.librpa/bz_sampling_out
```

## CPU parallelism for the shrunk auxiliary basis

For a v1 export with a shrunk basis, ABACUS Fourier transforms the small–small
and small–full overlaps and writes the projection `S_ss(q)^+ S_sf(q)` to
`v1_shrink_sinvS_<rank>.txt`. The pseudoinverse uses the existing relative
eigenvalue cutoff. Repeated Cartesian coordinates share one transformed
matrix and one inverse. Each input index retains its own record and weight.
The legacy text writer shares this calculation and keeps its one-based
rank suffix. The v1 binary writer uses a zero-based rank suffix.

Set `OMP_NUM_THREADS` to the CPU cores assigned to each MPI rank. The transform
splits work across q points and matrix tiles. At a single Gamma point, cells
with at least four atoms distribute atom pairs across threads. Independent
inversions run concurrently when their estimated workspaces fit the parallel
budget. If OpenMP supplies fewer threads than requested, those threads
handle all tasks, including when the runtime serializes the region.
A single q point has only one inversion. Each MPI rank still holds the
complete reciprocal-space matrices.

For many q points, use single-threaded BLAS to avoid oversubscription.
Use `MKL_NUM_THREADS=1` with MKL or `OPENBLAS_NUM_THREADS=1` with a
pthreads build of OpenBLAS. For an OpenMP build of OpenBLAS, set
`OMP_MAX_ACTIVE_LEVELS=1` to prevent nested parallel regions.

## Optional auxiliary-overlap diagnostic

To inspect the active, shrunk auxiliary basis, also set:

```text
shrink_abfs_pca_thr          1e-6
out_librpa_abf_overlap       1
```

The threshold is an example, not a convergence recommendation. The option
requires `rpa=1`, reader version `1`, and a nonnegative shrink threshold.
It writes `v1_abf_overlap_active_iq_<iq>.dat` in the same active auxiliary
basis as the associated Coulomb matrices. It does not export the full
unshrunk overlap. Dense matrices can require substantial memory and disk.

From the ABACUS source tree, inspect a completed export with:

```bash
python3 tools/analyze_librpa_abf_overlap.py /path/to/export
python3 tools/test_analyze_librpa_abf_overlap.py
```

The analyzer checks metadata and matrix properties. The writer rejects
duplicate MPI contributors for present `(I,J,R)` blocks. Neither check
establishes complete real-space coverage or physical convergence.

## Occupation precision and validation

`band_out` writes the Fermi energy in Hartree and each occupation as the
native k-weighted occupation multiplied by the number of exported k points.
The stream precision is initialized before these values, including the first
occupation. Previously the first occupation and Fermi energy retained the
stream's default six significant digits; removing an irreducible k weight
could turn an occupied state into `0.999999` or `1.000002`.

An export check can divide the printed occupation by the exported k-point
count and compare it with `OUT.<suffix>/eig_occ.txt`. Validate the first row
as well as later rows. A successful LibRPA reader/EXX run establishes that the
files can be consumed; full/reduced-grid RPA or GW equivalence requires a
separate numerical comparison. This producer check does not change LibRPA's
archived-input regression workflow.
