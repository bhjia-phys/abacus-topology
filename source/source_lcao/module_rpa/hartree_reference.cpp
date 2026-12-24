#include "hartree_reference.h"

#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/math_sphbes.h"
#include "source_base/matrix.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/ylm.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace HartreeReference
{
int gamma_index(const K_Vectors& kv, const int nspin)
{
    const int count = kv.get_nks() / nspin;
    const auto& mesh = kv.nmp;
    if (mesh[0] <= 0 || mesh[1] <= 0 || mesh[2] <= 0
        || static_cast<long long>(mesh[0]) * mesh[1] * mesh[2] != count)
    {
        return -1;
    }
    int gamma = -1;
    std::vector<bool> seen(count, false);
    for (int ik = 0; ik < count; ++ik)
    {
        const auto& k = kv.kvec_d[ik];
        const double scaled[3] = {k.x * mesh[0], k.y * mesh[1], k.z * mesh[2]};
        int index = 0;
        for (int axis = 0; axis < 3; ++axis)
        {
            const int point = static_cast<int>(std::round(scaled[axis]));
            if (std::abs(scaled[axis] - point) > 1e-8)
            {
                return -1;
            }
            index = index * mesh[axis] + (point % mesh[axis] + mesh[axis]) % mesh[axis];
        }
        if (seen[index])
        {
            return -1;
        }
        seen[index] = true;
        if (k.norm() < 1e-10)
        {
            gamma = ik;
        }
    }
    return gamma;
}

ModuleBase::matrix coulomb_q0(
    const UnitCell& cell,
    const ModulePW::PW_Basis& basis,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs,
    const ModuleBase::Element_Basis_Index::IndexLNM& index)
{
    std::vector<int> offsets(cell.nat + 1, 0);
    int lmax = 0;
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const int type = cell.iat2it[atom];
        offsets[atom + 1] = offsets[atom] + index.at(type).count_size;
        lmax = std::max(lmax, static_cast<int>(abfs.at(type).size()) - 1);
    }
    const int naux = offsets.back();
    if (naux <= 0 || static_cast<long long>(naux) * naux > std::numeric_limits<int>::max())
    {
        throw std::invalid_argument("Hartree reference auxiliary matrix size is invalid");
    }
    ModuleBase::matrix metric(naux, naux, true);

    // Flatten (type, l, n) orbitals, pre-fold Simpson weights * 4*pi * psi * r^2,
    // and deduplicate radial grids for Spherical_Bessel evaluation across n/types.
    struct FlatOrbital
    {
        int nr = 0;
        std::vector<double> weighted_psi;
    };
    struct BesselSpec
    {
        int nr = 0;
        int l = 0;
        const double* r_radial = nullptr;
        std::vector<std::size_t> orb_indices;
    };

    std::vector<std::vector<std::size_t>> tln_offset(abfs.size());
    std::vector<FlatOrbital> flat_orbs;
    std::vector<BesselSpec> bessel_specs;
    int max_nr = 0;
    for (std::size_t type = 0; type < abfs.size(); ++type)
    {
        tln_offset[type].resize(abfs[type].size(), 0);
        for (std::size_t l = 0; l < abfs[type].size(); ++l)
        {
            tln_offset[type][l] = flat_orbs.size();
            for (std::size_t n = 0; n < abfs[type][l].size(); ++n)
            {
                const auto& orbital = abfs[type][l][n];
                const int nr = orbital.getNr();
                const int orb_l = orbital.getL();
                max_nr = std::max(max_nr, nr);

                FlatOrbital fo;
                fo.nr = nr;
                fo.weighted_psi.resize(static_cast<std::size_t>(nr), 0.0);
                if (nr >= 3)
                {
                    const double* rab = orbital.getRab();
                    for (int ir = 0; ir < nr; ++ir)
                    {
                        const double sw = (ir == 0 || ir == nr - 1) ? (1.0 / 3.0)
                                          : ((ir & 1) ? (4.0 / 3.0) : (2.0 / 3.0));
                        const double radius = orbital.getRadial(ir);
                        fo.weighted_psi[static_cast<std::size_t>(ir)]
                            = ModuleBase::FOUR_PI * sw * rab[ir] * orbital.getPsi(ir) * radius * radius;
                    }
                }
                const std::size_t idx_tln = flat_orbs.size();
                flat_orbs.push_back(std::move(fo));

                if (nr >= 3)
                {
                    const double* r_ptr = orbital.get_r_radial().data();
                    bool matched = false;
                    for (auto& spec : bessel_specs)
                    {
                        if (spec.nr == nr && spec.l == orb_l
                            && std::equal(r_ptr, r_ptr + nr, spec.r_radial))
                        {
                            spec.orb_indices.push_back(idx_tln);
                            matched = true;
                            break;
                        }
                    }
                    if (!matched)
                    {
                        bessel_specs.push_back({nr, orb_l, r_ptr, {idx_tln}});
                    }
                }
            }
        }
    }

    const std::size_t n_tln = flat_orbs.size();

    // Reuse PW_Basis unique-|G| shells when they match basis.gg to FP64 precision;
    // otherwise build an exact unique-|G| shell map locally (e.g. strained cells or unit tests).
    std::vector<double> local_gg_uniq;
    std::vector<int> local_ig2igg;
    const double* gg_uniq_ptr = nullptr;
    const int* ig2igg_ptr = nullptr;
    int ngg = 0;

    bool can_reuse_pw_uniq = (basis.ngg > 0 && basis.gg_uniq != nullptr && basis.ig2igg != nullptr);
    if (can_reuse_pw_uniq)
    {
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const double g2 = cell.tpiba2 * basis.gg[ig];
            if (ig == basis.ig_gge0 || g2 < 1e-20)
            {
                continue;
            }
            const int igg = basis.ig2igg[ig];
            if (igg < 0 || igg >= basis.ngg
                || std::abs(basis.gg[ig] - basis.gg_uniq[igg]) > 1e-13 * std::max(1.0, basis.gg[ig]))
            {
                can_reuse_pw_uniq = false;
                break;
            }
        }
    }

    if (can_reuse_pw_uniq)
    {
        gg_uniq_ptr = basis.gg_uniq;
        ig2igg_ptr = basis.ig2igg;
        ngg = basis.ngg;
    }
    else if (basis.npw > 0)
    {
        std::vector<std::pair<double, int>> active_gg;
        active_gg.reserve(static_cast<std::size_t>(basis.npw));
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const double g2 = cell.tpiba2 * basis.gg[ig];
            if (ig == basis.ig_gge0 || g2 < 1e-20)
            {
                continue;
            }
            active_gg.emplace_back(basis.gg[ig], ig);
        }
        std::sort(active_gg.begin(), active_gg.end(), [](const auto& a, const auto& b) {
            return a.first < b.first;
        });
        local_ig2igg.assign(static_cast<std::size_t>(basis.npw), -1);
        for (const auto& entry : active_gg)
        {
            if (local_gg_uniq.empty()
                || std::abs(entry.first - local_gg_uniq.back()) > 1e-13 * std::max(1.0, local_gg_uniq.back()))
            {
                local_gg_uniq.push_back(entry.first);
            }
            local_ig2igg[static_cast<std::size_t>(entry.second)] = static_cast<int>(local_gg_uniq.size()) - 1;
        }
        gg_uniq_ptr = local_gg_uniq.data();
        ig2igg_ptr = local_ig2igg.data();
        ngg = static_cast<int>(local_gg_uniq.size());
    }

    // Precompute radial integrals once per unique |G| shell.
    std::vector<double> radial_cache(static_cast<std::size_t>(ngg) * n_tln, 0.0);
    if (ngg > 0 && n_tln > 0 && max_nr > 0)
    {
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            std::vector<double> jl(static_cast<std::size_t>(max_nr));
            const int one = 1;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (int igg = 0; igg < ngg; ++igg)
            {
                const double g2_uniq = cell.tpiba2 * gg_uniq_ptr[igg];
                if (g2_uniq < 1e-20)
                {
                    continue;
                }
                const double gnorm = std::sqrt(g2_uniq);
                double* row = radial_cache.data() + static_cast<std::size_t>(igg) * n_tln;
                for (const auto& spec : bessel_specs)
                {
                    ModuleBase::Sphbes::Spherical_Bessel(spec.nr, spec.r_radial, gnorm, spec.l, jl.data());
                    for (const std::size_t idx_tln : spec.orb_indices)
                    {
                        row[idx_tln] = ddot_(&spec.nr, jl.data(), &one, flat_orbs[idx_tln].weighted_psi.data(), &one);
                    }
                }
            }
        }
    }

    std::vector<std::complex<double>> l_phases(lmax + 1);
    for (int l = 0; l <= lmax; ++l)
    {
        l_phases[l] = std::pow(std::complex<double>(0, -1), l);
    }
#ifdef _OPENMP
    const int nthreads = std::max(1, omp_get_max_threads());
#else
    const int nthreads = 1;
#endif
    std::vector<std::vector<double>> thread_metrics(static_cast<std::size_t>(nthreads),
                                                    std::vector<double>(static_cast<std::size_t>(naux) * naux, 0.0));
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        auto& local = thread_metrics[static_cast<std::size_t>(tid)];
        std::vector<double> harmonics((lmax + 1) * (lmax + 1));
        constexpr int BATCH_G = 256;
        // Column-major (naux x 2*BATCH_G) panel holding [sqrt(factor)*Re(f), sqrt(factor)*Im(f)]
        // so batched BLAS-3 dsyrk_("U","N",...) updates upper triangle C[i + j*naux] (i <= j).
        std::vector<double> panel(static_cast<std::size_t>(naux) * static_cast<std::size_t>(2 * BATCH_G), 0.0);
        int nb = 0;
        auto flush_batch = [&]() {
            if (nb == 0)
            {
                return;
            }
            const char uplo = 'U';
            const char trans = 'N';
            const int n = naux;
            const int k = 2 * nb;
            const double alpha = 1.0;
            const double beta = 1.0;
            dsyrk_(&uplo, &trans, &n, &k, &alpha, panel.data(), &n, &beta, local.data(), &n);
            nb = 0;
        };

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const double g2 = cell.tpiba2 * basis.gg[ig];
            if (ig == basis.ig_gge0 || g2 < 1e-20)
            {
                continue;
            }
            const int igg = ig2igg_ptr[ig];
            const double* radial_row = radial_cache.data() + static_cast<std::size_t>(igg) * n_tln;
            ModuleBase::Ylm::get_ylm_real(lmax + 1, basis.gcar[ig], harmonics.data());

            // A gamma-only FFT stores one of G,-G off its unreduced plane.
            // The omitted partner is the complex conjugate, so add twice the
            // real part. G on the unreduced plane already has both partners.
            const double reduced_component = basis.xprime ? basis.gdirect[ig].x : basis.gdirect[ig].y;
            const double multiplicity = basis.gamma_only && std::abs(reduced_component) > 1e-12 ? 2.0 : 1.0;
            const double factor = multiplicity * ModuleBase::FOUR_PI / (cell.omega * g2);
            const double scale = std::sqrt(factor);

            double* col_re = panel.data() + static_cast<std::size_t>(2 * nb) * static_cast<std::size_t>(naux);
            double* col_im = col_re + static_cast<std::size_t>(naux);

            for (int atom = 0; atom < cell.nat; ++atom)
            {
                const int type = cell.iat2it[atom];
                const auto& tau = cell.atoms[type].tau[cell.iat2ia[atom]];
                const double argument = -ModuleBase::TWO_PI * (basis.gcar[ig] * tau);
                const std::complex<double> atom_phase(std::cos(argument), std::sin(argument));
                const int atom_off = offsets[atom];
                for (std::size_t l = 0; l < abfs[type].size(); ++l)
                {
                    const auto angular_phase = l_phases[l] * atom_phase;
                    const std::size_t tl_off = tln_offset[type][l];
                    const std::size_t l_sq = l * l;
                    for (std::size_t n = 0; n < abfs[type][l].size(); ++n)
                    {
                        const std::complex<double> rn_phase = (scale * radial_row[tl_off + n]) * angular_phase;
                        const double re_rn = rn_phase.real();
                        const double im_rn = rn_phase.imag();
                        const auto& idx_m = index[type][l][n];
                        for (std::size_t m = 0; m < 2 * l + 1; ++m)
                        {
                            // Full Fourier transform: 4*pi*(-i)^l Y_lm(Ghat)
                            // integral r^2 dr R_l(r) j_l(Gr). Equivalently,
                            // (2*pi)^(3/2)*(-i)^l*psif(G)*Y_lm(Ghat).
                            const int idx = atom_off + idx_m[m];
                            const double h = harmonics[l_sq + m];
                            col_re[idx] = h * re_rn;
                            col_im[idx] = h * im_rn;
                        }
                    }
                }
            }
            ++nb;
            if (nb == BATCH_G)
            {
                flush_batch();
            }
        }
        flush_batch();
    }
    for (int j = 0; j < naux; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            double sum = 0.0;
            const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(naux) + i;
            for (int t = 0; t < nthreads; ++t)
            {
                sum += thread_metrics[static_cast<std::size_t>(t)][idx];
            }
            metric(i, j) = sum;
            metric(j, i) = sum;
        }
    }
    // The export requires one k-point pool, so each G contributes once.
    const int count = naux * naux;
    Parallel_Reduce::reduce_all(metric.c, count);
    return metric;
}
}
