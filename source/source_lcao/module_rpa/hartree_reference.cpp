#include "hartree_reference.h"

#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/math_sphbes.h"
#include "source_base/matrix.h"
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
    int max_nr = 0;
    for (std::size_t type = 0; type < abfs.size(); ++type)
    {
        for (std::size_t l = 0; l < abfs[type].size(); ++l)
        {
            for (const auto& orbital : abfs[type][l])
            {
                max_nr = std::max(max_nr, orbital.getNr());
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
        std::vector<std::complex<double>> fourier(naux);
        std::vector<double> harmonics((lmax + 1) * (lmax + 1));
        std::vector<double> integrand(max_nr);
        std::vector<std::vector<std::vector<double>>> radial(abfs.size());
        for (std::size_t type = 0; type < abfs.size(); ++type)
        {
            radial[type].resize(abfs[type].size());
            for (std::size_t l = 0; l < abfs[type].size(); ++l)
            {
                radial[type][l].resize(abfs[type][l].size());
            }
        }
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
            const double gnorm = std::sqrt(g2);
            ModuleBase::Ylm::get_ylm_real(lmax + 1, basis.gcar[ig], harmonics.data());
            for (std::size_t type = 0; type < abfs.size(); ++type)
            {
                for (std::size_t l = 0; l < abfs[type].size(); ++l)
                {
                    for (std::size_t n = 0; n < abfs[type][l].size(); ++n)
                    {
                        const auto& orbital = abfs[type][l][n];
                        const int nr = orbital.getNr();
                        ModuleBase::Sphbes::Spherical_Bessel(nr, orbital.get_r_radial().data(),
                                                             gnorm, orbital.getL(), integrand.data());
                        for (int ir = 0; ir < nr; ++ir)
                        {
                            const double radius = orbital.getRadial(ir);
                            integrand[ir] *= orbital.getPsi(ir) * radius * radius;
                        }
                        double value = 0.0;
                        ModuleBase::Integral::Simpson_Integral(nr, integrand.data(), orbital.getRab(), value);
                        radial[type][l][n] = ModuleBase::FOUR_PI * value;
                    }
                }
            }
            for (int atom = 0; atom < cell.nat; ++atom)
            {
                const int type = cell.iat2it[atom];
                const auto& tau = cell.atoms[type].tau[cell.iat2ia[atom]];
                const double argument = -ModuleBase::TWO_PI * (basis.gcar[ig] * tau);
                const std::complex<double> atom_phase(std::cos(argument), std::sin(argument));
                for (std::size_t l = 0; l < abfs[type].size(); ++l)
                {
                    const auto angular_phase = l_phases[l] * atom_phase;
                    for (std::size_t n = 0; n < abfs[type][l].size(); ++n)
                    {
                        const std::complex<double> rn_phase = radial[type][l][n] * angular_phase;
                        for (std::size_t m = 0; m < 2 * l + 1; ++m)
                        {
                            // Full Fourier transform: 4*pi*(-i)^l Y_lm(Ghat)
                            // integral r^2 dr R_l(r) j_l(Gr). Equivalently,
                            // (2*pi)^(3/2)*(-i)^l*psif(G)*Y_lm(Ghat).
                            fourier[offsets[atom] + index[type][l][n][m]] = harmonics[l * l + m] * rn_phase;
                        }
                    }
                }
            }
            // A gamma-only FFT stores one of G,-G off its unreduced plane.
            // The omitted partner is the complex conjugate, so add twice the
            // real part. G on the unreduced plane already has both partners.
            const double reduced_component = basis.xprime ? basis.gdirect[ig].x : basis.gdirect[ig].y;
            const double multiplicity = basis.gamma_only && std::abs(reduced_component) > 1e-12 ? 2.0 : 1.0;
            const double factor = multiplicity * ModuleBase::FOUR_PI / (cell.omega * g2);
            for (int i = 0; i < naux; ++i)
            {
                const double fi_re = factor * fourier[i].real();
                const double fi_im = factor * fourier[i].imag();
                double* row = local.data() + static_cast<std::size_t>(i) * naux;
                for (int j = i; j < naux; ++j)
                {
                    row[j] += fi_re * fourier[j].real() + fi_im * fourier[j].imag();
                }
            }
        }
    }
    for (int i = 0; i < naux; ++i)
    {
        for (int j = i; j < naux; ++j)
        {
            double sum = 0.0;
            const std::size_t idx = static_cast<std::size_t>(i) * naux + j;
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
