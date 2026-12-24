//=========================================================
// AUTHOR : Peize Lin
#include "source_io/module_parameter/parameter.h"
// DATE : 2016-01-24
//=========================================================

#include "center2orb_orb21.h"

#include "source_base/constants.h"
#include "source_base/ylm.h"

#include <cmath>

Center2_Orb::Orb21::Orb21(const Numerical_Orbital_Lm& nA1_in,
                          const Numerical_Orbital_Lm& nA2_in,
                          const Numerical_Orbital_Lm& nB_in,
                          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                          const ORB_gaunt_table& MGT_in,
                          SharedOrbMap shared_nA_in)
    : nA1(nA1_in), nA2(nA2_in), nB(nB_in), psb_(psb), MGT(MGT_in), shared_nA_(std::move(shared_nA_in))
{
}

std::map<int, Numerical_Orbital_Lm> Center2_Orb::Orb21::build_nA_map(
    const Numerical_Orbital_Lm& nA1_in,
    const Numerical_Orbital_Lm& nA2_in)
{
    const Numerical_Orbital_Lm& nA_short = (nA1_in.getNr() <= nA2_in.getNr()) ? nA1_in : nA2_in;

    std::vector<double> nA_tmp(nA_short.getNr());
    for (size_t ir = 0; ir != nA_tmp.size(); ++ir)
    {
        nA_tmp[ir] = nA1_in.getPsi(ir) * nA2_in.getPsi(ir);
    }

    std::map<int, Numerical_Orbital_Lm> result;
    const int LA1 = nA1_in.getL();
    const int LA2 = nA2_in.getL();
    for (int LA = std::abs(LA1 - LA2); LA <= LA1 + LA2; ++LA)
    {
        if ((LA - std::abs(LA1 - LA2)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        // Center2_Orb::Orb11 only reads k-space tables (psif/psik/psik2) and
        // rcut/L of nA, never psi_uniform/dpsi_uniform/ddpsi_uniform/zty.
        result[LA].set_orbital_info(nA_short.getLabel(),
                                    nA_short.getType(),
                                    LA,
                                    1, // N?
                                    nA_short.getNr(),
                                    nA_short.getRab(),
                                    nA_short.getRadial(),
                                    Numerical_Orbital_Lm::Psi_Type::Psi,
                                    nA_tmp.data(),
                                    nA_short.getNk(),
                                    nA_short.getDk(),
                                    nA_short.getDruniform(),
                                    false,
                                    true,
                                    false,
                                    false);
    }
    return result;
}

void Center2_Orb::Orb21::init_radial_table(const bool cal_deri)
{
    const std::map<int, Numerical_Orbital_Lm>* nA_map = this->shared_nA_.get();
    if (nA_map == nullptr)
    {
        if (this->nA.empty())
        {
            this->nA = build_nA_map(this->nA1, this->nA2);
        }
        nA_map = &this->nA;
    }

    for (const auto& kv : *nA_map)
    {
        const int LA = kv.first;
        this->orb11s.insert(std::make_pair(LA, Center2_Orb::Orb11(kv.second, nB, psb_, this->MGT)));
        this->orb11s.at(LA).init_radial_table(cal_deri);
    }
}

void Center2_Orb::Orb21::init_radial_table(const std::set<size_t>& radials, const bool cal_deri)
{
    const std::map<int, Numerical_Orbital_Lm>* nA_map = this->shared_nA_.get();
    if (nA_map == nullptr)
    {
        if (this->nA.empty())
        {
            this->nA = build_nA_map(this->nA1, this->nA2);
        }
        nA_map = &this->nA;
    }

    for (const auto& kv : *nA_map)
    {
        const int LA = kv.first;
        this->orb11s.insert(std::make_pair(LA, Center2_Orb::Orb11(kv.second, nB, psb_, this->MGT)));
        this->orb11s.at(LA).init_radial_table(radials, cal_deri);
    }
}

double Center2_Orb::Orb21::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                       const ModuleBase::Vector3<double>& RB,
                                       const int& mA1,
                                       const int& mA2,
                                       const int& mB) const
{
    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    const int idx1 = this->MGT.get_lm_index(LA1, mA1);
    const int idx2 = this->MGT.get_lm_index(LA2, mA2);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    double overlap = 0.0;

    for (const auto& orb11: this->orb11s)
    {
        const int LA = orb11.first;

        for (int mA = 0; mA != 2 * LA + 1; ++mA)
        // const int mA=mA1+mA2;
        {
            const double Gaunt_real_A1_A2_A12 = *(Gaunt_Coefficients_ptr + this->MGT.get_lm_index(LA, mA));
            if (0 == Gaunt_real_A1_A2_A12)
            {
                continue;
            }

            overlap += Gaunt_real_A1_A2_A12 * orb11.second.cal_overlap(RA, RB, mA, mB);
        }
    }

    return overlap;
}

ModuleBase::Vector3<double> Center2_Orb::Orb21::cal_grad_overlap(const ModuleBase::Vector3<double>& RA,
                                                                 const ModuleBase::Vector3<double>& RB,
                                                                 const int& mA1,
                                                                 const int& mA2,
                                                                 const int& mB) const
{
    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    const int idx1 = this->MGT.get_lm_index(LA1, mA1);
    const int idx2 = this->MGT.get_lm_index(LA2, mA2);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    ModuleBase::Vector3<double> grad_overlap(0.0, 0.0, 0.0);

    for (const auto& orb11: this->orb11s)
    {
        const int LA = orb11.first;

        for (int mA = 0; mA != 2 * LA + 1; ++mA)
        // const int mA=mA1+mA2;
        {
            const double Gaunt_real_A1_A2_A12 = *(Gaunt_Coefficients_ptr + this->MGT.get_lm_index(LA, mA));
            if (0 == Gaunt_real_A1_A2_A12)
            {
                continue;
            }

            grad_overlap += Gaunt_real_A1_A2_A12 * orb11.second.cal_grad_overlap(RA, RB, mA, mB);
        }
    }

    return grad_overlap;
}
