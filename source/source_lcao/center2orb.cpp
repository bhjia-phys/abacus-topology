#include "center2orb.h"

#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/mathzone_add1.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

int Center2_Orb::get_rmesh(const double& R1, const double& R2, const double dr)
{
    int rmesh = static_cast<int>((R1 + R2) / dr) + 5;
    // mohan update 2009-09-08 +1 ==> +5
    // considering interpolation or so on...
    if (rmesh % 2 == 0) {
        rmesh++;
    }

    if (rmesh <= 0)
    {
        // GlobalV::ofs_warning << "\n R1 = " << R1 << " R2 = " << R2;
        // GlobalV::ofs_warning << "\n rmesh = " << rmesh;
        std::cout << "\n R1 = " << R1 << " R2 = " << R2;
        std::cout << "\n rmesh = " << rmesh;
        ModuleBase::WARNING_QUIT("Center2_Orb::get_rmesh", "rmesh <= 0");
    }
    return rmesh;
}

// The radial tables of an orbital pair with ranges R1 and R2 are evaluated on
// get_rmesh(R1, R2, dr) points, and the longest one belongs to the pair with
// R1 + R2 == rmax. The table must have at least that many points.
int Center2_Orb::get_bessel_table_length(const double& rmax, const double& dr)
{
    return get_rmesh(rmax, 0.0, dr);
}

// Peize Lin update 2016-01-26
void Center2_Orb::init_Table_Spherical_Bessel(const int Lmax_used,
                                              const double dr,
                                              const double dk,
                                              const int kmesh,
                                              const int Rmesh,
                                              ModuleBase::Sph_Bessel_Recursive::D2*& psb)
{
    ModuleBase::TITLE("Center2_Orb", "init_Table_Spherical_Bessel");

    for (auto& sb: ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
    {
        if (dr * dk == sb.get_dx())
        {
            psb = &sb;
            break;
        }
    }

    if (!psb)
    {
        ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool.push_back({});
        psb = &ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool.back();
    }

    psb->set_dx(dr * dk);
    // Lmax_used is a sum of get_Lmax() values, and get_Lmax() returns -1 for an
    // empty channel list. An all-empty operand therefore produced lmax + 1 <= 0,
    // which cal_jlx rejects. Nothing is left to tabulate in that case, so skip
    // the table instead of asking for a negative angular momentum.
    if (Lmax_used + 1 < 0)
    {
        return;
    }
    psb->cal_jlx(Lmax_used+1, Rmesh, kmesh);                // +1 for drs needs psb.jlx[l+1]. Peize Lin update 2025-12-27
}

// Peize Lin accelerate 2017-10-02
void Center2_Orb::cal_ST_Phi12_R(const int& job,
                                 const int& l,
                                 const Numerical_Orbital_Lm& n1,
                                 const Numerical_Orbital_Lm& n2,
                                 const int& rmesh,
                                 std::vector<double> &rs,
                                 std::vector<double> &drs,
                                 const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                                 const bool cal_deri)
{
    ModuleBase::timer::start("Center2_Orb", "cal_ST_Phi12_R");

    assert(rmesh <= static_cast<int>(rs.size()));
    if (cal_deri)
    {
        assert(rmesh <= static_cast<int>(drs.size()));
    }

    const int kmesh = n1.getNk();
    assert(kmesh & 1);
    const double* kpoint = n1.getKpoint();
    const double dk = n1.getDk();

    std::vector<double> k1_dot_k2(kmesh, 0.0);
    // Peize Lin change 2017-12-12
    switch (job)
    {
    case 1: // calculate overlap
        if (!n1.get_psif().empty() && !n2.get_psi_k2().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsif(ik) * n2.getPsi_k2(ik);
            }
        }
        else if (!n1.get_psi_k().empty() && !n2.get_psi_k().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsi_k(ik) * n2.getPsi_k(ik);
            }
        }
        else if (!n1.get_psi_k2().empty() && !n2.get_psif().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsi_k2(ik) * n2.getPsif(ik);
            }
        }
        break;

    case 2: // calculate kinetic energy
        for (int ik = 0; ik < kmesh; ik++)
        {
            k1_dot_k2[ik] = n1.getPsi_k2(ik) * n2.getPsi_k2(ik);
        }
        break;
    }

    // Pre-fold Simpson 1/3 integration weights (1, 4, 2, ..., 4, 1) * dk / 3
    // into k1_dot_k2 so each radial point evaluates via BLAS ddot_ with zero allocations.
    const double w_end = dk / 3.0;
    const double w_odd = (4.0 * dk) / 3.0;
    const double w_even = (2.0 * dk) / 3.0;
    std::vector<double> w_k1_dot_k2(kmesh);
    w_k1_dot_k2[0] = k1_dot_k2[0] * w_end;
    w_k1_dot_k2[kmesh - 1] = k1_dot_k2[kmesh - 1] * w_end;
    for (int ik = 1; ik < kmesh - 1; ++ik)
    {
        w_k1_dot_k2[ik] = k1_dot_k2[ik] * ((ik & 1) ? w_odd : w_even);
    }

    std::vector<double> w_k1_dot_k2_k;
    if (cal_deri)
    {
        w_k1_dot_k2_k.resize(kmesh);
        for (int ik = 0; ik < kmesh; ++ik)
        {
            w_k1_dot_k2_k[ik] = w_k1_dot_k2[ik] * kpoint[ik];
        }
    }

    // Drs: djl = (l*j(l-1) - (l+1)j(l+1))/(2l+1)
    assert(psb->get_jlx().size() >= static_cast<size_t>(cal_deri ? l + 2 : l + 1));
    const std::vector<std::vector<double>>& jl = psb->get_jlx().at(l);
    assert(static_cast<int>(jl.size()) >= rmesh);
    const std::vector<std::vector<double>>* jlm1 = nullptr;
    const std::vector<std::vector<double>>* jlp1 = nullptr;
    if (cal_deri)
    {
        const int lml = (l > 0) ? (l - 1) : 0;
        jlm1 = &psb->get_jlx().at(lml);
        jlp1 = &psb->get_jlx().at(l + 1);
        assert(static_cast<int>(jlm1->size()) >= rmesh);
        assert(static_cast<int>(jlp1->size()) >= rmesh);
    }

    const double fac = l / (l + 1.0);
    const double drs_pref = -ModuleBase::FOUR_PI * (l + 1) / (2.0 * l + 1);
    const int inc = 1;

    auto accumulate_radial = [&](const int ir) {
        const std::vector<double>& jl_r = jl[ir];
        assert(static_cast<int>(jl_r.size()) >= kmesh);
        rs[ir] = ddot_(&kmesh, jl_r.data(), &inc, w_k1_dot_k2.data(), &inc) * ModuleBase::FOUR_PI;

        if (cal_deri)
        {
            const std::vector<double>& jlp1_r = (*jlp1)[ir];
            assert(static_cast<int>(jlp1_r.size()) >= kmesh);
            double temp = ddot_(&kmesh, jlp1_r.data(), &inc, w_k1_dot_k2_k.data(), &inc);
            if (l != 0)
            {
                const std::vector<double>& jlm1_r = (*jlm1)[ir];
                assert(static_cast<int>(jlm1_r.size()) >= kmesh);
                temp -= fac * ddot_(&kmesh, jlm1_r.data(), &inc, w_k1_dot_k2_k.data(), &inc);
            }
            drs[ir] = drs_pref * temp;
        }
    };

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
    for (int ir = 0; ir < rmesh; ir++)
    {
        accumulate_radial(ir);
    }

    // liaochen modify on 2010/4/22
    // special case for R=0
    // we store Slm(R) / R**l at the fisrt point, rather than Slm(R)

    if (l > 0)
    {
        double temp = 0.0;
        for (int ik = 0; ik < kmesh; ik++)
        {
            temp += w_k1_dot_k2[ik] * std::pow(kpoint[ik], l);
        }
        rs[0] = ModuleBase::FOUR_PI / ModuleBase::Mathzone_Add1::dualfac(2 * l + 1) * temp;
    }

    ModuleBase::timer::end("Center2_Orb", "cal_ST_Phi12_R");
}

#include "source_base/constants.h"

// Peize Lin add 2017-10-27
void Center2_Orb::cal_ST_Phi12_R(const int& job,
                                 const int& l,
                                 const Numerical_Orbital_Lm& n1,
                                 const Numerical_Orbital_Lm& n2,
                                 const std::set<size_t>& radials,
                                 std::vector<double> &rs,
                                 std::vector<double> &drs,
                                 const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                                 const bool cal_deri)
{
    //	ModuleBase::TITLE("Center2_Orb","cal_ST_Phi12_R");
    ModuleBase::timer::start("Center2_Orb", "cal_ST_Phi12_R");

    const int kmesh = n1.getNk();
    assert(kmesh & 1);
    const double* kpoint = n1.getKpoint();
    const double dk = n1.getDk();

    std::vector<double> k1_dot_k2(kmesh, 0.0);
    switch (job)
    {
    case 1: // calculate overlap
        if (!n1.get_psif().empty() && !n2.get_psi_k2().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsif(ik) * n2.getPsi_k2(ik);
            }
        }
        else if (!n1.get_psi_k().empty() && !n2.get_psi_k().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsi_k(ik) * n2.getPsi_k(ik);
            }
        }
        else if (!n1.get_psi_k2().empty() && !n2.get_psif().empty())
        {
            for (int ik = 0; ik < kmesh; ik++)
            {
                k1_dot_k2[ik] = n1.getPsi_k2(ik) * n2.getPsif(ik);
            }
        }
        break;

    case 2: // calculate kinetic energy
        for (int ik = 0; ik < kmesh; ik++)
        {
            k1_dot_k2[ik] = n1.getPsi_k2(ik) * n2.getPsi_k2(ik);
        }
        break;
    }

    const double w_end = dk / 3.0;
    const double w_odd = (4.0 * dk) / 3.0;
    const double w_even = (2.0 * dk) / 3.0;
    std::vector<double> w_k1_dot_k2(kmesh);
    w_k1_dot_k2[0] = k1_dot_k2[0] * w_end;
    w_k1_dot_k2[kmesh - 1] = k1_dot_k2[kmesh - 1] * w_end;
    for (int ik = 1; ik < kmesh - 1; ++ik)
    {
        w_k1_dot_k2[ik] = k1_dot_k2[ik] * ((ik & 1) ? w_odd : w_even);
    }

    std::vector<double> w_k1_dot_k2_k;
    if (cal_deri)
    {
        w_k1_dot_k2_k.resize(kmesh);
        for (int ik = 0; ik < kmesh; ++ik)
        {
            w_k1_dot_k2_k[ik] = w_k1_dot_k2[ik] * kpoint[ik];
        }
    }

    assert(psb->get_jlx().size() >= static_cast<size_t>(cal_deri ? l + 2 : l + 1));
    const std::vector<std::vector<double>>& jl = psb->get_jlx().at(l);
    const std::vector<std::vector<double>>* jlm1 = nullptr;
    const std::vector<std::vector<double>>* jlp1 = nullptr;
    if (cal_deri)
    {
        const int lm1 = (l > 0) ? (l - 1) : 0;
        jlm1 = &psb->get_jlx().at(lm1);
        jlp1 = &psb->get_jlx().at(l + 1);
    }

    const double fac = l / (l + 1.0);
    const double drs_pref = -ModuleBase::FOUR_PI * (l + 1) / (2.0 * l + 1);
    const int inc = 1;

    for (const size_t& ir: radials)
    {
        if (cal_deri ? (rs.at(ir) && drs.at(ir)) : (rs.at(ir) != 0.0))
        {
            continue;
        }

        const std::vector<double>& jl_r = jl[ir];
        assert(static_cast<int>(jl_r.size()) >= kmesh);
        rs.at(ir) = ddot_(&kmesh, jl_r.data(), &inc, w_k1_dot_k2.data(), &inc) * ModuleBase::FOUR_PI;

        if (cal_deri)
        {
            const std::vector<double>& jlp1_r = jlp1->at(ir);
            assert(static_cast<int>(jlp1_r.size()) >= kmesh);
            double temp = ddot_(&kmesh, jlp1_r.data(), &inc, w_k1_dot_k2_k.data(), &inc);
            if (l != 0)
            {
                const std::vector<double>& jlm1_r = jlm1->at(ir);
                assert(static_cast<int>(jlm1_r.size()) >= kmesh);
                temp -= fac * ddot_(&kmesh, jlm1_r.data(), &inc, w_k1_dot_k2_k.data(), &inc);
            }
            drs.at(ir) = drs_pref * temp;
        }
    }

    // cal rs[0] special
    if (l > 0)
    {
        if (radials.find(0) != radials.end())
        {
            double temp = 0.0;
            for (int ik = 0; ik < kmesh; ik++)
            {
                temp += w_k1_dot_k2[ik] * std::pow(kpoint[ik], l);
            }
            // PLEASE try to make dualfac function as input parameters
            // mohan note 2021-03-23
            rs.at(0) = ModuleBase::FOUR_PI / ModuleBase::Mathzone_Add1::dualfac(2 * l + 1) * temp;
        }
    }

    ModuleBase::timer::end("Center2_Orb", "cal_ST_Phi12_R");
}
