//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#include "matrix_orbs21.h"

#include "exx_abfs_ctor_orbs.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <memory>
#ifdef _OPENMP
#include <omp.h>
#endif

void Matrix_Orbs21::init(
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_A1,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_A2,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_B,
    const UnitCell& ucell,
    const LCAO_Orbitals& orb,
    const double kmesh_times)
{
    ModuleBase::TITLE("Matrix_Orbs21", "init");
    ModuleBase::timer::start("Matrix_Orbs21", "init");
    this->lat0 = &ucell.lat0;

    const int Lmax = std::max({
        Exx_Abfs::Construct_Orbs::get_Lmax(orb_A1) + Exx_Abfs::Construct_Orbs::get_Lmax(orb_A2),
        Exx_Abfs::Construct_Orbs::get_Lmax(orb_B) });
    const int Lmax_used = Exx_Abfs::Construct_Orbs::get_Lmax(orb_A1) + Exx_Abfs::Construct_Orbs::get_Lmax(orb_A2) + Exx_Abfs::Construct_Orbs::get_Lmax(orb_B);

    //=========================================
    // (3) make Gaunt coefficients table
    //=========================================
    if(!this->MGT)
        { this->MGT = std::make_shared<ORB_gaunt_table>(); }
    if(this->MGT->get_Lmax_Gaunt_CH() < Lmax)
        { this->MGT->init_Gaunt_CH(Lmax); }
    if(this->MGT->get_Lmax_Gaunt_Coefficients() < Lmax)
        { this->MGT->init_Gaunt(Lmax); }

    const double dr = orb.get_dR();
    const double dk = orb.get_dk();
    const int kmesh = static_cast<int>(orb.get_kmesh() * kmesh_times) | 1;
    const double rmax
        = std::min({Exx_Abfs::Construct_Orbs::get_Rmax(orb_A1), Exx_Abfs::Construct_Orbs::get_Rmax(orb_A2)})
        + Exx_Abfs::Construct_Orbs::get_Rmax(orb_B);
    // The radial tables of the orbital pairs are read up to
    // Center2_Orb::get_rmesh, so the Bessel table must have that length.
    const int Rmesh = Center2_Orb::get_bessel_table_length(rmax, dr);
    assert(orb_A1.size() == orb_A2.size());

    // Check if orb_B has any orbitals before precomputing deduplicated nA product maps.
    bool has_orb_B = false;
    for (size_t TB = 0; TB != orb_B.size() && !has_orb_B; ++TB) {
        for (size_t LB = 0; LB != orb_B[TB].size() && !has_orb_B; ++LB) {
            if (!orb_B[TB][LB].empty()) {
                has_orb_B = true;
            }
        }
    }

    // Precompute deduplicated Orb21::nA[LA] once per unique (TA, LA1, NA1, LA2, NA2)
    // BEFORE calling init_Table_Spherical_Bessel so any sb_pool growth in
    // cal_kradial_sbpool cannot reallocate sb_pool and invalidate psb_.
    using SharedOrbMap = Center2_Orb::Orb21::SharedOrbMap;
    std::map<size_t, std::map<int, std::map<size_t, std::map<int, std::map<size_t, SharedOrbMap>>>>> shared_nA_s;
    if (has_orb_B)
    {
        for (size_t TA = 0; TA != orb_A1.size(); ++TA) {
            for (int LA1 = 0; LA1 != static_cast<int>(orb_A1[TA].size()); ++LA1) {
                for (size_t NA1 = 0; NA1 != orb_A1[TA][LA1].size(); ++NA1) {
                    for (int LA2 = 0; LA2 != static_cast<int>(orb_A2[TA].size()); ++LA2) {
                        for (size_t NA2 = 0; NA2 != orb_A2[TA][LA2].size(); ++NA2) {
                            shared_nA_s[TA][LA1][NA1][LA2][NA2]
                                = std::make_shared<const std::map<int, Numerical_Orbital_Lm>>(
                                    Center2_Orb::Orb21::build_nA_map(orb_A1[TA][LA1][NA1], orb_A2[TA][LA2][NA2]));
                        }
                    }
                }
            }
        }
    }

    Center2_Orb::init_Table_Spherical_Bessel(Lmax_used,
                                             dr,
                                             dk,
                                             kmesh,
                                             Rmesh,
                                             psb_);

    for (size_t TA = 0; TA != orb_A1.size(); ++TA) {
        for (size_t TB = 0; TB != orb_B.size(); ++TB) {
            for (int LA1 = 0; LA1 != static_cast<int>(orb_A1[TA].size()); ++LA1) {
                for (size_t NA1 = 0; NA1 != orb_A1[TA][LA1].size(); ++NA1) {
                    for (int LA2 = 0; LA2 != static_cast<int>(orb_A2[TA].size()); ++LA2) {
                        for (size_t NA2 = 0; NA2 != orb_A2[TA][LA2].size(); ++NA2) {
                            const SharedOrbMap& shared_nA = shared_nA_s[TA][LA1][NA1][LA2][NA2];
                            for (int LB = 0; LB != static_cast<int>(orb_B[TB].size()); ++LB) {
                                for (size_t NB = 0; NB != orb_B[TB][LB].size(); ++NB) {
                                    center2_orb21_s[TA][TB][LA1][NA1][LA2][NA2][LB].insert(
                                        std::make_pair(
                                            NB,
                                            Center2_Orb::Orb21(
                                                orb_A1[TA][LA1][NA1],
                                                orb_A2[TA][LA2][NA2],
                                                orb_B[TB][LB][NB],
                                                psb_,
                                                *this->MGT,
                                                shared_nA)));
    }}}}}}}}
    ModuleBase::timer::end("Matrix_Orbs21", "init");
}

/*
void Matrix_Orbs21::init_radial(const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_A1,
                                const LCAO_Orbitals& orb_A2,
                                const LCAO_Orbitals& orb_B)
{
    ModuleBase::TITLE("Matrix_Orbs21", "init_radial");
    ModuleBase::timer::start("Matrix_Orbs21", "init_radial");
    assert(orb_A1.size() == orb_A2.get_ntype());
    for (size_t TA = 0; TA != orb_A1.size(); ++TA)
    {
        for (size_t TB = 0; TB != orb_B.get_ntype(); ++TB)
        {
            for (int LA1 = 0; LA1 != orb_A1[TA].size(); ++LA1)
            {
                for (size_t NA1 = 0; NA1 != orb_A1[TA][LA1].size(); ++NA1)
                {
                    for (int LA2 = 0; LA2 <= orb_A2.Phi[TA].getLmax(); ++LA2)
                    {
                        for (size_t NA2 = 0; NA2 != orb_A2.Phi[TA].getNchi(LA2); ++NA2)
                        {
                            for (int LB = 0; LB <= orb_B.Phi[TB].getLmax(); ++LB)
                            {
                                for (size_t NB = 0; NB != orb_B.Phi[TB].getNchi(LB); ++NB)
                                {
                                    center2_orb21_s[TA][TB][LA1][NA1][LA2][NA2][LB].insert(
                                        std::make_pair(NB,
                                                       Center2_Orb::Orb21(orb_A1[TA][LA1][NA1],
                                                                          orb_A2.Phi[TA].PhiLN(LA2, NA2),
                                                                          orb_B.Phi[TB].PhiLN(LB, NB),
                                                                          psb_,
                                                                          *this->MGT)));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("Matrix_Orbs21", "init_radial");
}
*/

void Matrix_Orbs21::init_radial_table(const bool cal_deri)
{
    const Parallel_Common::SharedMemoryContext private_storage;
    this->init_radial_table(private_storage, cal_deri, false);
}

void Matrix_Orbs21::init_radial_table(const Parallel_Common::SharedMemoryContext& sharing,
                                      const bool cal_deri,
                                      const bool use_gpu)
{
    ModuleBase::TITLE("Matrix_Orbs21", "init_radial_table");
    ModuleBase::timer::start("Matrix_Orbs21", "init_radial_table");
    std::vector<Center2_Orb::Orb21*> orbitals;
    for (auto& coA: center2_orb21_s)
    {
        for (auto& coB: coA.second)
        {
            for (auto& coC: coB.second)
            {
                for (auto& coD: coC.second)
                {
                    for (auto& coE: coD.second)
                    {
                        for (auto& coF: coE.second)
                        {
                            for (auto& coG: coF.second)
                            {
                                for (auto& coH: coG.second)
                                {
                                    orbitals.push_back(&coH.second);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Center2_Orb::Orb21::init_radial_table(orbitals, use_gpu, sharing, cal_deri);
    ModuleBase::timer::end("Matrix_Orbs21", "init_radial_table");
}

void Matrix_Orbs21::init_radial_table(const std::map<size_t, std::map<size_t, std::set<double>>>& Rs,
                                      const bool cal_deri)
{
    ModuleBase::TITLE("Matrix_Orbs21", "init_radial_table_Rs");
    ModuleBase::timer::start("Matrix_Orbs21", "init_radial_table");
    const double lat0 = *this->lat0;
    for (const auto& RsA: Rs) {
        for (const auto& RsB: RsA.second)
        {
            if (auto* const center2_orb21_sAB = static_cast<std::map<
                    int,
                    std::map<
                        size_t,
                        std::map<int, std::map<size_t, std::map<int, std::map<size_t, Center2_Orb::Orb21>>>>>>* const>(
                    ModuleBase::GlobalFunc::MAP_EXIST(center2_orb21_s, RsA.first, RsB.first)))
            {
                std::set<size_t> radials;
                for (const double& R: RsB.second)
                {
                    const double position = R * lat0 / lcao_dr_;
                    const size_t iq = static_cast<size_t>(position);
                    for (size_t i = 0; i != 4; ++i)
                    {
                        radials.insert(iq + i);
                    }
                }
                std::vector<Center2_Orb::Orb21*> orbs;
                for (auto& coC: *center2_orb21_sAB)
                {
                    for (auto& coD: coC.second)
                    {
                        for (auto& coE: coD.second)
                        {
                            for (auto& coF: coE.second)
                            {
                                for (auto& coG: coF.second)
                                {
                                    for (auto& coH: coG.second)
                                    {
                                        orbs.push_back(&coH.second);
                                    }
                                }
                            }
                        }
                    }
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
                for (size_t idx = 0; idx < orbs.size(); ++idx)
                {
                    orbs[idx]->init_radial_table(radials, cal_deri);
                }
            }
        }
    }
    ModuleBase::timer::end("Matrix_Orbs21", "init_radial_table");
}
