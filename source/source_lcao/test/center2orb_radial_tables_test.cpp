#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/center2orb_orb11.h"
#include "source_lcao/center2orb_orb21.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

class SharedRadialTablesTest : public testing::Test
{
  public:
    using WeakOwner = std::weak_ptr<const Parallel_Common::SharedDoubleBuffer>;

    static std::vector<WeakOwner> owners(const Center2_Orb::Orb11& orbital)
    {
        return {orbital.radial_storage_};
    }

    static std::vector<WeakOwner> owners(const Center2_Orb::Orb21& orbital)
    {
        std::vector<WeakOwner> result;
        for (const std::pair<const int, Center2_Orb::Orb11>& pair: orbital.orb11s)
        {
            result.push_back(pair.second.radial_storage_);
        }
        return result;
    }

    template <typename Orbital>
    static bool storage_matches(const std::vector<std::unique_ptr<Orbital>>& orbitals, const bool shared)
    {
        int valid = !orbitals.empty();
        std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> first;
        for (const std::unique_ptr<Orbital>& orbital: orbitals)
        {
            const std::vector<WeakOwner> observed = owners(*orbital);
            valid = valid && !observed.empty();
            for (const WeakOwner& weak: observed)
            {
                const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> owner = weak.lock();
                if (shared)
                {
                    valid = valid && owner && owner->node_size() >= 2 && owner->size() > 0;
                    if (!first)
                    {
                        first = owner;
                    }
                    valid = valid && owner == first;
                }
                else
                {
                    valid = valid && !owner;
                }
            }
        }
        Parallel_Reduce::reduce_min(valid);
        return valid != 0;
    }

    static Numerical_Orbital_Lm make_orbital(const int l, const int index, const int nr, const int nk = 65)
    {
        const double dr = 0.02;
        const double cutoff = (nr - 1) * dr;
        std::vector<double> radial(nr);
        std::vector<double> rab(nr, dr);
        std::vector<double> values(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            const double r = ir * dr;
            const double tail = cutoff - r;
            const double exponent = -(0.7 + 0.03 * index) * r;
            radial[ir] = r;
            values[ir] = std::pow(r, l) * tail * tail * std::exp(exponent);
        }
        Numerical_Orbital_Lm orbital;
        orbital.set_orbital_info("X",
                                 0,
                                 l,
                                 index,
                                 nr,
                                 rab.data(),
                                 radial.data(),
                                 Numerical_Orbital_Lm::Psi_Type::Psi,
                                 values.data(),
                                 nk,
                                 0.1,
                                 0.01,
                                 false,
                                 true,
                                 true);
        return orbital;
    }

    static std::vector<Numerical_Orbital_Lm> make_basis(const int cycle)
    {
        const int short_nr = 81 - 10 * cycle;
        const int long_nr = 101 - 10 * cycle;
        std::vector<Numerical_Orbital_Lm> basis;
        const int angular[] = {0, 0, 1, 2, 2, 1};
        const int lengths[] = {short_nr, long_nr, long_nr, short_nr, long_nr, short_nr};
        for (int index = 0; index < 6; ++index)
        {
            basis.push_back(make_orbital(angular[index], index, lengths[index]));
        }
        return basis;
    }

    static std::vector<ModuleBase::Vector3<double>> positions(const double cutoff)
    {
        const double inside = cutoff - 0.03;
        const double outside = cutoff + 0.1;
        std::vector<ModuleBase::Vector3<double>> result;
        for (const double distance: {0.0, 0.73, inside, outside})
        {
            result.emplace_back(0.8 * distance, 0.36 * distance, 0.48 * distance);
        }
        return result;
    }

    static std::vector<ModuleBase::Vector3<double>> partition_positions(const double cutoff)
    {
        std::vector<ModuleBase::Vector3<double>> points = positions(cutoff);
        for (double r = 0.01; r < cutoff; r += 0.16)
        {
            points.emplace_back(0.6 * r, 0.8 * r, 0.0);
        }
        return points;
    }

    static void compare(const double actual, const double expected)
    {
        const double tolerance = 1e-13 * (1.0 + std::abs(expected));
        EXPECT_NEAR(actual, expected, tolerance);
    }

    static void compare(const ModuleBase::Vector3<double>& actual, const ModuleBase::Vector3<double>& expected)
    {
        const double error = (actual - expected).norm();
        const double tolerance = 1e-12 * (1.0 + expected.norm());
        EXPECT_LT(error, tolerance);
    }

    template <typename Orbital>
    static void release(std::vector<std::unique_ptr<Orbital>>& orbitals)
    {
        std::vector<WeakOwner> observed;
        for (const std::unique_ptr<Orbital>& orbital: orbitals)
        {
            const std::vector<WeakOwner> current = owners(*orbital);
            observed.insert(observed.end(), current.begin(), current.end());
        }
        orbitals.clear();
        for (const WeakOwner& owner: observed)
        {
            EXPECT_TRUE(owner.expired());
        }
    }
};

namespace
{
void compare_orb11(const bool require_shared, const bool cal_deri)
{
#ifdef __MPI
    const Parallel_Common::SharedMemoryContext sharing(MPI_COMM_WORLD);
#else
    const Parallel_Common::SharedMemoryContext sharing;
#endif
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(4);
    gaunt.init_Gaunt(4);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(0.001);
    bessel.cal_jlx(7, 405, 65);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (int cycle = 0; cycle < 2; ++cycle)
    {
        SCOPED_TRACE(cycle);
        const std::vector<Numerical_Orbital_Lm> basis = SharedRadialTablesTest::make_basis(cycle);
        std::vector<std::pair<int, int>> pairs{{0, 1}, {2, 3}, {4, 3}, {5, 5}};
        if (cycle == 1)
        {
            std::reverse(pairs.begin(), pairs.end());
        }
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> scalar;
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> private_tables;
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> shared_tables;
        std::vector<Center2_Orb::Orb11*> private_tasks;
        std::vector<Center2_Orb::Orb11*> shared_tasks;
        for (const std::pair<int, int>& pair: pairs)
        {
            const Numerical_Orbital_Lm& left = basis[pair.first];
            const Numerical_Orbital_Lm& right = basis[pair.second];
            scalar.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            private_tables.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            shared_tables.emplace_back(new Center2_Orb::Orb11(left, right, &bessel, gaunt));
            scalar.back()->init_radial_table(cal_deri);
            private_tasks.push_back(private_tables.back().get());
            shared_tasks.push_back(shared_tables.back().get());
        }
        Center2_Orb::Orb11::init_radial_table(private_tasks, false, cal_deri);
        Center2_Orb::Orb11::init_radial_table(shared_tasks, false, sharing, cal_deri);
        ASSERT_TRUE(SharedRadialTablesTest::storage_matches(private_tables, false));
        ASSERT_TRUE(SharedRadialTablesTest::storage_matches(shared_tables, require_shared));
        for (std::size_t i = 0; i < pairs.size(); ++i)
        {
            SCOPED_TRACE(i);
            const Numerical_Orbital_Lm& left = basis[pairs[i].first];
            const Numerical_Orbital_Lm& right = basis[pairs[i].second];
            const double cutoff = left.getRcut() + right.getRcut();
            const int ma_count = 2 * left.getL() + 1;
            const int mb_count = 2 * right.getL() + 1;
            const std::vector<ModuleBase::Vector3<double>> points
                = SharedRadialTablesTest::partition_positions(cutoff);
            for (const ModuleBase::Vector3<double>& position: points)
            {
                const std::vector<double> shared_values = shared_tables[i]->cal_overlap(origin, position);
                const std::vector<double> private_values = private_tables[i]->cal_overlap(origin, position);
                for (int ma = 0; ma < ma_count; ++ma)
                {
                    for (int mb = 0; mb < mb_count; ++mb)
                    {
                        const int index = ma * mb_count + mb;
                        const double expected = scalar[i]->cal_overlap(origin, position, ma, mb);
                        SharedRadialTablesTest::compare(shared_values.at(index), expected);
                        SharedRadialTablesTest::compare(private_values.at(index), expected);
                        SharedRadialTablesTest::compare(shared_tables[i]->cal_overlap(origin, position, ma, mb),
                                                        expected);
                    }
                }
                if (cal_deri)
                {
                    const std::vector<ModuleBase::Vector3<double>> shared_gradients
                        = shared_tables[i]->cal_grad_overlap(origin, position);
                    const std::vector<ModuleBase::Vector3<double>> private_gradients
                        = private_tables[i]->cal_grad_overlap(origin, position);
                    for (int ma = 0; ma < ma_count; ++ma)
                    {
                        for (int mb = 0; mb < mb_count; ++mb)
                        {
                            const int index = ma * mb_count + mb;
                            const ModuleBase::Vector3<double> gradient
                                = scalar[i]->cal_grad_overlap(origin, position, ma, mb);
                            SharedRadialTablesTest::compare(shared_gradients.at(index), gradient);
                            SharedRadialTablesTest::compare(private_gradients.at(index), gradient);
                            SharedRadialTablesTest::compare(
                                shared_tables[i]->cal_grad_overlap(origin, position, ma, mb),
                                gradient);
                        }
                    }
                }
            }
        }
        SharedRadialTablesTest::release(shared_tables);
    }
}

void compare_orb21(const bool require_shared, const bool cal_deri)
{
#ifdef __MPI
    const Parallel_Common::SharedMemoryContext sharing(MPI_COMM_WORLD);
#else
    const Parallel_Common::SharedMemoryContext sharing;
#endif
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(4);
    gaunt.init_Gaunt(4);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(0.001);
    bessel.cal_jlx(7, 405, 65);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (int cycle = 0; cycle < 2; ++cycle)
    {
        SCOPED_TRACE(cycle);
        const std::vector<Numerical_Orbital_Lm> basis = SharedRadialTablesTest::make_basis(cycle);
        std::vector<std::array<int, 3>> pairs{{{2, 3, 2}}, {{2, 3, 3}}, {{3, 2, 1}}};
        if (cycle == 1)
        {
            std::reverse(pairs.begin(), pairs.end());
        }
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> scalar;
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> private_tables;
        std::vector<std::unique_ptr<Center2_Orb::Orb21>> shared_tables;
        std::vector<Center2_Orb::Orb21*> private_tasks;
        std::vector<Center2_Orb::Orb21*> shared_tasks;
        for (const std::array<int, 3>& pair: pairs)
        {
            const Numerical_Orbital_Lm& left = basis[pair[0]];
            const Numerical_Orbital_Lm& middle = basis[pair[1]];
            const Numerical_Orbital_Lm& right = basis[pair[2]];
            scalar.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            private_tables.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            shared_tables.emplace_back(new Center2_Orb::Orb21(left, middle, right, &bessel, gaunt));
            scalar.back()->init_radial_table(cal_deri);
            private_tasks.push_back(private_tables.back().get());
            shared_tasks.push_back(shared_tables.back().get());
        }
        Center2_Orb::Orb21::init_radial_table(private_tasks, false, cal_deri);
        Center2_Orb::Orb21::init_radial_table(shared_tasks, false, sharing, cal_deri);
        ASSERT_TRUE(SharedRadialTablesTest::storage_matches(private_tables, false));
        ASSERT_TRUE(SharedRadialTablesTest::storage_matches(shared_tables, require_shared));
        for (std::size_t i = 0; i < pairs.size(); ++i)
        {
            SCOPED_TRACE(i);
            const Numerical_Orbital_Lm& left = basis[pairs[i][0]];
            const Numerical_Orbital_Lm& middle = basis[pairs[i][1]];
            const Numerical_Orbital_Lm& right = basis[pairs[i][2]];
            const double cutoff = std::min(left.getRcut(), middle.getRcut()) + right.getRcut();
            const int ma_count = 2 * left.getL() + 1;
            const int mm_count = 2 * middle.getL() + 1;
            const int mb_count = 2 * right.getL() + 1;
            const std::vector<ModuleBase::Vector3<double>> points
                = SharedRadialTablesTest::partition_positions(cutoff);
            for (const ModuleBase::Vector3<double>& position: points)
            {
                const std::vector<double> shared_values = shared_tables[i]->cal_overlap(origin, position);
                const std::vector<double> private_values = private_tables[i]->cal_overlap(origin, position);
                for (int ma = 0; ma < ma_count; ++ma)
                {
                    for (int mm = 0; mm < mm_count; ++mm)
                    {
                        for (int mb = 0; mb < mb_count; ++mb)
                        {
                            const int index = (ma * mm_count + mm) * mb_count + mb;
                            const double expected = scalar[i]->cal_overlap(origin, position, ma, mm, mb);
                            SharedRadialTablesTest::compare(shared_values.at(index), expected);
                            SharedRadialTablesTest::compare(private_values.at(index), expected);
                            SharedRadialTablesTest::compare(
                                shared_tables[i]->cal_overlap(origin, position, ma, mm, mb),
                                expected);
                        }
                    }
                }
                if (cal_deri)
                {
                    const std::vector<ModuleBase::Vector3<double>> shared_gradients
                        = shared_tables[i]->cal_grad_overlap(origin, position);
                    const std::vector<ModuleBase::Vector3<double>> private_gradients
                        = private_tables[i]->cal_grad_overlap(origin, position);
                    for (int ma = 0; ma < ma_count; ++ma)
                    {
                        for (int mm = 0; mm < mm_count; ++mm)
                        {
                            for (int mb = 0; mb < mb_count; ++mb)
                            {
                                const int index = (ma * mm_count + mm) * mb_count + mb;
                                const ModuleBase::Vector3<double> gradient
                                    = scalar[i]->cal_grad_overlap(origin, position, ma, mm, mb);
                                SharedRadialTablesTest::compare(shared_gradients.at(index), gradient);
                                SharedRadialTablesTest::compare(private_gradients.at(index), gradient);
                                SharedRadialTablesTest::compare(
                                    shared_tables[i]->cal_grad_overlap(origin, position, ma, mm, mb),
                                    gradient);
                            }
                        }
                    }
                }
            }
        }
        SharedRadialTablesTest::release(shared_tables);
    }
}
} // namespace

TEST_F(SharedRadialTablesTest, BesselTableLengthCoversTheRadialTables)
{
    const double dr = 0.01;
    const int kmesh = 65;
    const auto make = [dr, kmesh](const int l, const int nr) {
        std::vector<double> radial(nr);
        std::vector<double> rab(nr, dr);
        std::vector<double> values(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            const double r = ir * dr;
            const double tail = (nr - 1 - ir) * dr;
            radial[ir] = r;
            values[ir] = std::pow(r, l) * tail * tail * std::exp(-0.8 * r);
        }
        Numerical_Orbital_Lm orbital;
        orbital.set_orbital_info("X",
                                 0,
                                 l,
                                 0,
                                 nr,
                                 rab.data(),
                                 radial.data(),
                                 Numerical_Orbital_Lm::Psi_Type::Psi,
                                 values.data(),
                                 kmesh,
                                 0.1,
                                 dr,
                                 false,
                                 true,
                                 true);
        return orbital;
    };
    const Numerical_Orbital_Lm a = make(0, 152);
    const Numerical_Orbital_Lm b = make(1, 151);
    const double rmax = a.getRcut() + b.getRcut();
    ASSERT_EQ(static_cast<int>(rmax / dr) % 2, 1);
    const int needed = Center2_Orb::get_rmesh(a.getRcut(), b.getRcut(), dr);
    int former_length = static_cast<int>(rmax / dr) + 4;
    former_length += 1 - former_length % 2;
    EXPECT_LT(former_length, needed);
    const int length = Center2_Orb::get_bessel_table_length(rmax, dr);
    EXPECT_GE(length, needed);

    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(4);
    gaunt.init_Gaunt(4);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(dr * a.getDk());
    bessel.cal_jlx(3, length, kmesh);
    ModuleBase::Sph_Bessel_Recursive::D2 longer;
    longer.set_dx(dr * a.getDk());
    longer.cal_jlx(3, length + 8, kmesh);
    const std::vector<std::pair<const Numerical_Orbital_Lm*, const Numerical_Orbital_Lm*>> pairs{
        {&a, &b}, {&b, &a}, {&a, &a}, {&b, &b}};
    std::vector<std::unique_ptr<Center2_Orb::Orb11>> tables;
    std::vector<std::unique_ptr<Center2_Orb::Orb11>> reference;
    std::vector<Center2_Orb::Orb11*> tasks;
    std::vector<Center2_Orb::Orb11*> reference_tasks;
    for (const auto& pair: pairs)
    {
        tables.emplace_back(new Center2_Orb::Orb11(*pair.first, *pair.second, &bessel, gaunt));
        reference.emplace_back(new Center2_Orb::Orb11(*pair.first, *pair.second, &longer, gaunt));
        tasks.push_back(tables.back().get());
        reference_tasks.push_back(reference.back().get());
    }
    Center2_Orb::Orb11::init_radial_table(tasks, false, true);
    Center2_Orb::Orb11::init_radial_table(reference_tasks, false, true);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (std::size_t i = 0; i < pairs.size(); ++i)
    {
        const double cutoff = pairs[i].first->getRcut() + pairs[i].second->getRcut();
        for (const ModuleBase::Vector3<double>& position: SharedRadialTablesTest::positions(cutoff))
        {
            const std::vector<double> values = tables[i]->cal_overlap(origin, position);
            const std::vector<double> expected = reference[i]->cal_overlap(origin, position);
            ASSERT_EQ(values.size(), expected.size());
            for (std::size_t j = 0; j < values.size(); ++j)
            {
                SharedRadialTablesTest::compare(values.at(j), expected.at(j));
            }
        }
    }
}

TEST_F(SharedRadialTablesTest, BatchedMultiBatchAndTilesWithAndWithoutDerivatives)
{
    std::vector<Numerical_Orbital_Lm> basis;
    for (int l = 0; l <= 3; ++l)
    {
        basis.push_back(SharedRadialTablesTest::make_orbital(l, l, 101, 65));
    }
    basis.push_back(SharedRadialTablesTest::make_orbital(2, 4, 81, 65));
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(3);
    gaunt.init_Gaunt(3);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(0.001);
    bessel.cal_jlx(7, 405, 65);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (const bool cal_deri: {false, true})
    {
        SCOPED_TRACE(cal_deri);
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> reference;
        std::vector<std::unique_ptr<Center2_Orb::Orb11>> candidate;
        std::vector<Center2_Orb::Orb11*> tasks;
        for (int i = 0; i < 140; ++i)
        {
            const int left = i < 130 ? 1 : i % 5;
            const int right = i < 130 ? 2 : (i + 2) % 5;
            reference.emplace_back(new Center2_Orb::Orb11(basis[left], basis[right], &bessel, gaunt));
            candidate.emplace_back(new Center2_Orb::Orb11(basis[left], basis[right], &bessel, gaunt));
            reference.back()->init_radial_table(cal_deri);
            tasks.push_back(candidate.back().get());
        }
        Center2_Orb::Orb11::init_radial_table(tasks, false, cal_deri);
        for (int i = 0; i < 140; ++i)
        {
            const int left = i < 130 ? 1 : i % 5;
            const int right = i < 130 ? 2 : (i + 2) % 5;
            const int last_left = 2 * basis[left].getL();
            const int last_right = 2 * basis[right].getL();
            for (const double distance: {0.0, 0.037, 0.73, 1.91, 3.87, 4.2})
            {
                const ModuleBase::Vector3<double> position(0.8 * distance, 0.36 * distance, 0.48 * distance);
                for (const int ma: {0, last_left})
                {
                    for (const int mb: {0, last_right})
                    {
                        const double expected = reference[i]->cal_overlap(origin, position, ma, mb);
                        const double actual = candidate[i]->cal_overlap(origin, position, ma, mb);
                        SharedRadialTablesTest::compare(actual, expected);
                        if (cal_deri)
                        {
                            SharedRadialTablesTest::compare(candidate[i]->cal_grad_overlap(origin, position, ma, mb),
                                                            reference[i]->cal_grad_overlap(origin, position, ma, mb));
                        }
                    }
                }
            }
        }
    }
}

TEST_F(SharedRadialTablesTest, Orb21DeduplicatedSharedProductSurvivesOwnerChanges)
{
    const Numerical_Orbital_Lm left = SharedRadialTablesTest::make_orbital(1, 0, 101, 65);
    const Numerical_Orbital_Lm middle = SharedRadialTablesTest::make_orbital(2, 1, 101, 65);
    const Numerical_Orbital_Lm right = SharedRadialTablesTest::make_orbital(1, 2, 101, 65);
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(3);
    gaunt.init_Gaunt(3);
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(0.001);
    bessel.cal_jlx(7, 405, 65);

    Center2_Orb::Orb21 reference(left, middle, right, &bessel, gaunt);
    reference.init_radial_table(true);

    // Pre-shared nA path (as used by Matrix_Orbs21::init) + batched cal_deri=false.
    const auto shared_nA
        = std::make_shared<const Center2_Orb::Orb21::ProductOrbitals>(Center2_Orb::Orb21::build_nA_map(left, middle));
    Center2_Orb::Orb21 pre_shared(left, middle, right, &bessel, gaunt, shared_nA);
    Center2_Orb::Orb21::init_radial_table({&pre_shared}, false, false);

    const std::set<size_t> first_radials{72, 73, 74, 75, 76, 77};
    const std::set<size_t> second_radials{190, 191, 192, 193, 194, 195};
    std::unique_ptr<Center2_Orb::Orb21> first(new Center2_Orb::Orb21(left, middle, left, &bessel, gaunt));
    Center2_Orb::Orb21 survivor(left, middle, right, &bessel, gaunt);
    Center2_Orb::Orb21::init_radial_table({first.get(), &survivor}, first_radials, true);
    first.reset();
    survivor.init_radial_table(second_radials, true);

    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    for (const double distance: {0.73, 1.91})
    {
        const ModuleBase::Vector3<double> position(0.8 * distance, 0.36 * distance, 0.48 * distance);
        const std::vector<double> expected = reference.cal_overlap(origin, position);
        const std::vector<double> actual_pre = pre_shared.cal_overlap(origin, position);
        const std::vector<double> actual_surv = survivor.cal_overlap(origin, position);
        ASSERT_EQ(actual_pre.size(), expected.size());
        ASSERT_EQ(actual_surv.size(), expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i)
        {
            SharedRadialTablesTest::compare(actual_pre[i], expected[i]);
            SharedRadialTablesTest::compare(actual_surv[i], expected[i]);
        }
    }
}

TEST_F(SharedRadialTablesTest, PrivateOrb11)
{
    compare_orb11(false, true);
    compare_orb11(false, false);
}

TEST(Center2Orb21, OriginRequiresPreparedProducts)
{
    const Numerical_Orbital_Lm orbital = SharedRadialTablesTest::make_orbital(0, 0, 81);
    ORB_gaunt_table gaunt;
    gaunt.init_Gaunt_CH(0);
    gaunt.init_Gaunt(0);
    const Center2_Orb::Orb21 pair(orbital, orbital, orbital, nullptr, gaunt);
    EXPECT_THROW(pair.overlap_at_origin(), std::logic_error);
}

TEST(Center2Orb21, OriginMatchesFullTable)
{
    constexpr int bessel_lmax = 9;
    constexpr double bessel_step = 0.001;
    constexpr int radial_points = 405;
    constexpr int k_points = 65;
    constexpr int product_points = 101;
    constexpr int right_points = 81;
    ModuleBase::Sph_Bessel_Recursive::D2 bessel;
    bessel.set_dx(bessel_step);
    bessel.cal_jlx(bessel_lmax, radial_points, k_points);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    struct Channel
    {
        int abf_l;
        int left_l;
        int right_l;
        bool coupled;
    };
    const Channel channels[] = {
        {2, 1, 0, false}, // Below the triangle bound
        {2, 1, 1, true},  // Lower bound
        {2, 1, 2, false}, // Odd parity
        {2, 1, 3, true},  // Upper bound, right LCAO sets lmax
        {1, 2, 1, true},  // Left LCAO sets lmax
    };
    for (const Channel& channel: channels)
    {
        SCOPED_TRACE(testing::Message() << channel.abf_l << ", " << channel.left_l << ", " << channel.right_l);
        const int lcao_lmax = std::max(channel.left_l, channel.right_l);
        const int origin_lmax = std::max(channel.abf_l, lcao_lmax);
        const int full_lmax = channel.abf_l + lcao_lmax;
        ORB_gaunt_table origin_gaunt;
        origin_gaunt.init_Gaunt_CH(origin_lmax);
        origin_gaunt.init_Gaunt(origin_lmax);
        ORB_gaunt_table full_gaunt;
        full_gaunt.init_Gaunt_CH(full_lmax);
        full_gaunt.init_Gaunt(full_lmax);
        ASSERT_LT(origin_gaunt.get_Lmax_Gaunt_Coefficients(), full_gaunt.get_Lmax_Gaunt_Coefficients());

        const Numerical_Orbital_Lm abf = SharedRadialTablesTest::make_orbital(channel.abf_l, 0, product_points);
        const Numerical_Orbital_Lm left = SharedRadialTablesTest::make_orbital(channel.left_l, 1, product_points);
        const Numerical_Orbital_Lm right = SharedRadialTablesTest::make_orbital(channel.right_l, 2, right_points);
        Center2_Orb::Orb21 direct(abf, left, right, nullptr, origin_gaunt);
        Center2_Orb::Orb21 full(abf, left, right, &bessel, full_gaunt);
        Center2_Orb::Orb21::prepare_origin({&direct});
        full.init_radial_table();
        const std::vector<double> values = direct.overlap_at_origin();
        const std::vector<double> expected = full.cal_overlap(origin, origin);
        ASSERT_EQ(values.size(), expected.size());
        bool has_nonzero = false;
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            const double tol = 1e-14 * (1.0 + std::abs(expected[i]));
            EXPECT_NEAR(values[i], expected[i], tol) << "component " << i;
            has_nonzero = has_nonzero || values[i] != 0.0;
        }
        EXPECT_EQ(has_nonzero, channel.coupled);
    }
}

TEST_F(SharedRadialTablesTest, PrivateOrb21)
{
    compare_orb21(false, true);
    compare_orb21(false, false);
}

#ifdef __MPI
TEST_F(SharedRadialTablesTest, RequiredSharedOrb11)
{
    compare_orb11(true, true);
    compare_orb11(true, false);
}

TEST_F(SharedRadialTablesTest, RequiredSharedOrb21)
{
    compare_orb21(true, true);
    compare_orb21(true, false);
}
#endif

int main(int argc, char** argv)
{
    int processes = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
#ifdef __MPI
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
    Parallel_Reduce::reduce_max(result);
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
