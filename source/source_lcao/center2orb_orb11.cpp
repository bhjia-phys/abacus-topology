//=========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//=========================================================

#include "center2orb_orb11.h"

#include "center2orb.h"
#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/math_polyint.h"
#include "source_base/mathzone_add1.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_base/timer.h"
#include "source_base/ylm.h"

#ifdef __CUDA
#include "source_base/module_device/memory_op.h"

#include <ATen/core/tensor.h>
#include <ATen/kernels/blas.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
struct RadialPairPointers
{
    const double* left = nullptr;
    const double* right = nullptr;
};

RadialPairPointers select_radial_product(const Numerical_Orbital_Lm& left, const Numerical_Orbital_Lm& right)
{
    if (!left.get_psif().empty() && !right.get_psi_k2().empty())
    {
        return {left.get_psif().data(), right.get_psi_k2().data()};
    }
    if (!left.get_psi_k().empty() && !right.get_psi_k().empty())
    {
        return {left.get_psi_k().data(), right.get_psi_k().data()};
    }
    if (!left.get_psi_k2().empty() && !right.get_psif().empty())
    {
        return {left.get_psi_k2().data(), right.get_psif().data()};
    }
    return {nullptr, nullptr};
}
} // namespace

Center2_Orb::Orb11::Orb11(const Numerical_Orbital_Lm& nA_in,
                          const Numerical_Orbital_Lm& nB_in,
                          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                          const ORB_gaunt_table& MGT_in)
    : nA(nA_in), nB(nB_in), psb_(psb), MGT(MGT_in)
{
}

void Center2_Orb::Orb11::init_radial_table(const bool cal_deri)
{
    this->radial_storage_.reset();
    this->radial_offset_ = 0;
    this->radial_has_derivatives_ = cal_deri;

    const int rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    std::vector<double> empty_drs;
    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        if (cal_deri)
        {
            this->Table_dr[LAB].resize(rmesh, 0);
        }
        else
        {
            this->Table_dr.erase(LAB);
        }

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    rmesh,
                                    this->Table_r[LAB],
                                    cal_deri ? this->Table_dr[LAB] : empty_drs,
                                    psb_,
                                    cal_deri);
    }
}

void Center2_Orb::Orb11::init_radial_table(const std::set<size_t>& radials, const bool cal_deri)
{
    this->radial_storage_.reset();
    this->radial_offset_ = 0;
    this->radial_has_derivatives_ = cal_deri;

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    const size_t rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    std::set<size_t> radials_used;
    for (const size_t& ir: radials)
    {
        if (ir < rmesh)
        {
            radials_used.insert(ir);
        }
    }

    std::vector<double> empty_drs;
    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        if (cal_deri)
        {
            this->Table_dr[LAB].resize(rmesh, 0);
        }

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    radials_used,
                                    this->Table_r[LAB],
                                    cal_deri ? this->Table_dr[LAB] : empty_drs,
                                    psb_,
                                    cal_deri);
    }
}

void Center2_Orb::Orb11::init_radial_table(const std::vector<Orb11*>& orbitals,
                                           const bool use_gpu,
                                           const bool cal_deri)
{
    const Parallel_Common::SharedMemoryContext private_storage;
    init_radial_table(orbitals, use_gpu, private_storage, cal_deri);
}

void Center2_Orb::Orb11::init_radial_table(const std::vector<Orb11*>& orbitals,
                                           const bool use_gpu,
                                           const Parallel_Common::SharedMemoryContext& sharing,
                                           const bool cal_deri)
{
    ModuleBase::timer::start("Center2_Orb", "init_radial_table");
    const std::size_t parts = cal_deri ? 2 : 1;
    std::size_t elements = 0;
    std::uint64_t layout = 14695981039346656037ULL;
    layout = (layout ^ static_cast<std::uint64_t>(cal_deri ? 1 : 0)) * 1099511628211ULL;
    for (const Orb11* orbital: orbitals)
    {
        const double cutoff_a = orbital->nA.getRcut();
        const double cutoff_b = orbital->nB.getRcut();
        const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
        const int angular_difference = orbital->nA.getL() - orbital->nB.getL();
        const int first_l = std::abs(angular_difference);
        const int last_l = orbital->nA.getL() + orbital->nB.getL();
        const std::size_t channels = (last_l - first_l) / 2 + 1;
        const std::size_t count = parts * channels * static_cast<std::size_t>(rmesh);
        if (elements > std::numeric_limits<std::size_t>::max() - count)
        {
            throw std::overflow_error("radial table allocation size");
        }
        elements += count;
        const int fields[] = {orbital->nA.getL(),
                              orbital->nB.getL(),
                              orbital->nA.getType(),
                              orbital->nB.getType(),
                              orbital->nA.getChi(),
                              orbital->nB.getChi(),
                              orbital->nA.getNk(),
                              orbital->nB.getNk(),
                              rmesh};
        for (const int field: fields)
        {
            layout = (layout ^ static_cast<std::uint64_t>(field)) * 1099511628211ULL;
        }
        const double spacing = orbital->nA.getDk();
        std::uint64_t spacing_bits = 0;
        std::memcpy(&spacing_bits, &spacing, sizeof(spacing_bits));
        layout = (layout ^ spacing_bits) * 1099511628211ULL;
    }
    const std::function<void(double*, int, int)> initialize
        = [&orbitals, use_gpu, cal_deri](double* values, int rank, int size) {
              build_radial_tables(orbitals, use_gpu, values, rank, size, cal_deri);
          };
    const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> storage
        = sharing.build_parallel(elements, layout, initialize);
    if (storage)
    {
        std::size_t offset = 0;
        for (Orb11* orbital: orbitals)
        {
            const double cutoff_a = orbital->nA.getRcut();
            const double cutoff_b = orbital->nB.getRcut();
            const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
            const int angular_difference = orbital->nA.getL() - orbital->nB.getL();
            const int first_l = std::abs(angular_difference);
            const int last_l = orbital->nA.getL() + orbital->nB.getL();
            const std::size_t channels = (last_l - first_l) / 2 + 1;
            orbital->Table_r.clear();
            orbital->Table_dr.clear();
            orbital->radial_storage_ = storage;
            orbital->radial_offset_ = offset;
            orbital->radial_has_derivatives_ = cal_deri;
            offset += parts * channels * static_cast<std::size_t>(rmesh);
        }
    }
    ModuleBase::timer::end("Center2_Orb", "init_radial_table");
}

void Center2_Orb::Orb11::build_radial_tables(const std::vector<Orb11*>& orbitals,
                                             const bool use_gpu,
                                             double* shared_values,
                                             const int rank,
                                             const int size,
                                             const bool cal_deri)
{
    ModuleBase::timer::start("Center2_Orb", "build_radial_tables");
    if (orbitals.empty())
    {
        ModuleBase::timer::end("Center2_Orb", "build_radial_tables");
        return;
    }
#ifndef __CUDA
    if (use_gpu)
    {
        throw std::invalid_argument("GPU radial tables require a CUDA build");
    }
#else
    if (use_gpu)
    {
        container::kernels::createGpuBlasHandle();
    }
#endif
    const std::size_t stride = cal_deri ? 2 : 1;
    std::size_t offset = 0;
    // Group by quadrature grid and angular momentum. All orbitals in a batch
    // belong to one Matrix_Orbs object and share its immutable Bessel table.
    struct RadialTask
    {
        Orb11* orbital;
        double* values;
        double* derivatives;
    };
    using Grid = std::tuple<int, int, int, double>;
    std::map<Grid, std::vector<RadialTask>> groups;
    for (Orb11* orbital: orbitals)
    {
        if (orbital->psb_ != orbitals.front()->psb_)
        {
            throw std::invalid_argument("A radial batch must share its Bessel table");
        }
        const double cutoff_a = orbital->nA.getRcut();
        const double cutoff_b = orbital->nB.getRcut();
        const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
        const int kmesh = orbital->nA.getNk();
        const double dk = orbital->nA.getDk();
        const int first_l = std::abs(orbital->nA.getL() - orbital->nB.getL());
        const int last_l = orbital->nA.getL() + orbital->nB.getL();
        if (!shared_values)
        {
            orbital->radial_storage_.reset();
            orbital->radial_offset_ = 0;
            orbital->radial_has_derivatives_ = cal_deri;
            if (!cal_deri)
            {
                orbital->Table_dr.clear();
            }
        }
        for (int l = first_l; l <= last_l; l += 2)
        {
            RadialTask task{orbital, nullptr, nullptr};
            if (shared_values)
            {
                task.values = shared_values + offset;
                offset += static_cast<std::size_t>(rmesh);
                if (cal_deri)
                {
                    task.derivatives = shared_values + offset;
                    offset += static_cast<std::size_t>(rmesh);
                }
            }
            else
            {
                orbital->Table_r[l].resize(rmesh);
                task.values = orbital->Table_r[l].data();
                if (cal_deri)
                {
                    orbital->Table_dr[l].resize(rmesh);
                    task.derivatives = orbital->Table_dr[l].data();
                }
            }
            groups[Grid(l, kmesh, rmesh, dk)].push_back(task);
        }
    }

    for (const std::pair<const Grid, std::vector<RadialTask>>& group: groups)
    {
        const int l = std::get<0>(group.first);
        const int kmesh = std::get<1>(group.first);
        const int rmesh = std::get<2>(group.first);
        const double dk = std::get<3>(group.first);
        const std::vector<RadialTask>& tasks = group.second;
        const std::vector<std::vector<std::vector<double>>>& bessel = tasks.front().orbital->psb_->get_jlx();
        const double* kpoint = tasks.front().orbital->nA.getKpoint();
        // Bound all three workspace buffers together: at most 160 MiB, released
        // before returning to the SCF/LibRI contraction stages.
        constexpr std::size_t input_limit = 16 * 1024 * 1024 / sizeof(double);
        constexpr std::size_t table_limit = 128 * 1024 * 1024 / sizeof(double);
        constexpr std::size_t output_limit = 16 * 1024 * 1024 / sizeof(double);
        if (kmesh < 3 || kmesh % 2 == 0 || static_cast<std::size_t>(kmesh) > input_limit)
        {
            throw std::invalid_argument("Unsupported radial quadrature grid for batched tables");
        }
        const std::size_t radial_limit = std::min(table_limit / (stride * kmesh), output_limit / stride);
        // Assign contiguous cache-line-sized chunks, with the partial tail on the last writer.
        constexpr int chunk = 64 / sizeof(double);
        const int chunks = 1 + (rmesh - 1) / chunk;
        const int local = chunks / size + (rank < chunks % size);
        if (local == 0)
        {
            continue;
        }
        const int begin = chunk * (rank * (chunks / size) + std::min(rank, chunks % size));
        const int end = std::min<std::size_t>(rmesh, begin + std::size_t(local) * chunk);
        const int radial_block = std::min<std::size_t>(end - begin, radial_limit);
        const std::size_t batch_limit = std::min(input_limit / kmesh, output_limit / (stride * radial_block));
        const int batch_size = std::min<std::size_t>(tasks.size(), std::min<std::size_t>(128, batch_limit));
        const std::size_t input_size = static_cast<std::size_t>(batch_size) * kmesh;
        const std::size_t table_size = stride * static_cast<std::size_t>(radial_block) * kmesh;
        const std::size_t output_size = static_cast<std::size_t>(batch_size) * stride * radial_block;

        std::vector<double> simpson_weights(kmesh);
        const double w_end = dk * ModuleBase::FOUR_PI / 3.0;
        const double w_odd = 4.0 * w_end;
        const double w_even = 2.0 * w_end;
        simpson_weights[0] = w_end;
        simpson_weights[kmesh - 1] = w_end;
        for (int ik = 1; ik < kmesh - 1; ++ik)
        {
            simpson_weights[ik] = (ik & 1) ? w_odd : w_even;
        }

        std::vector<double> input(input_size);
        std::vector<double> table(table_size);
        std::vector<double> output(output_size);
        double* input_ptr = input.data();
        double* table_ptr = table.data();
        double* output_ptr = output.data();
#ifdef __CUDA
        std::unique_ptr<container::Tensor> workspace;
        if (use_gpu)
        {
            const int64_t workspace_size = input_size + table_size + output_size;
            const container::TensorShape shape({workspace_size});
            workspace.reset(
                new container::Tensor(container::DataType::DT_DOUBLE, container::DeviceType::GpuDevice, shape));
            input_ptr = workspace->data<double>();
            table_ptr = input_ptr + input_size;
            output_ptr = table_ptr + table_size;
        }
#endif
        const std::vector<std::vector<double>>& jl = bessel.at(l);
        const std::vector<std::vector<double>>* jlp1 = cal_deri ? &bessel.at(l + 1) : nullptr;
        const std::vector<std::vector<double>>* jlm1 = (cal_deri && l > 0) ? &bessel.at(l - 1) : nullptr;
        const double derivative_factor = -(l + 1.0) / (2 * l + 1.0);
        const double lower_factor = l / (l + 1.0);

        for (int radial_start = begin; radial_start < end; radial_start += radial_block)
        {
            const int rows = std::min(radial_block, end - radial_start);
            const int columns = static_cast<int>(stride) * rows;
            if (cal_deri)
            {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
                for (int ir = 0; ir < rows; ++ir)
                {
                    const int radial = radial_start + ir;
                    const double* jl_r = jl[radial].data();
                    const double* jlp1_r = (*jlp1)[radial].data();
                    const double* jlm1_r = jlm1 ? (*jlm1)[radial].data() : nullptr;
                    double* dst_val = &table[static_cast<std::size_t>(2 * ir) * kmesh];
                    double* dst_der = &table[static_cast<std::size_t>(2 * ir + 1) * kmesh];
                    std::memcpy(dst_val, jl_r, sizeof(double) * static_cast<std::size_t>(kmesh));
                    if (jlm1_r)
                    {
                        for (int ik = 0; ik < kmesh; ++ik)
                        {
                            dst_der[ik] = derivative_factor * kpoint[ik] * (jlp1_r[ik] - lower_factor * jlm1_r[ik]);
                        }
                    }
                    else
                    {
                        for (int ik = 0; ik < kmesh; ++ik)
                        {
                            dst_der[ik] = derivative_factor * kpoint[ik] * jlp1_r[ik];
                        }
                    }
                }
            }
            else
            {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
                for (int ir = 0; ir < rows; ++ir)
                {
                    const int radial = radial_start + ir;
                    std::memcpy(&table[static_cast<std::size_t>(ir) * kmesh],
                                jl[radial].data(),
                                sizeof(double) * static_cast<std::size_t>(kmesh));
                }
            }
#ifdef __CUDA
            if (use_gpu)
            {
                const std::size_t count = static_cast<std::size_t>(columns) * kmesh;
                base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
                    table_ptr,
                    table.data(),
                    count);
            }
#endif
            for (std::size_t start = 0; start < tasks.size(); start += batch_size)
            {
                const int count = std::min<std::size_t>(batch_size, tasks.size() - start);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && count >= 8)
#endif
                for (int it = 0; it < count; ++it)
                {
                    const Orb11& orbital = *tasks[start + it].orbital;
                    const RadialPairPointers pair = select_radial_product(orbital.nA, orbital.nB);
                    double* dst = &input[static_cast<std::size_t>(it) * kmesh];
                    if (pair.left && pair.right)
                    {
                        for (int ik = 0; ik < kmesh; ++ik)
                        {
                            dst[ik] = pair.left[ik] * pair.right[ik] * simpson_weights[ik];
                        }
                    }
                    else
                    {
                        std::fill_n(dst, kmesh, 0.0);
                    }
                }
#ifdef __CUDA
                if (use_gpu)
                {
                    const std::size_t sync_size = static_cast<std::size_t>(count) * kmesh;
                    base_device::memory::
                        synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(input_ptr,
                                                                                                          input.data(),
                                                                                                          sync_size);
                }
#endif
#ifdef __CUDA
                if (use_gpu)
                {
                    const double one = 1.0;
                    const double zero = 0.0;
                    container::kernels::blas_gemm<double, container::DEVICE_GPU>()('T',
                                                                                   'N',
                                                                                   columns,
                                                                                   count,
                                                                                   kmesh,
                                                                                   &one,
                                                                                   table_ptr,
                                                                                   kmesh,
                                                                                   input_ptr,
                                                                                   kmesh,
                                                                                   &zero,
                                                                                   output_ptr,
                                                                                   columns);
                }
                else
#endif
                {
#ifdef _OPENMP
                    const int max_threads = omp_in_parallel() ? 1 : omp_get_max_threads();
#else
                    const int max_threads = 1;
#endif
                    const std::size_t work = static_cast<std::size_t>(columns) * static_cast<std::size_t>(count)
                                             * static_cast<std::size_t>(kmesh);
                    if (max_threads > 1 && work >= 65536)
                    {
                        if (columns >= count && columns >= 16)
                        {
                            constexpr int col_align = 8; // 64-byte cache line of doubles
                            const int num_chunks = (columns + col_align - 1) / col_align;
                            const int nthreads = std::min(max_threads, num_chunks);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
                            {
#ifdef _OPENMP
                                const int tid = omp_get_thread_num();
                                const int nt = omp_get_num_threads();
#else
                                const int tid = 0;
                                const int nt = 1;
#endif
                                const int chunk_begin = static_cast<int>((static_cast<std::size_t>(num_chunks) * tid) / nt);
                                const int chunk_end = static_cast<int>((static_cast<std::size_t>(num_chunks) * (tid + 1)) / nt);
                                const int c0 = chunk_begin * col_align;
                                const int c1 = std::min(columns, chunk_end * col_align);
                                const int mc = c1 - c0;
                                if (mc > 0)
                                {
                                    BlasConnector::gemm_cm('T',
                                                           'N',
                                                           mc,
                                                           count,
                                                           kmesh,
                                                           1.0,
                                                           table_ptr + static_cast<std::size_t>(c0) * kmesh,
                                                           kmesh,
                                                           input_ptr,
                                                           kmesh,
                                                           0.0,
                                                           output_ptr + c0,
                                                           columns,
                                                           base_device::AbacusDevice_t::CpuDevice);
                                }
                            }
                        }
                        else
                        {
                            const int nthreads = std::min(max_threads, count);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
                            {
#ifdef _OPENMP
                                const int tid = omp_get_thread_num();
                                const int nt = omp_get_num_threads();
#else
                                const int tid = 0;
                                const int nt = 1;
#endif
                                const int n0 = static_cast<int>((static_cast<std::size_t>(count) * tid) / nt);
                                const int n1 = static_cast<int>((static_cast<std::size_t>(count) * (tid + 1)) / nt);
                                const int nc = n1 - n0;
                                if (nc > 0)
                                {
                                    BlasConnector::gemm_cm('T',
                                                           'N',
                                                           columns,
                                                           nc,
                                                           kmesh,
                                                           1.0,
                                                           table_ptr,
                                                           kmesh,
                                                           input_ptr + static_cast<std::size_t>(n0) * kmesh,
                                                           kmesh,
                                                           0.0,
                                                           output_ptr + static_cast<std::size_t>(n0) * columns,
                                                           columns,
                                                           base_device::AbacusDevice_t::CpuDevice);
                                }
                            }
                        }
                    }
                    else
                    {
                        BlasConnector::gemm_cm('T',
                                               'N',
                                               columns,
                                               count,
                                               kmesh,
                                               1.0,
                                               table_ptr,
                                               kmesh,
                                               input_ptr,
                                               kmesh,
                                               0.0,
                                               output_ptr,
                                               columns,
                                               base_device::AbacusDevice_t::CpuDevice);
                    }
                }
#ifdef __CUDA
                if (use_gpu)
                {
                    const std::size_t sync_size = static_cast<std::size_t>(count) * columns;
                    base_device::memory::
                        synchronize_memory_op<double, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(output.data(),
                                                                                                          output_ptr,
                                                                                                          sync_size);
                }
#endif
                if (cal_deri)
                {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && count >= 8)
#endif
                    for (int it = 0; it < count; ++it)
                    {
                        double* values = tasks[start + it].values;
                        double* derivatives = tasks[start + it].derivatives;
                        const double* src = &output[static_cast<std::size_t>(it) * columns];
                        for (int ir = 0; ir < rows; ++ir)
                        {
                            values[radial_start + ir] = src[2 * ir];
                            derivatives[radial_start + ir] = src[2 * ir + 1];
                        }
                    }
                }
                else
                {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && count >= 8)
#endif
                    for (int it = 0; it < count; ++it)
                    {
                        std::memcpy(tasks[start + it].values + radial_start,
                                    &output[static_cast<std::size_t>(it) * columns],
                                    sizeof(double) * static_cast<std::size_t>(rows));
                    }
                }
            }
        }
        // Preserve the analytic R=0 convention used by cal_overlap.
        if (begin == 0 && l > 0)
        {
            std::vector<double> kpow(kmesh);
            for (int ik = 0; ik < kmesh; ++ik)
            {
                kpow[ik] = std::pow(kpoint[ik], l);
            }
            const double pref = ModuleBase::FOUR_PI / ModuleBase::Mathzone_Add1::dualfac(2 * l + 1);
            const std::size_t ntasks = tasks.size();
#ifdef _OPENMP
#pragma omp parallel if (!omp_in_parallel() && ntasks >= 8)
#endif
            {
                std::vector<double> integrand(kmesh);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (std::size_t it = 0; it < ntasks; ++it)
                {
                    const RadialTask& task = tasks[it];
                    const Orb11* orbital = task.orbital;
                    const RadialPairPointers pair = select_radial_product(orbital->nA, orbital->nB);
                    if (pair.left && pair.right)
                    {
                        for (int ik = 0; ik < kmesh; ++ik)
                        {
                            integrand[ik] = pair.left[ik] * pair.right[ik] * kpow[ik];
                        }
                    }
                    else
                    {
                        std::fill_n(integrand.data(), kmesh, 0.0);
                    }
                    double integral = 0.0;
                    ModuleBase::Integral::Simpson_Integral(kmesh, integrand.data(), dk, integral);
                    task.values[0] = pref * integral;
                }
            }
        }
    }
    ModuleBase::timer::end("Center2_Orb", "build_radial_tables");
}

const double* Center2_Orb::Orb11::radial_values(const int l, const int rmesh, const bool derivative) const
{
    if (!this->radial_storage_)
    {
        const std::map<int, std::vector<double>>& tables = derivative ? this->Table_dr : this->Table_r;
        return tables.at(l).data();
    }
    if (derivative && !this->radial_has_derivatives_)
    {
        throw std::out_of_range("Center2_Orb::Orb11 radial derivative table was not initialized");
    }
    const int angular_difference = this->nA.getL() - this->nB.getL();
    const int first_l = std::abs(angular_difference);
    const std::size_t channel = static_cast<std::size_t>((l - first_l) / 2);
    const std::size_t stride = this->radial_has_derivatives_ ? 2 : 1;
    const std::size_t part = derivative ? 1 : 0;
    const std::size_t offset = this->radial_offset_ + (stride * channel + part) * static_cast<std::size_t>(rmesh);
    return this->radial_storage_->data() + offset;
}

double Center2_Orb::Orb11::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                       const ModuleBase::Vector3<double>& RB,
                                       const int& mA,
                                       const int& mB) const
{
    if (!this->radial_storage_ && this->Table_r.empty())
    {
        return 0.0;
    }

    const double tiny1 = 1e-12; // why 1e-12?
    const double tiny2 = 1e-10; // why 1e-10?

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return 0.0;
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    std::vector<double> rly;
    ModuleBase::Ylm::rl_sph_harm(LA + LB, // max LAB
                                 delta_R.x,
                                 delta_R.y,
                                 delta_R.z,
                                 rly);

    double overlap = 0.0;
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int LAB = first_l; LAB <= last_l; LAB += 2)
    {
        const double* values = this->radial_values(LAB, rmesh, false);
        const double distance_power = std::pow(distance, LAB);
        const int phase = (LA - LB - LAB) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double Interp_Tlm = (distance > tiny2)
                                      ? ModuleBase::PolyInt::Polynomial_Interpolation(values, rmesh, dr_, distance)
                                      : values[0];

        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            if (0 == ylm_solid)
            {
                continue;
            }
            const double ylm_real = (distance > tiny2) ? ylm_solid / distance_power : ylm_solid;

            overlap += i_exp * Gaunt_real_A_B_AB * Interp_Tlm * ylm_real;
        }
    }

    return overlap;
}

ModuleBase::Vector3<double> Center2_Orb::Orb11::cal_grad_overlap( // caoyu add 2021-11-19
    const ModuleBase::Vector3<double>& RA,
    const ModuleBase::Vector3<double>& RB,
    const int& mA,
    const int& mB) const
{
    if (!this->radial_storage_ && this->Table_r.empty())
    {
        return ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    }

    const double tiny1 = 1e-12; // same as `cal_overlap`
    const double tiny2 = 1e-10; // same as `cal_overlap`

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    const int LAB2 = (LA + LB + 1) * (LA + LB + 1);
    std::vector<double> rly(LAB2);
    std::vector<ModuleBase::Vector3<double>> grly;
    std::vector<double> tmp_grly(LAB2 * 3);
    ModuleBase::Ylm::grad_rl_sph_harm(LA + LB, delta_R.x, delta_R.y, delta_R.z, rly.data(), tmp_grly.data());
    grly.reserve(LAB2);
    for (int i = 0; i < LAB2; ++i)
    {
        grly.emplace_back(tmp_grly[i * 3], tmp_grly[i * 3 + 1], tmp_grly[i * 3 + 2]);
    }

    ModuleBase::Vector3<double> grad_overlap(0.0, 0.0, 0.0);

    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int LAB = first_l; LAB <= last_l; LAB += 2)
    {
        const double* values = this->radial_values(LAB, rmesh, false);
        const double distance_power = std::pow(distance, LAB);
        const int phase = (LA - LB - LAB) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double Interp_Tlm = (distance > tiny2)
                                      ? ModuleBase::PolyInt::Polynomial_Interpolation(values, rmesh, dr_, distance)
                                      : values[0];
        const double* derivatives = this->radial_values(LAB, rmesh, true);
        const double grad_Interp_Tlm
            = (distance > tiny2)
                  ? ModuleBase::PolyInt::Polynomial_Interpolation(derivatives, rmesh, dr_, distance)
                        - Interp_Tlm * LAB / distance
                  : 0.0;
        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            const double ylm_real = (distance > tiny2) ? ylm_solid / distance_power : ylm_solid;

            const ModuleBase::Vector3<double> gylm_solid = grly[idx3];
            const ModuleBase::Vector3<double> gylm_real
                = (distance > tiny2) ? gylm_solid / distance_power : gylm_solid;

            grad_overlap += i_exp * Gaunt_real_A_B_AB
                            * (Interp_Tlm * gylm_real + grad_Interp_Tlm * ylm_real * delta_R / distance);
        }
    }

    return grad_overlap;
}

template <typename T>
std::vector<T> Center2_Orb::Orb11::contract_angular(const std::vector<T>& components) const
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int count_A = 2 * LA + 1;
    const int count_B = 2 * LB + 1;
    const int count = count_A * count_B;
    std::vector<T> result(count);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int ma = 0; ma < count_A; ++ma)
    {
        const int idx_A = this->MGT.get_lm_index(LA, ma);
        for (int mb = 0; mb < count_B; ++mb)
        {
            const int idx_B = this->MGT.get_lm_index(LB, mb);
            const double* coefficients = &this->MGT.Gaunt_Coefficients(idx_A, idx_B, 0);
            T& value = result[ma * count_B + mb];
            // Keep the scalar path's angular-momentum accumulation order.
            for (int l = first_l; l <= last_l; l += 2)
            {
                for (int m = 0; m <= 2 * l; ++m)
                {
                    const int idx = this->MGT.get_lm_index(l, m);
                    if (coefficients[idx] != 0.0)
                    {
                        value += coefficients[idx] * components[idx];
                    }
                }
            }
        }
    }
    return result;
}

std::vector<double> Center2_Orb::Orb11::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                                    const ModuleBase::Vector3<double>& RB) const
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int count = (2 * LA + 1) * (2 * LB + 1);
    if (!this->radial_storage_ && this->Table_r.empty())
    {
        return std::vector<double>(count);
    }

    const double tiny1 = 1e-12;
    const double tiny2 = 1e-10;
    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = distance_true >= tiny1 ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > RcutA + RcutB)
    {
        return std::vector<double>(count);
    }

    const int lmax = LA + LB;
    std::vector<double> rly;
    ModuleBase::Ylm::rl_sph_harm(lmax, delta_R.x, delta_R.y, delta_R.z, rly);
    const int angular_count = (lmax + 1) * (lmax + 1);
    std::vector<double> components(angular_count);
    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, this->dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int l = first_l; l <= last_l; l += 2)
    {
        const double* values = this->radial_values(l, rmesh, false);
        const double distance_power = std::pow(distance, l);
        const int phase = (LA - LB - l) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double radial = distance > tiny2
                                  ? ModuleBase::PolyInt::Polynomial_Interpolation(values, rmesh, dr_, distance)
                                  : values[0];
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int idx = this->MGT.get_lm_index(l, m);
            const double angular = distance > tiny2 ? rly[idx] / distance_power : rly[idx];
            components[idx] = i_exp * radial * angular;
        }
    }
    return this->contract_angular(components);
}

std::vector<ModuleBase::Vector3<double>> Center2_Orb::Orb11::cal_grad_overlap(
    const ModuleBase::Vector3<double>& RA,
    const ModuleBase::Vector3<double>& RB) const
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int count = (2 * LA + 1) * (2 * LB + 1);
    if (!this->radial_storage_ && this->Table_r.empty())
    {
        return std::vector<ModuleBase::Vector3<double>>(count);
    }

    const double tiny1 = 1e-12;
    const double tiny2 = 1e-10;
    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = distance_true >= tiny1 ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > RcutA + RcutB)
    {
        return std::vector<ModuleBase::Vector3<double>>(count);
    }

    const int lmax = LA + LB;
    const int angular_count = (lmax + 1) * (lmax + 1);
    const int gradient_count = 3 * angular_count;
    std::vector<double> rly(angular_count);
    std::vector<double> grly(gradient_count);
    ModuleBase::Ylm::grad_rl_sph_harm(lmax, delta_R.x, delta_R.y, delta_R.z, rly.data(), grly.data());
    std::vector<ModuleBase::Vector3<double>> components(angular_count);
    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, this->dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int l = first_l; l <= last_l; l += 2)
    {
        const double* values = this->radial_values(l, rmesh, false);
        const double distance_power = std::pow(distance, l);
        const int phase = (LA - LB - l) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double radial = distance > tiny2
                                  ? ModuleBase::PolyInt::Polynomial_Interpolation(values, rmesh, dr_, distance)
                                  : values[0];
        const double* derivatives = this->radial_values(l, rmesh, true);
        const double derivative
            = distance > tiny2
                  ? ModuleBase::PolyInt::Polynomial_Interpolation(derivatives, rmesh, dr_, distance)
                        - radial * l / distance
                  : 0.0;
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int idx = this->MGT.get_lm_index(l, m);
            const double angular = distance > tiny2 ? rly[idx] / distance_power : rly[idx];
            const int offset = 3 * idx;
            const ModuleBase::Vector3<double> solid_gradient(grly[offset], grly[offset + 1], grly[offset + 2]);
            const ModuleBase::Vector3<double> angular_gradient
                = distance > tiny2 ? solid_gradient / distance_power : solid_gradient;
            components[idx] = i_exp * (radial * angular_gradient + derivative * angular * delta_R / distance);
        }
    }
    return this->contract_angular(components);
}
