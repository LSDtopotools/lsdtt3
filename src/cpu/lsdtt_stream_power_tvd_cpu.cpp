// lsdtt_stream_power_tvd_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_stream_power_tvd_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../utils/lsdtt_grid_neighbours.hpp"
#include "lsdtt_stream_power_cpu.hpp"

namespace lsdtt
{

lsdtt_fluvial_courant_report compute_d8_fluvial_courant(
    const lsdtt_raster_cpu&   dem,
    const lsdtt_flowinfo&     flow,
    float K,
    float m,
    float n,
    float dt,
    float incision_threshold_area,
    bool  divide_area_by_dx,
    float slope_clamp,
    int   drainage_area_moving_average_kernel_size_pixels,
    const std::string& boundary_conditions,
    const std::vector<float>& erodibility_field,
    bool multiply_stream_power_term_by_w_over_dx,
    float channel_width_w)
{
    const lsdtt_raster_meta& meta = dem.get_meta();
    const std::int64_t n_cells = static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;
    if (!erodibility_field.empty() && erodibility_field.size() != static_cast<std::size_t>(n_cells))
        throw std::invalid_argument("compute_d8_fluvial_courant: erodibility_field size mismatch");
    if (multiply_stream_power_term_by_w_over_dx &&
        (!(channel_width_w > 0.0f) || !std::isfinite(channel_width_w)))
        throw std::invalid_argument(
            "channel_width_w must be finite and positive when the width correction is enabled");

    // The parameters below mirror compute_d8_stream_power_incision exactly, so the
    // report describes the step that kernel takes.
    const double dx = meta.cell_size;
    const double dx_diag = dx * grid::k_sqrt2_d;
    const double width_factor = multiply_stream_power_term_by_w_over_dx
        ? static_cast<double>(channel_width_w) / dx : 1.0;
    const bool n_is_one = std::abs(n - 1.0f) < 1e-6f;
    const std::vector<double> area_d = compute_d8_stream_power_drainage_area(
        dem, flow, drainage_area_moving_average_kernel_size_pixels, boundary_conditions);
    const std::vector<float>& z = dem.get_data();

    lsdtt_fluvial_courant_report out;
    for (std::int64_t flat = 0; flat < n_cells; ++flat)
    {
        if (flow.is_outlet_unchecked(flat) || !flow.is_valid_cell(flat)) continue;
        const std::int64_t recv = flow.receiver_of_unchecked(flat);
        if (recv < 0 || recv >= n_cells) continue;
        double area = area_d[static_cast<std::size_t>(flat)];
        if (divide_area_by_dx) area /= dx;
        if (incision_threshold_area > 0.0f && area < static_cast<double>(incision_threshold_area))
            continue;
        const double drop = static_cast<double>(z[static_cast<std::size_t>(flat)])
                          - z[static_cast<std::size_t>(recv)];
        if (!(drop > 0.0)) continue;   // the kernel does not erode this cell
        const double L = (flow.receiver_dir_of_unchecked(flat) & 1u) ? dx_diag : dx;
        const double K_i = erodibility_field.empty() ? K : erodibility_field[static_cast<std::size_t>(flat)];
        double c = K_i * width_factor * std::pow(area, static_cast<double>(m));
        if (!n_is_one)
        {
            const double S = std::max(drop / L, static_cast<double>(slope_clamp));
            c *= n * std::pow(S, static_cast<double>(n) - 1.0);
        }
        const double C = c * dt / L;
        ++out.n_incising_cells;
        if (C > 1.0) ++out.n_courant_above_one;
        if (C > out.max_courant_number) out.max_courant_number = C;
    }
    return out;
}

} // namespace lsdtt

// =============================================================================
// The explicit TVD scheme in the chi coordinate (see the header).
// =============================================================================

#include "../utils/lsdtt_thread_utils.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace lsdtt
{

lsdtt_stream_power_tvd_result compute_d8_stream_power_incision_tvd(
    std::vector<double>&            z,
    const lsdtt_raster_cpu&         z_start,
    const lsdtt_flowinfo&           flow,
    float K,
    float m,
    float n,
    double dt,
    float incision_threshold_area,
    bool  divide_area_by_dx,
    float slope_clamp,
    int   drainage_area_moving_average_kernel_size_pixels,
    const std::string&              boundary_conditions,
    const std::vector<float>&       erodibility_field,
    bool  multiply_stream_power_term_by_w_over_dx,
    float channel_width_w,
    const std::vector<double>&      forcing_rate,
    const std::vector<std::int64_t>& fixed_cells,
    const lsdtt_stream_power_tvd_options& options)
{
    const lsdtt_raster_meta& meta = z_start.get_meta();
    const std::int64_t n_cells = static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;
    const std::size_t N = static_cast<std::size_t>(n_cells);
    if (!(options.cfl_safety > 0.0 && options.cfl_safety <= 1.0))
        throw std::invalid_argument("fluvial_cfl_safety must be in (0, 1]");
    if (!(dt >= 0.0) || !std::isfinite(dt))
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: dt must be finite and >= 0");
    if (!(n > 0.0f) || !(K > 0.0f))
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: K and n must be positive");
    if (!erodibility_field.empty() && erodibility_field.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: erodibility_field size mismatch");
    if (!forcing_rate.empty() && forcing_rate.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: forcing_rate size mismatch");
    if (multiply_stream_power_term_by_w_over_dx &&
        (!(channel_width_w > 0.0f) || !std::isfinite(channel_width_w)))
        throw std::invalid_argument(
            "channel_width_w must be finite and positive when the width correction is enabled");

    if (z.size() != N)
        throw std::invalid_argument("compute_d8_stream_power_incision_tvd: z must hold the start "
                                    "elevations, one per cell");
    const std::vector<double> zs = z;          // the start of the step
    const std::vector<std::uint8_t>& valid = z_start.get_mask();

    // ---------------------------------------------------------------- prepare
    // The same drainage area, threshold, erodibility and link lengths as the
    // implicit kernel (compute_d8_stream_power_incision).
    const double dx = meta.cell_size;
    const double dx_diag = dx * grid::k_sqrt2_d;
    const double width_factor = multiply_stream_power_term_by_w_over_dx
        ? static_cast<double>(channel_width_w) / dx : 1.0;
    const double nd = n;
    const bool n_is_one = std::abs(n - 1.0f) < 1e-6f;
    const std::vector<double> area_d = compute_d8_stream_power_drainage_area(
        z_start, flow, drainage_area_moving_average_kernel_size_pixels, boundary_conditions);

    std::vector<std::uint8_t> is_fixed(N, 0u);
    for (const std::int64_t f : fixed_cells)
        if (f >= 0 && f < n_cells) is_fixed[static_cast<std::size_t>(f)] = 1u;

    // Incising cells, in flat order (so every derived ordering is deterministic).
    std::vector<std::int64_t> cell_of;            // compact -> flat
    std::vector<std::int64_t> compact(N, -1);     // flat -> compact
    std::vector<double> area_of;                  // for the donor choice
    std::vector<double> dchi, kam_pow;            // dchi_d, and kam^(1/n) (sigma = S kam^(1/n))
    for (std::int64_t flat = 0; flat < n_cells; ++flat)
    {
        const std::size_t i = static_cast<std::size_t>(flat);
        if (is_fixed[i] || !flow.is_valid_cell(flat) || flow.is_outlet_unchecked(flat)) continue;
        const std::int64_t recv = flow.receiver_of_unchecked(flat);
        if (recv < 0 || recv >= n_cells || recv == flat) continue;
        double area = area_d[i];
        if (divide_area_by_dx) area /= dx;
        if (incision_threshold_area > 0.0f && area < static_cast<double>(incision_threshold_area))
            continue;
        const double L = (flow.receiver_dir_of_unchecked(flat) & 1u) ? dx_diag : dx;
        const double K_i = erodibility_field.empty() ? K : erodibility_field[i];
        const double kam = K_i * width_factor * std::pow(area, static_cast<double>(m));
        if (!(kam > 0.0) || !std::isfinite(kam))
            throw std::invalid_argument("compute_d8_stream_power_incision_tvd: K w a^m must be finite "
                                        "and positive on every incising cell");
        compact[i] = static_cast<std::int64_t>(cell_of.size());
        cell_of.push_back(flat);
        area_of.push_back(area);
        const double kp = n_is_one ? kam : std::pow(kam, 1.0 / nd);
        kam_pow.push_back(kp);
        dchi.push_back(L / kp);
    }
    const std::size_t M = cell_of.size();

    // Stencil: d (receiver, flat), dd (receiver's receiver, flat, only when d
    // incises), u (the donor with the largest area, ties to the smallest flat).
    std::vector<std::int64_t> d_of(M), dd_of(M, -1);
    std::vector<std::int64_t> u_of(M, -1);         // compact index of the donor
    std::vector<double> dchi_dd(M, 0.0);
    for (std::size_t k = 0; k < M; ++k)
    {
        const std::int64_t flat = cell_of[k];
        const std::int64_t d = flow.receiver_of_unchecked(flat);
        d_of[k] = d;
        const std::int64_t kd = compact[static_cast<std::size_t>(d)];
        if (kd >= 0)
        {
            dd_of[k] = flow.receiver_of_unchecked(d);
            dchi_dd[k] = dchi[static_cast<std::size_t>(kd)];
            // Donor candidate for d: this cell. Flat order makes ties go to the
            // smallest flat index.
            std::int64_t& best = u_of[static_cast<std::size_t>(kd)];
            if (best < 0 || area_of[k] > area_of[static_cast<std::size_t>(best)])
                best = static_cast<std::int64_t>(k);
        }
    }

    lsdtt_stream_power_tvd_result out;
    out.n_incising_cells = static_cast<std::int64_t>(M);
    for (std::size_t k = 0; k < M; ++k)
        if (u_of[k] < 0 || dd_of[k] < 0) ++out.n_first_order_cells;

    const double* const f = forcing_rate.empty() ? nullptr : forcing_rate.data();
    const int n_threads = resolve_thread_count(options.n_threads);

    // sigma_floor for cell k is slope_clamp * kam_pow[k].
    auto sigma_of = [&](const std::vector<double>& zz, std::size_t k) -> double
    {
        return (zz[static_cast<std::size_t>(cell_of[k])] - zz[static_cast<std::size_t>(d_of[k])]) / dchi[k];
    };
    // The largest stable step rate (1 / time) on the state zz: h <= cfl_safety / rate.
    auto step_rate = [&](const std::vector<double>& zz) -> double
    {
        double rate = 0.0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(max:rate) num_threads(n_threads)
#endif
        for (std::int64_t kk = 0; kk < static_cast<std::int64_t>(M); ++kk)
        {
            const std::size_t k = static_cast<std::size_t>(kk);
            double r;
            if (n_is_one) r = 1.0 / dchi[k];
            else
            {
                const double s = sigma_of(zz, k);
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                if (nd > 1.0)
                    r = s > 0.0 ? nd * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k] : 0.0;
                else
                    r = 2.0 * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k];
            }
            rate = std::max(rate, r);
        }
        return rate;
    };

    {
        // The Courant number lambda dt / dchi: rate * dt for n >= 1, (n / 2) rate dt for n < 1.
        const double to_courant = (n_is_one || nd > 1.0) ? dt : 0.5 * nd * dt;
        const double r0 = step_rate(z);
        out.max_courant_number_at_dt = r0 * to_courant;
        std::int64_t above = 0;
        for (std::size_t k = 0; k < M; ++k)
        {
            double r;
            if (n_is_one) r = 1.0 / dchi[k];
            else
            {
                const double s = sigma_of(z, k);
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                r = nd > 1.0 ? (s > 0.0 ? nd * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k] : 0.0)
                             : 2.0 * std::pow(std::max(s, floor_k), nd - 1.0) / dchi[k];
            }
            if (r * to_courant > 1.0) ++above;
        }
        out.n_courant_above_one = above;
    }
    if (dt == 0.0) return out;

    // A link whose drop is below `tiny` does not erode. 1e-292 m has no physical
    // meaning, and below it a reach decaying toward a base level at exactly 0 m
    // enters the subnormal range, where a double keeps too few bits for any
    // update to preserve the sign of a link (a pit formed at 5e-321 m). Above it
    // every quantity in the update is a normal double.
    const double tiny = std::numeric_limits<double>::min() / std::numeric_limits<double>::epsilon();

    std::vector<double> znew = z;
    double t = 0.0;
    int n_sub_fixed = 0;
    if (n_is_one)
    {
        const double rate = step_rate(z);
        n_sub_fixed = std::max(1, static_cast<int>(std::ceil(dt * rate / options.cfl_safety - 1e-12)));
    }
    const flux_limiter lim = options.limiter;
    std::int64_t clamps = 0;
    while (t < dt)
    {
        double h;
        if (n_is_one) h = dt / n_sub_fixed;
        else
        {
            const double rate = step_rate(z);
            const int k_left = rate > 0.0
                ? std::max(1, static_cast<int>(std::ceil((dt - t) * rate / options.cfl_safety - 1e-12)))
                : 1;
            h = (dt - t) / k_left;
        }
        const bool last = (n_is_one && out.n_substeps + 1 == n_sub_fixed) || (!n_is_one && t + h >= dt * (1.0 - 1e-15));
        const double t_next = last ? dt : t + h;
        h = t_next - t;

        // Cells the scheme does not update move with their forcing.
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
        for (std::int64_t flat = 0; flat < n_cells; ++flat)
        {
            const std::size_t i = static_cast<std::size_t>(flat);
            if (compact[i] < 0 && valid[i]) znew[i] = zs[i] + (f ? f[i] : 0.0) * t_next;
        }

        std::int64_t clamps_here = 0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:clamps_here) num_threads(n_threads)
#endif
        for (std::int64_t kk = 0; kk < static_cast<std::int64_t>(M); ++kk)
        {
            const std::size_t k = static_cast<std::size_t>(kk);
            const std::size_t c = static_cast<std::size_t>(cell_of[k]);
            const double sd = sigma_of(z, k);
            double E = 0.0;
            if (z[c] - z[static_cast<std::size_t>(d_of[k])] > tiny)
            {
                const double floor_k = static_cast<double>(slope_clamp) * kam_pow[k];
                const double lam = n_is_one ? 1.0 : nd * std::pow(std::max(sd, floor_k), nd - 1.0);
                const double nu = std::min(1.0, lam * h / dchi[k]);
                double se = sd;
                if (u_of[k] >= 0 && dd_of[k] >= 0)
                {
                    const std::size_t d = static_cast<std::size_t>(d_of[k]);
                    const std::size_t dd = static_cast<std::size_t>(dd_of[k]);
                    const std::size_t ku = static_cast<std::size_t>(u_of[k]);
                    const double sdd = (z[d] - z[dd]) / dchi_dd[k];
                    const double su = (z[static_cast<std::size_t>(cell_of[ku])] - z[c]) / dchi[ku];
                    const double w = flux_limiter_weight(dchi[k], dchi[ku], nu);
                    se = lw_limited_slope(sd, sdd, su, nu, w, lim);
                }
                if (se > 0.0)
                    E = n_is_one ? se : se * std::pow(std::max(se, floor_k), nd - 1.0);
                else
                    ++clamps_here;
            }
            znew[c] = z[c] + ((f ? f[c] : 0.0) - E) * h;
        }
        clamps += clamps_here;
        z.swap(znew);
        t = t_next;
        ++out.n_substeps;
    }
    out.n_no_deposition_clamps = clamps;
    return out;
}

} // namespace lsdtt
