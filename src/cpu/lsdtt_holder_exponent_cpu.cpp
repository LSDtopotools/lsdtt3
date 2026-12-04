// =============================================================================
// lsdtt_holder_exponent_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Pointwise Hölder exponent (oscillation estimator). See the header.
// =============================================================================

#include "lsdtt_holder_exponent_cpu.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "../utils/lsdtt_nested_extrema.hpp"
#include "../utils/lsdtt_regression.hpp"
#include "../utils/lsdtt_thread_utils.hpp"

namespace lsdtt
{

namespace
{

using holder_clock = std::chrono::steady_clock;

double seconds_since(holder_clock::time_point t0)
{
    return std::chrono::duration<double>(holder_clock::now() - t0).count();
}

// Releases a vector's storage (clear() keeps the capacity).
template <typename T>
void release(std::vector<T>& v)
{
    std::vector<T>().swap(v);
}

int count_bits(std::uint16_t m)
{
    int n = 0;
    for (; m != 0; m = static_cast<std::uint16_t>(m & (m - 1))) ++n;
    return n;
}

} // namespace

// -----------------------------------------------------------------------------
// holder_window_radii
// -----------------------------------------------------------------------------
std::vector<int> holder_window_radii(int min_radius_pixels,
                                     int max_radius_pixels,
                                     int n_scales)
{
    if (min_radius_pixels < 1)
        throw std::invalid_argument(
            "holder_min_window_radius_pixels must be >= 1 (got " +
            std::to_string(min_radius_pixels) + ")");
    if (n_scales < 2 || n_scales > 16)
        throw std::invalid_argument(
            "holder_n_window_scales must be between 2 and 16 (got " +
            std::to_string(n_scales) + ")");
    if (max_radius_pixels < min_radius_pixels ||
        static_cast<long long>(max_radius_pixels) - min_radius_pixels + 1 < n_scales)
        throw std::invalid_argument(
            "holder_max_window_radius_pixels (" + std::to_string(max_radius_pixels) +
            ") must exceed holder_min_window_radius_pixels (" +
            std::to_string(min_radius_pixels) + ") by at least "
            "holder_n_window_scales - 1 (" + std::to_string(n_scales - 1) +
            "), so that every scale is a distinct integer radius");

    const double ratio = std::pow(static_cast<double>(max_radius_pixels) /
                                  static_cast<double>(min_radius_pixels),
                                  1.0 / static_cast<double>(n_scales - 1));
    std::vector<int> radii(static_cast<std::size_t>(n_scales));
    for (int k = 0; k < n_scales; ++k)
    {
        int r = static_cast<int>(std::lround(
            static_cast<double>(min_radius_pixels) * std::pow(ratio, k)));
        if (k > 0) r = std::max(r, radii[k - 1] + 1);
        radii[k] = r;
    }
    radii.back() = max_radius_pixels;
    // Forcing may have pushed an earlier radius up to or past the last; lower
    // them so the sequence stays strictly increasing (possible because
    // n_scales <= max - min + 1).
    for (int k = n_scales - 2; k >= 0; --k)
        radii[k] = std::min(radii[k], radii[k + 1] - 1);
    return radii;
}

// -----------------------------------------------------------------------------
// validate_holder_exponent_options
// -----------------------------------------------------------------------------
std::vector<int> validate_holder_exponent_options(
    const lsdtt_holder_exponent_options& opts)
{
    std::vector<int> radii = holder_window_radii(opts.min_window_radius_pixels,
                                                 opts.max_window_radius_pixels,
                                                 opts.n_window_scales);
    if (opts.min_valid_scales < 3 || opts.min_valid_scales > opts.n_window_scales)
        throw std::invalid_argument(
            "holder_min_valid_scales must be between 3 and holder_n_window_scales (" +
            std::to_string(opts.n_window_scales) + "), got " +
            std::to_string(opts.min_valid_scales));
    if (!std::isfinite(opts.min_oscillation_metres) || opts.min_oscillation_metres < 0.0)
        throw std::invalid_argument(
            "holder_min_oscillation_metres must be finite and >= 0");
    (void)nested_extrema_wrap_from_boundary_conditions(opts.boundary_conditions);
    return radii;
}

// -----------------------------------------------------------------------------
// compute_holder_exponent
// -----------------------------------------------------------------------------
lsdtt_holder_exponent_result compute_holder_exponent(
    const lsdtt_raster_cpu&              dem,
    const lsdtt_holder_exponent_options& opts)
{
    const holder_clock::time_point t_start = holder_clock::now();

    if (opts.estimator_choice != lsdtt_holder_exponent_options::estimator::oscillation)
        throw std::invalid_argument("compute_holder_exponent: unknown estimator");
    const std::vector<int> radii = validate_holder_exponent_options(opts);
    const nested_extrema_wrap wrap =
        nested_extrema_wrap_from_boundary_conditions(opts.boundary_conditions);

    const lsdtt_raster_meta& meta = dem.get_meta();
    const int n_rows = dem.n_rows();
    const int n_cols = dem.n_cols();
    if (n_rows < 1 || n_cols < 1)
        throw std::invalid_argument("compute_holder_exponent: empty raster");
    const std::size_t n_cells =
        static_cast<std::size_t>(n_rows) * static_cast<std::size_t>(n_cols);
    const std::vector<float>&        z    = dem.get_data();
    const std::vector<std::uint8_t>& mask = dem.get_mask();
    if (z.size() != n_cells || (!mask.empty() && mask.size() != n_cells))
        throw std::invalid_argument(
            "compute_holder_exponent: raster data or mask size does not match its shape");

    const int threads = resolve_thread_count(opts.n_threads);
    (void)threads;
    const int K = static_cast<int>(radii.size());
    const bool want_r2 = opts.compute_fit_r2;
    const double o_floor = opts.min_oscillation_metres;

    lsdtt_holder_exponent_result result;
    lsdtt_holder_exponent_diagnostics& diag = result.diagnostics;
    diag.radii_pixels = radii;
    diag.scale_seconds.assign(static_cast<std::size_t>(K), 0.0);

    // --- Abscissae x_k = log delta_k, centred on their mean over all K scales.
    std::vector<double> x(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) x[k] = std::log(static_cast<double>(radii[k]));
    const lsdtt_linear_regression_result xr = compute_linear_regression(x, x);
    std::vector<double> xc(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) xc[k] = x[k] - xr.x_mean;
    const double sxx_full = xr.sxx;              // sum (x_k - xbar)^2
    const double inv_sxx_full = 1.0 / sxx_full;  // alpha = S2 / Sxx on full masks

    // --- Working fields. Nodata enters the max as -inf and the min as +inf, and
    // as 1 in the byte field dilated to "window contains nodata".
    std::vector<float>        hi(n_cells);
    std::vector<float>        lo(n_cells);
    std::vector<float>        scratch;
    std::vector<std::uint8_t> nd(n_cells);
    std::vector<std::uint8_t> nd_scratch;
    std::int64_t n_valid = 0;

    #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:n_valid)
    for (int r = 0; r < n_rows; ++r)
    {
        const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
        for (int c = 0; c < n_cols; ++c)
        {
            const std::size_t i = row0 + c;
            const float v = z[i];
            const bool ok = (mask.empty() || mask[i] != 0) &&
                            std::isfinite(v) && !meta.is_nodata(v);
            hi[i] = ok ? v : -std::numeric_limits<float>::infinity();
            lo[i] = ok ? v :  std::numeric_limits<float>::infinity();
            nd[i] = ok ? 0 : 1;
            if (ok) ++n_valid;
        }
    }
    diag.n_input_valid_cells = n_valid;
    const bool any_nodata = n_valid != static_cast<std::int64_t>(n_cells);

    std::vector<float>         s1(n_cells, 0.0f);   // sum log O
    std::vector<float>         s2(n_cells, 0.0f);   // sum (x - xbar) log O
    std::vector<float>         s3;                  // sum (log O)^2, r^2 only
    if (want_r2) s3.assign(n_cells, 0.0f);
    std::vector<std::uint16_t> usable(n_cells, 0);

    diag.setup_seconds = seconds_since(t_start);

    // --- Scales: dilate, then accumulate each requested scale.
    holder_clock::time_point t_scale = holder_clock::now();
    for (const nested_extrema_step& s : plan_nested_extrema_steps(radii))
    {
        nested_max_step(hi, scratch, n_rows, n_cols, s.from_radius, s.to_radius,
                        wrap, threads);
        nested_min_step(lo, scratch, n_rows, n_cols, s.from_radius, s.to_radius,
                        wrap, threads);
        if (any_nodata)
            nested_or_step(nd, nd_scratch, n_rows, n_cols, s.from_radius,
                           s.to_radius, wrap, threads);
        diag.chain_radii_pixels.push_back(s.to_radius);
        if (s.requested_index < 0) continue;

        const int k = s.requested_index;
        const int d = s.to_radius;
        const double xk = xc[k];
        const std::uint16_t bit = static_cast<std::uint16_t>(1u << k);

        // Columns whose window stays inside a non-periodic E/W edge.
        const int c0 = wrap.periodic_cols ? 0 : d;
        const int c1 = wrap.periodic_cols ? n_cols : n_cols - d;

        #pragma omp parallel for schedule(static) num_threads(threads)
        for (int r = 0; r < n_rows; ++r)
        {
            if (!wrap.periodic_rows && (r < d || r > n_rows - 1 - d)) continue;
            const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
            for (int c = c0; c < c1; ++c)
            {
                const std::size_t i = row0 + c;
                if (any_nodata && nd[i] != 0) continue;
                const double o = static_cast<double>(hi[i]) - static_cast<double>(lo[i]);
                if (!(o > o_floor)) continue;
                const double lg = std::log(o);
                s1[i] = static_cast<float>(s1[i] + lg);
                s2[i] = static_cast<float>(s2[i] + xk * lg);
                if (want_r2) s3[i] = static_cast<float>(s3[i] + lg * lg);
                usable[i] = static_cast<std::uint16_t>(usable[i] | bit);
            }
        }

        diag.scale_seconds[k] = seconds_since(t_scale);
        t_scale = holder_clock::now();
    }

    release(hi);
    release(lo);
    release(scratch);
    release(nd_scratch);

    // --- Fit. alpha is written over s1, r^2 over s3, the output mask over nd.
    const holder_clock::time_point t_fit = holder_clock::now();
    const std::uint16_t full_mask = static_cast<std::uint16_t>((1u << K) - 1u);
    const int min_valid = opts.min_valid_scales;
    const bool force_general = opts.force_general_fit_path;
    const float nodata_out = static_cast<float>(meta.no_data_value);
    std::int64_t n_alpha = 0;
    std::int64_t n_full  = 0;

    #pragma omp parallel for schedule(static) num_threads(threads) reduction(+:n_alpha, n_full)
    for (int r = 0; r < n_rows; ++r)
    {
        const std::size_t row0 = static_cast<std::size_t>(r) * n_cols;
        for (int c = 0; c < n_cols; ++c)
        {
            const std::size_t i = row0 + c;
            const std::uint16_t m = usable[i];
            const int n = count_bits(m);
            if (n < min_valid)
            {
                s1[i] = nodata_out;
                if (want_r2) s3[i] = nodata_out;
                nd[i] = 0;
                continue;
            }

            const double S1 = s1[i];
            const double S2 = s2[i];
            double sx  = 0.0;        // sum x' over usable scales (x' = x - xbar)
            double sxx = sxx_full;   // sum x'^2 over usable scales
            double alpha;
            if (m == full_mask) ++n_full;
            if (m == full_mask && !force_general)
            {
                alpha = S2 * inv_sxx_full;
            }
            else
            {
                sxx = 0.0;
                for (int k = 0; k < K; ++k)
                {
                    if (m & (1u << k))
                    {
                        sx  += xc[k];
                        sxx += xc[k] * xc[k];
                    }
                }
                const double dn = static_cast<double>(n);
                alpha = (dn * S2 - sx * S1) / (dn * sxx - sx * sx);
            }
            s1[i] = static_cast<float>(alpha);
            nd[i] = 1;
            ++n_alpha;

            if (want_r2)
            {
                const double dn   = static_cast<double>(n);
                const double sxy  = S2 - sx * S1 / dn;
                const double sxxc = sxx - sx * sx / dn;
                const double S3   = static_cast<double>(s3[i]);
                const double syy  = S3 - S1 * S1 / dn;

                // syy below the rounding bound of the float sums is zero: every
                // log O is equal (a step, alpha = 0), an exact fit, r^2 = 1.
                // Bound, with u = 2^-24 (float unit roundoff) and L_k = log O_k:
                // each of the n float additions rounds the partial sum, so
                //   |dS3| <= n u S3                    (S3 = sum L^2 >= 0)
                //   |dS1| <= n u sum|L|
                // and the error of S1^2/n is about 2 |S1| |dS1| / n
                //   <= 2 u |S1| sum|L| <= 2 u (sum|L|)^2 <= 2 n u S3
                // (Cauchy-Schwarz: (sum|L|)^2 <= n S3). In total
                // |d syy| <= 3 n u S3; c = 4 leaves a margin for second-order
                // terms. Below it syy is indistinguishable from zero.
                const double syy_noise = 4.0 * dn * 0x1.0p-24 * S3;
                double r2 = 1.0;
                if (syy > syy_noise && sxxc > 0.0)
                    r2 = (sxy * sxy) / (sxxc * syy);
                if (!(r2 >= 0.0)) r2 = 0.0;   // also catches NaN
                if (r2 > 1.0)     r2 = 1.0;
                s3[i] = static_cast<float>(r2);
            }
        }
    }
    diag.n_alpha_cells     = n_alpha;
    diag.n_full_mask_cells = n_full;
    release(s2);

    if (want_r2)
    {
        std::vector<std::uint8_t> r2_mask(nd);
        result.fit_r2 = lsdtt_raster_cpu(std::move(s3), std::move(r2_mask), meta);
    }
    result.holder_exponent = lsdtt_raster_cpu(std::move(s1), std::move(nd), meta);
    if (opts.return_usable_scale_mask)
        result.usable_scale_mask = std::move(usable);

    diag.fit_seconds   = seconds_since(t_fit);
    diag.total_seconds = seconds_since(t_start);
    return result;
}

} // namespace lsdtt
