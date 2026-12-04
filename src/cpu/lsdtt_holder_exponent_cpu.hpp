// =============================================================================
// lsdtt_holder_exponent_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Pointwise Hölder exponent of a DEM, by the oscillation estimator
// (Kolwankar & Lévy Véhel 2002, as used by Keylock et al.), written from its
// definition.
//
// For window half-widths delta_1 < ... < delta_K (pixels), at every cell:
//
//   O_k   = max z - min z over the (2 delta_k + 1)^2 square centred on the cell
//   alpha = least-squares slope of log O_k against x_k = log delta_k
//
// x is the log of the half-width in PIXELS, so a plane gives O = 2|a| delta dx
// and alpha = 1 exactly, and a cusp |x - x0|^h gives O = (delta dx)^h and
// alpha = h exactly at x0 (the cell size only shifts the intercept). What it
// resolves: any surface with a non-zero gradient at the window scale (planar,
// convex or concave) gives alpha ~ 1; non-differentiable features (cliffs,
// knickpoints, sharp crests, grid-scale roughness) give alpha < 1; stationary
// points (summits, pits, saddles, crests or floors flat across the window) give
// alpha ~ 2.
//
// HOW IT IS COMPUTED. The window extremes come from the nested 3-point dilation
// (src/utils/lsdtt_nested_extrema.hpp): two comparisons per axis per cell per
// scale, whatever the window size. The fit costs one log and two multiply-adds
// per scale per cell: running sums
//
//   S1 = sum log O_k,   S2 = sum (x_k - xbar) log O_k
//
// with x centred on the mean of ALL K abscissae (xbar), which keeps the float
// sums well conditioned. Where all K scales are usable, alpha = S2 / Sxx with
// Sxx = sum (x_k - xbar)^2, i.e. alpha = sum w_k log O_k with the precomputed
// weights w_k = (x_k - xbar) / Sxx. Elsewhere a 16-bit mask of usable scales
// gives n, sum x' and sum x'^2 and the general least-squares slope.
//
// USABLE SCALES. Scale k is unusable at a cell when:
//   - its window crosses a NON-periodic edge (judged from the cell's distance to
//     that edge; periodic axes wrap),
//   - its window contains any nodata cell (a 0/1 byte field dilated with the
//     same stencil),
//   - O_k <= min_oscillation_metres.
// Fewer than min_valid_scales usable scales gives nodata; nodata input cells
// give nodata.
//
// PRECISION. Extremes are float (exact); O is formed in double from the two
// float extremes, the log is evaluated in double, and S1, S2 (and the optional
// sum of squares for r^2) are stored as float, as the plan allows: alpha is
// good to about 1e-6.
//
// DETERMINISM. Every operation is a max, min, OR or a per-cell sum in a fixed
// scale order; parallel loops are over rows, so the result is bitwise identical
// for any thread count.
//
// MEMORY. Beyond the DEM, about 22-26 bytes per cell while running: max, min
// and scratch fields (float), S1 and S2 (float), the usable-scale mask (uint16),
// the dilated nodata byte and its scratch byte; plus 4 bytes for the r^2 sum of
// squares when requested. The outputs reuse the S1 / S2 storage.
// =============================================================================

#ifndef LSDTT_HOLDER_EXPONENT_CPU_HPP
#define LSDTT_HOLDER_EXPONENT_CPU_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_options
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_options
{
    // Which estimator. Only the oscillation estimator exists; the
    // second-difference estimator (plan WP A4) is to be added here.
    enum class estimator { oscillation };
    estimator estimator_choice = estimator::oscillation;

    // Window half-widths, in pixels: n_window_scales radii spaced geometrically
    // from min_window_radius_pixels to max_window_radius_pixels (see
    // holder_window_radii).
    int min_window_radius_pixels = 1;
    int max_window_radius_pixels = 16;
    int n_window_scales          = 8;

    // Fewest usable scales for a fit. At least 3: two points always fit a line
    // exactly, so a 2-scale "fit" has no residual and no r^2.
    int min_valid_scales = 4;

    // O <= this (metres, DEM vertical units) makes a scale unusable at a cell.
    double min_oscillation_metres = 1.0e-6;

    // NESW boundary conditions; only periodicity matters here ('p' wraps, o, n
    // and b are edges). A periodic mismatch is an error.
    std::string boundary_conditions = "oooo";

    // Also return r^2 of each fit (costs 4 bytes per cell and one more
    // multiply-add per scale).
    bool compute_fit_r2 = false;

    // Also return the per-cell mask of usable scales (bit k = scale k).
    bool return_usable_scale_mask = false;

    // TEST HOOK, not exposed by any CLI: fit every cell, including those with
    // all scales usable, through the general (mask) path rather than the
    // precomputed weights, so the two paths can be compared.
    bool force_general_fit_path = false;

    int n_threads = 0;
};

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_diagnostics
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_diagnostics
{
    // The requested radii, in pixels (delta_1 .. delta_K).
    std::vector<int> radii_pixels;

    // Every radius the dilation chain passed through, including the
    // intermediate unrecorded ones (e.g. 0 -> 1 -> 4 -> 13).
    std::vector<int> chain_radii_pixels;

    // Wall time per requested scale (s): the dilation steps that reach it
    // (including intermediate steps) plus its accumulation into the fit.
    std::vector<double> scale_seconds;

    double setup_seconds = 0.0;   // validation, field initialisation
    double fit_seconds   = 0.0;   // final slopes (and r^2)
    double total_seconds = 0.0;

    std::int64_t n_input_valid_cells = 0;   // cells with data
    std::int64_t n_alpha_cells       = 0;   // cells given an alpha
    std::int64_t n_full_mask_cells   = 0;   // cells with all K scales usable
};

// -----------------------------------------------------------------------------
// lsdtt_holder_exponent_result
// -----------------------------------------------------------------------------
struct lsdtt_holder_exponent_result
{
    // alpha, shaped like the DEM; nodata (the DEM's no_data_value, mask 0)
    // where the input is nodata or fewer than min_valid_scales scales are usable.
    lsdtt_raster_cpu holder_exponent;

    // r^2 of each fit; empty unless compute_fit_r2. Nodata where alpha is.
    lsdtt_raster_cpu fit_r2;

    // Bit k set where scale k was usable; empty unless return_usable_scale_mask.
    // Row-major, one entry per cell.
    std::vector<std::uint16_t> usable_scale_mask;

    lsdtt_holder_exponent_diagnostics diagnostics;
};

// -----------------------------------------------------------------------------
// holder_window_radii
//
// n_scales integer half-widths from min_radius to max_radius:
// delta_k = round(min_radius * r^(k-1)), r = (max/min)^(1/(n_scales-1)), then
// forced strictly increasing (delta_k = max(delta_k, delta_{k-1} + 1)), the last
// pinned to max_radius (and earlier ones lowered if forcing pushed them up to
// it). 1, 16, 8 gives {1, 2, 3, 4, 5, 7, 11, 16}.
//
// Throws std::invalid_argument unless 1 <= min_radius, 2 <= n_scales <= 16 and
// n_scales <= max_radius - min_radius + 1.
// -----------------------------------------------------------------------------
[[nodiscard]] std::vector<int> holder_window_radii(int min_radius_pixels,
                                                   int max_radius_pixels,
                                                   int n_scales);

// -----------------------------------------------------------------------------
// validate_holder_exponent_options
//
// Throws std::invalid_argument with a message naming the offending option if
// the options are unusable (radii as above; 3 <= min_valid_scales <= n_scales;
// min_oscillation_metres finite and >= 0; boundary_conditions four codes from
// o, n, p, b without a periodic mismatch). Returns the radii.
// -----------------------------------------------------------------------------
std::vector<int> validate_holder_exponent_options(
    const lsdtt_holder_exponent_options& opts);

// -----------------------------------------------------------------------------
// compute_holder_exponent
//
// The pointwise Hölder exponent of dem (see the file header). A cell is input
// data when its mask is non-zero (or the mask is empty), its value is finite and
// it is not the no-data value. Throws std::invalid_argument on bad options.
// -----------------------------------------------------------------------------
[[nodiscard]] lsdtt_holder_exponent_result compute_holder_exponent(
    const lsdtt_raster_cpu&              dem,
    const lsdtt_holder_exponent_options& opts);

} // namespace lsdtt

#endif // LSDTT_HOLDER_EXPONENT_CPU_HPP
