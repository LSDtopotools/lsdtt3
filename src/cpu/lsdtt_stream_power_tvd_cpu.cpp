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
