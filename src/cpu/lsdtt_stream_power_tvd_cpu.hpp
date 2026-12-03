// lsdtt_stream_power_tvd_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Explicit river incision on the D8 tree, and the Courant number of the fluvial
// step.
//
// Stream-power incision z_t = U - K w a^m S^n is a kinematic wave that carries
// slope breaks (knickpoints) upstream at the celerity c = n K w a^m S^(n-1)
// (horizontal metres per year). The implicit Braun & Willett (2013) sweep is
// stable at any timestep, but first-order upwind in space and backward Euler in
// time: a slope break spreads to a width sigma = sqrt(dx (1 + C) X) after
// travelling a distance X, where C = c dt / L is the Courant number of the step
// on a link of length L. The Courant number therefore says how much the implicit
// step smears knickpoints, and how many substeps an explicit scheme needs.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{

struct lsdtt_fluvial_courant_report
{
    // max over incising cells of C = c dt / L, with c = n K w a^m S^(n-1) and L the
    // D8 link length (dx, or dx sqrt 2 on a diagonal). For n = 1 it does not depend
    // on the surface.
    double       max_courant_number = 0.0;
    // Cells the fluvial step erodes: valid, not an outlet, above the incision
    // threshold, with a receiver below them.
    std::int64_t n_incising_cells   = 0;
    // Of those, the cells with C > 1.
    std::int64_t n_courant_above_one = 0;
};

// The Courant number of one D8 stream-power step of length dt on `dem`, with the
// same parameters, drainage area, threshold and erodibility as
// compute_d8_stream_power_incision. For n < 1, slopes below slope_clamp are taken
// as slope_clamp (S^(n-1) is unbounded at S = 0).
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
    int   drainage_area_moving_average_kernel_size_pixels = 1,
    const std::string& boundary_conditions = "",
    const std::vector<float>& erodibility_field = {},
    bool multiply_stream_power_term_by_w_over_dx = false,
    float channel_width_w = 1.0f);

} // namespace lsdtt
