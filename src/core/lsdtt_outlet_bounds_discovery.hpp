// lsdtt_outlet_bounds_discovery.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#pragma once

#include <string>
#include <vector>

namespace lsdtt {

struct lsdtt_outlet_point_wgs84
{
    int    point_id = -1;
    double longitude = 0.0;
    double latitude = 0.0;
};

struct lsdtt_outlet_bounds_discovery_options
{
    double initial_radius_km = 15.0;
    // Checked, but not used here: one box of initial_radius_km is given to
    // each outlet. outlet_box_choice: reported_area widens boxes itself
    // (lsdtt_outlet_dem_sizing_cpu).
    double expand_factor = 1.8;
    int    max_iters = 6;
};

struct lsdtt_outlet_bounds_record
{
    int point_id = -1;
    double longitude = 0.0;
    double latitude = 0.0;

    std::string status = "error";
    int iterations = 0;

    double west = 0.0;
    double south = 0.0;
    double east = 0.0;
    double north = 0.0;

    std::string message;
};

struct lsdtt_outlet_bounds_discovery_result
{
    bool ok = false;
    std::string message;

    std::vector<lsdtt_outlet_bounds_record> records;

    double merged_west = 0.0;
    double merged_south = 0.0;
    double merged_east = 0.0;
    double merged_north = 0.0;
};

std::vector<lsdtt_outlet_point_wgs84>
load_outlet_points_wgs84(const std::string& input_path,
                         const std::string& layer_name = "",
                         const std::string& latitude_field_name = "latitude",
                         const std::string& longitude_field_name = "longitude");

// The box of initial_radius_km around each outlet, and the box around them all.
lsdtt_outlet_bounds_discovery_result
discover_outlet_bounds(const std::vector<lsdtt_outlet_point_wgs84>& points,
                       const lsdtt_outlet_bounds_discovery_options& options);

// Whether outlet mode fetches the coarse DEM of the merged box: only when the
// nested stages stop there (basin_nested_stop_level: coarse), where it is the
// output. No later stage reads it.
[[nodiscard]] bool coarse_prefetch_is_output(bool nested_enabled,
                                             const std::string& nested_stop_level);

bool write_outlet_bounds_status_csv(
    const std::string& out_csv,
    const lsdtt_outlet_bounds_discovery_result& result,
    std::string& error);

} // namespace lsdtt
