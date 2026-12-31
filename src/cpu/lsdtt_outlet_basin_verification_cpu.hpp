// lsdtt_outlet_basin_verification_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Boris Gailleton
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Verify that outlet basins are safely contained by a fetched DEM and derive
// a tight WGS84 envelope around their combined footprint.
//
// The DEM is filled before it is routed (route_filled_outlet_dem): on the raw
// DEM a basin would stop at the first pit.
//
// Used by lsdtt-fetch-raster (bounds_mode outlets, outlet_box_choice radius)
// and by fetch_dem_for_outlets in the Python binding.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "../core/lsdtt_dem_grouping.hpp"
#include "lsdtt_outlet_dem_sizing_cpu.hpp"

namespace lsdtt {

class lsdtt_raster_cpu;

struct lsdtt_outlet_basin_verification_options
{
    std::string snapping_method = "downstream";
    std::uint64_t contributing_pixels_threshold = 1000;
    int min_search_radius_pixels = 0;
    int max_search_radius_pixels = 25;
    int required_edge_buffer_pixels = 10;
    int required_nodata_buffer_pixels = 0;
    int tight_bbox_buffer_pixels = 10;
};

// Rows, columns and flat indices are on the DEM as given.
struct lsdtt_verified_outlet
{
    int outlet_id = -1;
    std::int64_t snapped_flat = -1;
    int snapped_row = -1;
    int snapped_col = -1;
};

// Why an outlet failed the check. The first reason in this order that applies.
enum class lsdtt_outlet_check_failure
{
    outside_dem,     // the outlet is not on the DEM
    not_snapped,     // no channel cell (or, snapping none, no data) at the outlet
    reaches_edge,    // its basin comes within the edge buffer: the DEM may cut it
    near_nodata      // its basin comes within the nodata buffer
};

struct lsdtt_failed_outlet
{
    int outlet_id = -1;
    double longitude = 0.0;
    double latitude = 0.0;
    lsdtt_outlet_check_failure reason = lsdtt_outlet_check_failure::outside_dem;
};

struct lsdtt_outlet_basin_verification_result
{
    bool ok = false;
    // Over every pixel of every basin that could be delineated; -1 if none.
    // The nodata margin is capped at required_nodata_buffer_pixels + 1.
    double min_edge_margin_pixels = -1.0;
    double min_nodata_margin_pixels = -1.0;
    // The tight box holds every basin of the group and every outlet as given.
    // It is valid only when ok: a basin that runs off the DEM, or an outlet
    // that could not be placed, has no known extent.
    bool tight_bbox_valid = false;
    double tight_west = 0.0;
    double tight_south = 0.0;
    double tight_east = 0.0;
    double tight_north = 0.0;
    std::vector<lsdtt_verified_outlet> snapped_outlets;
    // Row-major outlet ids, with -1 outside the selected basin union.
    std::vector<int> basin_labels;
    // Every outlet that failed, in group order. Empty when ok, and when the
    // check itself could not be made (message says why).
    std::vector<lsdtt_failed_outlet> failed_outlets;
    std::string message;    // the reason of the first failed outlet
};

lsdtt_outlet_basin_verification_result verify_outlet_group_basins(
    const lsdtt_raster_cpu& dem,
    const lsdtt_dem_group& group,
    const std::vector<lsdtt_outlet_bounds_record>& outlets,
    const lsdtt_outlet_basin_verification_options& options = {});

// Whose parameters the advice names: those of lsdtt-fetch-raster ("name: value")
// or the keywords of fetch_dem_for_outlets in the Python binding ("name=value").
enum class lsdtt_outlet_advice_style { cli, python };

// Which outlets failed, why, and what to change so that they pass: several
// lines. Empty when there is no failed outlet. box is the box of the DEM that
// was checked.
[[nodiscard]] std::string outlet_group_failure_advice(
    const lsdtt_outlet_basin_verification_result& check,
    const lsdtt_outlet_basin_verification_options& options,
    const lsdtt_lonlat_box& box, double grid_spacing_m,
    lsdtt_outlet_advice_style style = lsdtt_outlet_advice_style::cli);

// -----------------------------------------------------------------------------
// Which box to fetch next for a group, given the check of the last DEM.
//
//   the check passed      fetch the tight box once, if it is at least 2 %
//                         smaller; otherwise keep the DEM
//   the check failed      widen the box about its centre, up to max_iters
//                         fetches; then fail (verify) or keep the DEM (!verify)
//   the tight box failed  widen it while fetches remain, then go back to the
//                         box that passed
//
// box() is always the box of the last DEM or, after a refetch action, the box
// to fetch now. A refetch action is always meant to be followed by a fetch, so
// box() describes the DEM on disk when the action is keep or fail.
// -----------------------------------------------------------------------------
enum class lsdtt_outlet_refetch_action { keep, fail, refetch_tight, refetch_wider, refetch_verified };

struct lsdtt_outlet_refetch_options
{
    bool verify = true;          // a failed check widens the box, and can fail the group
    int max_iters = 3;           // fetches allowed for the check; the tight one is extra
    double expand_factor = 1.25;
    bool tight_refetch = true;
};

class lsdtt_outlet_group_refetch
{
public:
    lsdtt_outlet_group_refetch(const lsdtt_lonlat_box& first, const lsdtt_outlet_refetch_options& options);

    [[nodiscard]] lsdtt_outlet_refetch_action next(const lsdtt_outlet_basin_verification_result& check);
    [[nodiscard]] const lsdtt_lonlat_box& box() const { return box_; }

private:
    lsdtt_lonlat_box box_;
    lsdtt_outlet_refetch_options options_;
    int n_checked_ = 0;
    int budget_ = 1;
    bool tight_done_ = false;
    bool have_verified_ = false;
    lsdtt_lonlat_box verified_;
};

} // namespace lsdtt
