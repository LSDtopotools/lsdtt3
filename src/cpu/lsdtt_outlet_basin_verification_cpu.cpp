// lsdtt_outlet_basin_verification_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Boris Gailleton
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_outlet_basin_verification_cpu.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <sstream>
#include <memory>
#include <utility>

#include <ogr_spatialref.h>

#include "lsdtt_flow_snapping_cpu.hpp"
#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt {
namespace {

std::string lower_copy(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

} // namespace

lsdtt_outlet_basin_verification_result verify_outlet_group_basins(
    const lsdtt_raster_cpu& dem,
    const lsdtt_dem_group& group,
    const std::vector<lsdtt_outlet_bounds_record>& outlets,
    const lsdtt_outlet_basin_verification_options& options)
{
    lsdtt_outlet_basin_verification_result out;
    out.min_edge_margin_pixels = std::numeric_limits<double>::infinity();
    out.min_nodata_margin_pixels = std::numeric_limits<double>::infinity();
    if (options.required_edge_buffer_pixels < 0 ||
        options.required_nodata_buffer_pixels < 0 || options.tight_bbox_buffer_pixels < 0)
    {
        out.message = "basin verification buffers must be non-negative";
        return out;
    }

    const lsdtt_raster_meta& meta = dem.get_meta();
    const lsdtt_array2d_u8& mask = dem.get_mask_array();
    lsdtt_filled_outlet_routing routing;
    try { routing = route_filled_outlet_dem(dem); }
    catch (const std::exception& e)
    {
        out.message = std::string("could not build flow routing for verification: ") + e.what();
        return out;
    }
    // The routing grid may be one ring larger than the DEM: everything below
    // is in rows and columns of the DEM, converted where the routing is asked.
    const lsdtt_flow_base& flow = *routing.flow;
    const int pad = routing.pad;

    OGRSpatialReference wgs84;
    wgs84.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    wgs84.importFromEPSG(4326);
    OGRSpatialReference dem_srs;
    dem_srs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    if (meta.crs_wkt.empty() || dem_srs.importFromWkt(meta.crs_wkt.c_str()) != OGRERR_NONE)
    {
        out.message = "could not parse DEM projection for verification";
        return out;
    }
    std::unique_ptr<OGRCoordinateTransformation, decltype(&OCTDestroyCoordinateTransformation)> to_dem(
        OGRCreateCoordinateTransformation(&wgs84, &dem_srs), &OCTDestroyCoordinateTransformation);
    std::unique_ptr<OGRCoordinateTransformation, decltype(&OCTDestroyCoordinateTransformation)> to_wgs84(
        OGRCreateCoordinateTransformation(&dem_srs, &wgs84), &OCTDestroyCoordinateTransformation);
    if (!to_dem || !to_wgs84)
    {
        out.message = "could not create DEM coordinate transformations for verification";
        return out;
    }

    const std::string snapping = lower_copy(options.snapping_method);
    if (snapping != "none" && snapping != "expanding_square" && snapping != "downstream" &&
        snapping != "largest_area")
    {
        out.message = "snapping_method must be none, expanding_square, downstream, or largest_area";
        return out;
    }
    lsdtt_square_snap_options square_options;
    square_options.contributing_pixels_threshold = options.contributing_pixels_threshold;
    square_options.min_search_radius_pixels = options.min_search_radius_pixels;
    square_options.max_search_radius_pixels = options.max_search_radius_pixels;
    lsdtt_downstream_snap_options downstream_options;
    downstream_options.contributing_pixels_threshold = options.contributing_pixels_threshold;

    const int rows = meta.n_rows;
    const int cols = meta.n_cols;
    out.basin_labels.assign(static_cast<std::size_t>(rows) * cols, -1);
    int row_min = rows, row_max = -1, col_min = cols, col_max = -1;
    bool has_pixels = false;
    bool all_ok = true;
    std::string failure;
    // The loop goes on after a failed outlet, so that all of them are reported.
    const auto fail = [&](std::size_t index, lsdtt_outlet_check_failure reason, const std::string& message)
    {
        all_ok = false;
        if (failure.empty()) failure = message;
        out.failed_outlets.push_back({outlets[index].point_id, outlets[index].longitude,
                                      outlets[index].latitude, reason});
    };
    for (const std::size_t index : group.record_indices)
    {
        if (index >= outlets.size())
        {
            all_ok = false;
            if (failure.empty()) failure = "group references an unknown outlet";
            continue;
        }
        double x = outlets[index].longitude;
        double y = outlets[index].latitude;
        if (!to_dem->Transform(1, &x, &y))
        {
            fail(index, lsdtt_outlet_check_failure::outside_dem, "outlet transform failed on DEM");
            continue;
        }
        int col = -1, row = -1;
        try { col = col_from_x(meta, x); row = row_from_y(meta, y); }
        catch (const std::exception&) { row = -1; }
        if (row < 0 || row >= rows || col < 0 || col >= cols)
        {
            fail(index, lsdtt_outlet_check_failure::outside_dem, "outlet lies outside DEM");
            continue;
        }

        const lsdtt_snap_result result = snap_pixel_by_method(
            flow, row + pad, col + pad, snapping, square_options, downstream_options);
        if (result.status != lsdtt_snap_status::success)
        {
            fail(index, lsdtt_outlet_check_failure::not_snapped,
                 snapping == "none" ? "outlet pixel is invalid on DEM"
                                    : "could not snap outlet to channel cell (" + snapping + ")");
            continue;
        }
        const std::int64_t snapped = result.snapped_flat;

        const int snapped_row = flow.row_from_flat_unchecked(snapped) - pad;
        const int snapped_col = flow.col_from_flat_unchecked(snapped) - pad;
        out.snapped_outlets.push_back({outlets[index].point_id,
                                       static_cast<std::int64_t>(snapped_row) * cols + snapped_col,
                                       snapped_row, snapped_col});
        // The tight box keeps the outlet as given, which snapping may have
        // moved out of its basin, so that it can be placed on the next DEM.
        row_min = std::min(row_min, row); row_max = std::max(row_max, row);
        col_min = std::min(col_min, col); col_max = std::max(col_max, col);

        // Every pixel is visited, also after a failure, so the margins
        // describe the whole basin.
        bool reaches_edge = false, near_nodata = false;
        for (const std::int64_t flat : flow.upslope_nodes(snapped))
        {
            const int basin_row = flow.row_from_flat_unchecked(flat) - pad;
            const int basin_col = flow.col_from_flat_unchecked(flat) - pad;
            has_pixels = true;
            const std::size_t flat_index = static_cast<std::size_t>(basin_row) * cols + basin_col;
            if (out.basin_labels[flat_index] < 0)
                out.basin_labels[flat_index] = outlets[index].point_id;
            row_min = std::min(row_min, basin_row); row_max = std::max(row_max, basin_row);
            col_min = std::min(col_min, basin_col); col_max = std::max(col_max, basin_col);
            const int edge = std::min(std::min(basin_row, rows - 1 - basin_row),
                                      std::min(basin_col, cols - 1 - basin_col));
            out.min_edge_margin_pixels = std::min(out.min_edge_margin_pixels, static_cast<double>(edge));
            if (edge < options.required_edge_buffer_pixels)
                reaches_edge = true;

            bool found_nodata = false;
            int nodata_margin = options.required_nodata_buffer_pixels + 1;
            for (int r = std::max(0, basin_row - options.required_nodata_buffer_pixels);
                 r <= std::min(rows - 1, basin_row + options.required_nodata_buffer_pixels) && !found_nodata; ++r)
                for (int c = std::max(0, basin_col - options.required_nodata_buffer_pixels);
                     c <= std::min(cols - 1, basin_col + options.required_nodata_buffer_pixels); ++c)
                    if (mask(r, c) == 0)
                    {
                        nodata_margin = std::max(std::abs(r - basin_row), std::abs(c - basin_col));
                        found_nodata = true;
                        break;
                    }
            out.min_nodata_margin_pixels = std::min(
                out.min_nodata_margin_pixels, static_cast<double>(nodata_margin));
            if (found_nodata && nodata_margin <= options.required_nodata_buffer_pixels)
                near_nodata = true;
        }
        if (reaches_edge)
            fail(index, lsdtt_outlet_check_failure::reaches_edge,
                 "basin pixel buffer to raster edge is too small");
        else if (near_nodata)
            fail(index, lsdtt_outlet_check_failure::near_nodata,
                 "basin pixel buffer to nodata is too small");
    }

    // A box from a basin that is not wholly on the DEM would cut it.
    if (has_pixels && all_ok)
    {
        const int r0 = std::max(0, row_min - options.tight_bbox_buffer_pixels);
        const int r1 = std::min(rows - 1, row_max + options.tight_bbox_buffer_pixels);
        const int c0 = std::max(0, col_min - options.tight_bbox_buffer_pixels);
        const int c1 = std::min(cols - 1, col_max + options.tight_bbox_buffer_pixels);
        double x[4] = {meta.x_min + c0 * meta.cell_size, meta.x_min + c0 * meta.cell_size,
                       meta.x_min + (c1 + 1) * meta.cell_size, meta.x_min + (c1 + 1) * meta.cell_size};
        double y[4] = {meta.y_max() - (r1 + 1) * meta.cell_size, meta.y_max() - r0 * meta.cell_size,
                       meta.y_max() - (r1 + 1) * meta.cell_size, meta.y_max() - r0 * meta.cell_size};
        if (to_wgs84->Transform(4, x, y))
        {
            out.tight_west = std::max(-180.0, *std::min_element(x, x + 4));
            out.tight_east = std::min(180.0, *std::max_element(x, x + 4));
            out.tight_south = std::max(-90.0, *std::min_element(y, y + 4));
            out.tight_north = std::min(90.0, *std::max_element(y, y + 4));
            out.tight_bbox_valid = out.tight_west < out.tight_east && out.tight_south < out.tight_north;
        }
    }
    if (!has_pixels && all_ok) { all_ok = false; failure = "no basin pixels found for outlet group"; }
    if (!all_ok)
    {
        out.snapped_outlets.clear();
        out.basin_labels.clear();
    }
    if (!std::isfinite(out.min_edge_margin_pixels)) out.min_edge_margin_pixels = -1.0;
    if (!std::isfinite(out.min_nodata_margin_pixels)) out.min_nodata_margin_pixels = -1.0;
    out.ok = all_ok;
    out.message = all_ok ? "verification passed" : failure;
    return out;
}

std::string outlet_group_failure_advice(const lsdtt_outlet_basin_verification_result& check,
                                        const lsdtt_outlet_basin_verification_options& options,
                                        const lsdtt_lonlat_box& box, double grid_spacing_m,
                                        lsdtt_outlet_advice_style style)
{
    const bool python = style == lsdtt_outlet_advice_style::python;
    using reason = lsdtt_outlet_check_failure;
    std::ostringstream text;
    // "outlet 3 (-2.65, 55.6), outlet 8 (...)" for one reason; empty if none.
    const auto outlets_with = [&](reason why)
    {
        constexpr int k_max_named = 10;
        std::ostringstream list;
        int n = 0;
        for (const lsdtt_failed_outlet& f : check.failed_outlets)
        {
            if (f.reason != why) continue;
            if (++n > k_max_named) continue;
            list << (n > 1 ? ", " : "") << "outlet " << f.outlet_id << " (" << f.longitude << ", "
                 << f.latitude << ")";
        }
        if (n > k_max_named) list << " and " << n - k_max_named << " more";
        return list.str();
    };

    // The larger half-width of the DEM, and twice that as the next radius.
    const double km_per_degree = 111.32;
    const double mid_latitude = 0.5 * (box.south + box.north) * std::acos(-1.0) / 180.0;
    const double half_km = 0.5 * km_per_degree *
        std::max(box.north - box.south, (box.east - box.west) * std::cos(mid_latitude));
    const int radius_km = std::max(1, static_cast<int>(std::ceil(2.0 * half_km)));
    const std::string set_radius =
        (python ? "initial_radius_km=" : "prefetch_initial_radius_km: ") + std::to_string(radius_km);
    const char* source_name = python ? "source" : "dem_source";
    const char* threshold_name = python ? "contributing_pixels_threshold"
                                        : "basin_outlet_contributing_pixels_threshold";

    std::string who = outlets_with(reason::reaches_edge);
    if (!who.empty())
        text << "  The basin runs off the DEM, so its full extent is not known: " << who << "\n"
             << "  To fix this, do one of these:\n"
             << "    - set " << set_radius
             << " or more (this DEM reaches about " << static_cast<int>(std::lround(half_km))
             << " km from its centre)\n"
             << (python
                     ? "    - run the lsdtt-fetch-raster program with outlet_box_choice: reported_area,\n"
                       "      which fits the DEM to each basin (it needs each outlet's drainage area)\n"
                       "    - raise verify_max_iters or verify_expand_factor to widen further\n"
                     : "    - give the drainage area of each outlet (km^2) in a column of the outlet file,\n"
                       "      name it in sample_points_reported_area_column, and set\n"
                       "      outlet_box_choice: reported_area, which fits the DEM to each basin\n"
                       "    - raise final_verify_max_iters or final_verify_expand_factor to widen further\n");

    who = outlets_with(reason::near_nodata);
    if (!who.empty())
        text << "  The basin touches nodata: " << who << "\n"
             << "  To fix this, look at the DEM and do one of these:\n"
             << "    - nodata along the side of the DEM: set " << set_radius << " or more\n"
             << (python
                     ? "    - a gap in the data: use another source, or fetch the group's area with\n"
                       "      fetch_dem(..., run_fetched_nodata_fill=True)\n"
                       "    - only the sea next to a coastal outlet: set nodata_buffer_pixels=0\n"
                     : "    - a gap in the data: use another dem_source, or run_fetched_nodata_fill: true\n"
                       "      in a separate run with bounds_mode: manual\n"
                       "    - only the sea next to a coastal outlet: set final_basin_nodata_buffer_pixels: 0\n");

    who = outlets_with(reason::not_snapped);
    if (!who.empty())
    {
        if (options.snapping_method == "none")
            text << "  There is no data at the outlet: " << who << "\n"
                 << "  To fix this, check its coordinates (WGS84 longitude, latitude), or use a\n"
                 << "  " << source_name << " that covers it\n";
        else
            text << "  No channel was found for the outlet: " << who << "\n"
                 << "  A channel needs " << threshold_name << (python ? "=" : ": ")
                 << options.contributing_pixels_threshold << " ("
                 << static_cast<double>(options.contributing_pixels_threshold) * grid_spacing_m *
                        grid_spacing_m / 1.0e6
                 << " km^2 at " << grid_spacing_m << " m)\n"
                 << "  To fix this, do one of these:\n"
                 << "    - check that the outlet lies on or next to its channel, and move it if not\n"
                 << (python ? "    - set snapping_method=\"largest_area\", which takes the largest\n"
                              "      channel within max_search_radius_pixels ("
                            : "    - set basin_outlet_snapping_method: largest_area, which takes the largest\n"
                              "      channel within basin_outlet_snap_max_search_radius_pixels (")
                 << options.max_search_radius_pixels << " now)\n"
                 << "    - for a small basin, lower " << threshold_name << "\n"
                 << "    - for a large river, set " << set_radius
                 << " or more, as the DEM may cut it\n";
    }

    who = outlets_with(reason::outside_dem);
    if (!who.empty())
        text << "  The outlet is not on the DEM: " << who << "\n"
             << "  To fix this, check its coordinates (WGS84 longitude, latitude) and that the\n"
             << "  " << source_name << " covers it\n";
    return text.str();
}


lsdtt_outlet_group_refetch::lsdtt_outlet_group_refetch(const lsdtt_lonlat_box& first,
                                                       const lsdtt_outlet_refetch_options& options)
    : box_(first), options_(options), budget_(options.verify ? std::max(1, options.max_iters) : 1)
{
}

lsdtt_outlet_refetch_action lsdtt_outlet_group_refetch::next(
    const lsdtt_outlet_basin_verification_result& check)
{
    const auto area = [](const lsdtt_lonlat_box& b)
    {
        return approximate_bbox_area_km2(b.west, b.south, b.east, b.north);
    };
    ++n_checked_;

    if (check.ok)
    {
        const lsdtt_lonlat_box tight{check.tight_west, check.tight_south, check.tight_east,
                                     check.tight_north};
        if (options_.tight_refetch && !tight_done_ && check.tight_bbox_valid &&
            area(tight) < 0.98 * area(box_))
        {
            tight_done_ = true;
            have_verified_ = true;
            verified_ = box_;
            box_ = tight;
            ++budget_;
            return lsdtt_outlet_refetch_action::refetch_tight;
        }
        return lsdtt_outlet_refetch_action::keep;
    }

    if (options_.verify && n_checked_ < budget_)
    {
        const double cx = 0.5 * (box_.west + box_.east), cy = 0.5 * (box_.south + box_.north);
        const double hx = 0.5 * (box_.east - box_.west) * options_.expand_factor;
        const double hy = 0.5 * (box_.north - box_.south) * options_.expand_factor;
        box_ = {std::max(-180.0, cx - hx), std::max(-90.0, cy - hy),
                std::min(180.0, cx + hx), std::min(90.0, cy + hy)};
        return lsdtt_outlet_refetch_action::refetch_wider;
    }
    if (have_verified_)
    {
        have_verified_ = false;
        box_ = verified_;
        ++budget_;
        return lsdtt_outlet_refetch_action::refetch_verified;
    }
    return options_.verify ? lsdtt_outlet_refetch_action::fail : lsdtt_outlet_refetch_action::keep;
}

} // namespace lsdtt
