// test_outlet_basin_verification.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for lsdtt_outlet_basin_verification_cpu: are the basins of a group of
// outlets wholly on a fetched DEM, what is their tight box, and which box is
// fetched next (lsdtt-fetch-raster, bounds_mode outlets, outlet_box_choice
// radius; fetch_dem_for_outlets in Python). No network: the DEMs sample an
// analytic landscape.
//
// The landscape is parallel valleys draining west, k_width apart, that end at a
// divide k_length east of the outlet:
//     z = 5000 + 0.002 u + 0.1 v,  u = k_length - |x - x0 - k_length|,
//     v = distance to the nearest valley axis.
// Each hillslope cell drains straight to its axis, so the basin at the outlet
// (x0, y0) is the k_length x k_width rectangle east of it. A 100 m deep pit
// can be put on the axis, 30 % of the way up.
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/core/lsdtt_gdal_init.hpp"
#include "../../src/core/lsdtt_vector_utils.hpp"
#include "../../src/cpu/lsdtt_outlet_basin_verification_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"

namespace
{
int g_n_checks = 0, g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

using action = lsdtt::lsdtt_outlet_refetch_action;
using verification = lsdtt::lsdtt_outlet_basin_verification_result;

constexpr double k_x0 = 500000.0, k_y0 = 5150000.0;   // UTM 32N, 46.5 N 9 E
constexpr double k_length = 9000.0, k_width = 3000.0, k_dx = 90.0;

std::string wkt()
{
    lsdtt::lsdtt_raster_meta m;
    m.set_crs_from_epsg(32632);
    return m.crs_wkt;
}

double elevation(double x, double y, bool pit)
{
    const double u = k_length - std::fabs(x - k_x0 - k_length);
    const double v = std::fabs(std::remainder(y - k_y0, k_width));
    double z = 5000.0 + 0.002 * u + 0.1 * v;
    if (pit && std::fabs(x - k_x0 - 0.3 * k_length) < 300.0 && v < 300.0) z -= 100.0;
    return z;
}

// A DEM reaching these distances (m) from the outlet; cell centres on the axis.
// ring: the outermost ring of cells is nodata.
lsdtt::lsdtt_raster_cpu dem_around(double west, double south, double east, double north,
                                   bool pit, bool ring = false)
{
    const auto cells = [](double metres) { return static_cast<int>(std::ceil(metres / k_dx)); };
    lsdtt::lsdtt_raster_meta m;
    m.cell_size = k_dx;
    m.n_cols = cells(west) + cells(east) + 1;
    m.n_rows = cells(south) + cells(north) + 1;
    m.x_min = k_x0 - (cells(west) + 0.5) * k_dx;
    m.y_min = k_y0 - (cells(south) + 0.5) * k_dx;
    m.set_crs_from_epsg(32632);
    std::vector<float> z(static_cast<std::size_t>(m.n_rows) * m.n_cols, -9999.0f);
    std::vector<std::uint8_t> valid(z.size(), 0);
    for (int r = 0; r < m.n_rows; ++r)
        for (int c = 0; c < m.n_cols; ++c)
        {
            if (ring && (r == 0 || c == 0 || r == m.n_rows - 1 || c == m.n_cols - 1)) continue;
            const std::size_t i = static_cast<std::size_t>(r) * m.n_cols + c;
            z[i] = static_cast<float>(elevation(m.x_min + (c + 0.5) * k_dx, m.y_max() - (r + 0.5) * k_dx, pit));
            valid[i] = 1;
        }
    return lsdtt::lsdtt_raster_cpu(std::move(z), std::move(valid), m);
}

lsdtt::lsdtt_outlet_bounds_record outlet_at(int id, double dx, double dy)
{
    static const auto to_lonlat = lsdtt::lsdtt_coordinate_transform::from_epsg(wkt(), 4326);
    lsdtt::lsdtt_outlet_bounds_record rec;
    rec.point_id = id;
    rec.longitude = k_x0 + dx;
    rec.latitude = k_y0 + dy;
    to_lonlat.transform_in_place(rec.longitude, rec.latitude);
    rec.status = "ok";
    return rec;
}

verification verify(const lsdtt::lsdtt_raster_cpu& dem, const std::vector<lsdtt::lsdtt_outlet_bounds_record>& outlets,
                    const std::string& snapping = "none", std::uint64_t threshold = 500)
{
    lsdtt::lsdtt_dem_group group;
    for (std::size_t i = 0; i < outlets.size(); ++i) group.record_indices.push_back(i);
    lsdtt::lsdtt_outlet_basin_verification_options o;
    o.snapping_method = snapping;
    o.contributing_pixels_threshold = threshold;
    o.required_edge_buffer_pixels = 3;
    o.required_nodata_buffer_pixels = 1;
    o.tight_bbox_buffer_pixels = 3;
    return lsdtt::verify_outlet_group_basins(dem, group, outlets, o);
}

double area_km2(const verification& v)
{
    return std::count_if(v.basin_labels.begin(), v.basin_labels.end(), [](int l) { return l >= 0; }) *
           k_dx * k_dx / 1.0e6;
}

// The tight box as distances (m) from the outlet: west, south, east, north.
struct reach { double w, s, e, n; };
reach tight_reach(const verification& v)
{
    static const auto to_utm = lsdtt::lsdtt_coordinate_transform::from_source_epsg(4326, wkt());
    double x0 = v.tight_west, y0 = v.tight_south, x1 = v.tight_east, y1 = v.tight_north;
    to_utm.transform_in_place(x0, y0);
    to_utm.transform_in_place(x1, y1);
    return {k_x0 - x0, k_y0 - y0, x1 - k_x0, y1 - k_y0};
}
std::string text(const reach& r)
{
    return std::to_string(r.w) + " " + std::to_string(r.s) + " " + std::to_string(r.e) + " " + std::to_string(r.n);
}
bool about(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

// The basin must not stop at a pit: on the raw DEM only the 30 % of the valley
// below the pit drains to the outlet.
void test_pit()
{
    std::cout << "--- pit on the valley axis ---\n";
    const double basin = k_length * k_width / 1.0e6;
    for (const bool pit : {false, true})
    {
        const std::string label = pit ? "with a pit: " : "no pit: ";
        const verification v = verify(dem_around(3000, 4000, 12000, 4000, pit), {outlet_at(7, 0, 0)});
        check(label + "passes", v.ok, v.message);
        check(label + "the basin is the whole valley", about(area_km2(v), basin, 0.05 * basin),
              std::to_string(area_km2(v)) + " km^2, expected " + std::to_string(basin));
        const reach t = tight_reach(v);
        // Half the valley's width plus the 3-pixel buffer; a cell or two of play.
        check(label + "the tight box holds it",
              v.tight_bbox_valid && about(t.e, k_length + 3 * k_dx, 2.5 * k_dx) &&
                  about(t.n, 0.5 * k_width + 3 * k_dx, 2.5 * k_dx) &&
                  about(t.s, 0.5 * k_width + 3 * k_dx, 2.5 * k_dx),
              text(t));
        check(label + "the label is the point id",
              std::count(v.basin_labels.begin(), v.basin_labels.end(), 7) > 0);
    }
}

// A basin that runs off the DEM has no known extent, so no tight box.
void test_incomplete_basin()
{
    std::cout << "--- basin cut by the DEM ---\n";
    const verification v = verify(dem_around(3000, 4000, 5000, 4000, true), {outlet_at(1, 0, 0)});
    check("a cut basin fails", !v.ok && v.message.find("raster edge") != std::string::npos, v.message);
    check("a cut basin gives no tight box", !v.tight_bbox_valid);
    check("the edge margin is that of the whole basin", v.min_edge_margin_pixels == 0.0,
          std::to_string(v.min_edge_margin_pixels));

    // The first outlet's basin is complete, the second is not on the DEM: a box
    // from the first alone would lose the second.
    const verification two = verify(dem_around(3000, 4000, 12000, 4000, false),
                                    {outlet_at(1, 0, 0), outlet_at(2, 0, 50000)});
    check("an outlet off the DEM fails the group", !two.ok && !two.tight_bbox_valid, two.message);

    const verification none = verify(dem_around(3000, 4000, 12000, 4000, false),
                                     {outlet_at(1, 0, 0)}, "expanding_square", 1000000);
    check("an outlet that cannot be snapped fails without a tight box",
          !none.ok && !none.tight_bbox_valid && none.message.find("could not snap") != std::string::npos,
          none.message);
}

// Snapping can leave the outlet outside its basin; the next DEM must hold it.
void test_outlet_kept_in_box()
{
    std::cout << "--- outlet off its channel ---\n";
    // In the next valley, beyond the basin and its 3-pixel buffer (1770 m) but
    // within the 25-pixel search of its axis. The DEM cuts the next valley's
    // basin, so the axis at the origin has the largest area.
    const double off = 2100.0;
    const verification v = verify(dem_around(3000, 4000, 12000, 4000, false), {outlet_at(1, 0, off)},
                                  "largest_area");
    check("passes", v.ok, v.message);
    const reach t = tight_reach(v);
    check("the tight box holds the outlet as given", v.tight_bbox_valid && t.n > off, text(t));
}

// Nodata in the outermost ring only: the routing is done on a larger grid, but
// every result is on the DEM's.
void test_nodata_ring()
{
    std::cout << "--- nodata in the outer ring ---\n";
    const lsdtt::lsdtt_raster_cpu plain = dem_around(3000, 4000, 12000, 4000, true);
    const lsdtt::lsdtt_raster_cpu ringed = dem_around(3000, 4000, 12000, 4000, true, true);
    const verification a = verify(plain, {outlet_at(1, 0, 0)}), b = verify(ringed, {outlet_at(1, 0, 0)});
    check("both pass", a.ok && b.ok, a.message + " / " + b.message);
    check("the labels are the size of the DEM",
          b.basin_labels.size() == static_cast<std::size_t>(ringed.n_rows()) * ringed.n_cols());
    check("the same basin", a.basin_labels == b.basin_labels);
    check("the same snapped pixel",
          a.snapped_outlets.size() == 1 && b.snapped_outlets.size() == 1 &&
              a.snapped_outlets[0].snapped_row == b.snapped_outlets[0].snapped_row &&
              a.snapped_outlets[0].snapped_col == b.snapped_outlets[0].snapped_col &&
              a.snapped_outlets[0].snapped_flat == b.snapped_outlets[0].snapped_flat);
}

verification canned(bool ok, const lsdtt::lsdtt_lonlat_box& tight = {})
{
    verification v;
    v.ok = ok;
    v.tight_bbox_valid = ok && tight.east > tight.west;
    v.tight_west = tight.west; v.tight_south = tight.south;
    v.tight_east = tight.east; v.tight_north = tight.north;
    return v;
}
bool same(const lsdtt::lsdtt_lonlat_box& a, const lsdtt::lsdtt_lonlat_box& b)
{
    return about(a.west, b.west, 1e-9) && about(a.south, b.south, 1e-9) && about(a.east, b.east, 1e-9) &&
           about(a.north, b.north, 1e-9);
}

void test_refetch_decisions()
{
    std::cout << "--- which box next ---\n";
    const lsdtt::lsdtt_lonlat_box first{9.0, 46.0, 10.0, 47.0}, small{9.4, 46.4, 9.6, 46.6};
    lsdtt::lsdtt_outlet_refetch_options o;
    o.max_iters = 3;
    o.expand_factor = 2.0;
    {
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        check("a pass fetches the tight box", g.next(canned(true, small)) == action::refetch_tight && same(g.box(), small));
        check("which is then kept", g.next(canned(true, small)) == action::keep && same(g.box(), small));
    }
    {
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        const lsdtt::lsdtt_lonlat_box close{9.001, 46.001, 9.999, 46.999};
        check("a box less than 2 % smaller is not worth a fetch",
              g.next(canned(true, close)) == action::keep && same(g.box(), first));
    }
    {
        // The last allowed fetch passes: the tight box is still fetched, so the
        // box on record is that of the DEM on disk.
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        const bool wide1 = g.next(canned(false)) == action::refetch_wider && same(g.box(), {8.5, 45.5, 10.5, 47.5});
        const bool wide2 = g.next(canned(false)) == action::refetch_wider && same(g.box(), {7.5, 44.5, 11.5, 48.5});
        check("a failure widens about the centre", wide1 && wide2);
        check("a pass on the last fetch still fetches the tight box",
              g.next(canned(true, small)) == action::refetch_tight && same(g.box(), small));
        check("and ends there", g.next(canned(true, small)) == action::keep && same(g.box(), small));
    }
    {
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        (void)g.next(canned(false));
        (void)g.next(canned(false));
        check("three failures fail the group", g.next(canned(false)) == action::fail);
    }
    {
        o.max_iters = 1;
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        (void)g.next(canned(true, small));
        check("a tight box that fails goes back to the box that passed",
              g.next(canned(false)) == action::refetch_verified && same(g.box(), first));
        check("which is kept", g.next(canned(true, small)) == action::keep && same(g.box(), first));
    }
    {
        o.verify = false;
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        check("no verification: a failed check keeps the DEM and its box",
              g.next(canned(false)) == action::keep && same(g.box(), first));
        lsdtt::lsdtt_outlet_group_refetch h(first, o);
        check("no verification: a known basin is still fetched tightly",
              h.next(canned(true, small)) == action::refetch_tight);
    }
    {
        o.tight_refetch = false;
        lsdtt::lsdtt_outlet_group_refetch g(first, o);
        check("tight_refetch off keeps the first box", g.next(canned(true, small)) == action::keep);
    }
}

// The two together, from a DEM that cuts the basin: the box only ever grows
// until the basin is whole, and ends on the basin.
void test_grows_to_the_basin()
{
    std::cout << "--- from a cut basin to the tight box ---\n";
    static const auto to_utm = lsdtt::lsdtt_coordinate_transform::from_source_epsg(4326, wkt());
    const auto outlet = outlet_at(1, 0, 0);
    lsdtt::lsdtt_outlet_refetch_options o;
    o.max_iters = 4;
    o.expand_factor = 1.6;
    lsdtt::lsdtt_lonlat_box box = lsdtt::box_around_point(outlet.longitude, outlet.latitude, 5.0);
    lsdtt::lsdtt_outlet_group_refetch g(box, o);
    std::string path;
    verification v;
    for (int i = 0; i < 10; ++i)
    {
        double x0 = g.box().west, y0 = g.box().south, x1 = g.box().east, y1 = g.box().north;
        to_utm.transform_in_place(x0, y0);
        to_utm.transform_in_place(x1, y1);
        v = verify(dem_around(k_x0 - x0, k_y0 - y0, x1 - k_x0, y1 - k_y0, true), {outlet});
        const action a = g.next(v);
        path += a == action::refetch_wider ? "w" : a == action::refetch_tight ? "t"
              : a == action::keep ? "k" : a == action::fail ? "f" : "v";
        if (a == action::keep || a == action::fail) break;
    }
    check("widens, then tightens, then keeps", path == "wwtk", path);
    check("the kept DEM holds the whole valley", v.ok && about(area_km2(v), 27.0, 1.5),
          std::to_string(area_km2(v)));
}
} // namespace

// Every failed outlet is named with its reason, and the advice names the
// parameters to change, of lsdtt-fetch-raster or of the Python function. The numbers are those of the DEM's box.
void test_advice()
{
    std::cout << "--- advice for failed outlets ---\n";
    using reason = lsdtt::lsdtt_outlet_check_failure;
    const auto has = [](const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; };
    const lsdtt::lsdtt_raster_cpu dem = dem_around(3000, 4000, 5000, 4000, false);
    const verification v = verify(dem, {outlet_at(4, -9000, 0), outlet_at(5, 0, 0), outlet_at(6, 0, 30000)});
    check("all failed outlets are listed, in order",
          v.failed_outlets.size() == 3 && v.failed_outlets[0].outlet_id == 4 &&
              v.failed_outlets[0].reason == reason::outside_dem && v.failed_outlets[1].outlet_id == 5 &&
              v.failed_outlets[1].reason == reason::reaches_edge && v.failed_outlets[2].outlet_id == 6 &&
              v.failed_outlets[2].reason == reason::outside_dem);
    check("the message is that of the first", v.message == "outlet lies outside DEM", v.message);

    lsdtt::lsdtt_outlet_basin_verification_options o;
    o.snapping_method = "downstream";
    o.contributing_pixels_threshold = 1000;
    // 0.4 degrees of latitude: 22.3 km from the centre, so twice that is 45 km.
    const lsdtt::lsdtt_lonlat_box box{-2.8, 55.4, -2.5, 55.8};
    std::string text = lsdtt::outlet_group_failure_advice(v, o, box, 30.0);
    check("a cut basin: a radius and the other way to size the DEM",
          has(text, "outlet 5 (") && has(text, "prefetch_initial_radius_km: 45 ") &&
              has(text, "outlet_box_choice: reported_area"), text);
    check("outlets off the DEM are named together", has(text, "outlet 4 (") && has(text, "outlet 6 ("), text);
    check("no advice for reasons that did not occur",
          !has(text, "touches nodata") && !has(text, "No channel"), text);

    const verification unsnapped = verify(dem, {outlet_at(1, 0, 0)}, "expanding_square", 1000000);
    text = lsdtt::outlet_group_failure_advice(unsnapped, o, box, 30.0);
    check("no channel: the threshold and its area", has(text, "1000 (0.9 km^2 at 30 m)") &&
          has(text, "basin_outlet_snapping_method: largest_area"), text);

    // The basin of a DEM with a nodata ring whose edge buffer is met.
    verification nodata;
    nodata.failed_outlets.push_back({9, 1.0, 2.0, reason::near_nodata});
    text = lsdtt::outlet_group_failure_advice(nodata, o, box, 30.0);
    check("near nodata: the sea is one of the cases",
          has(text, "outlet 9 (1, 2)") && has(text, "final_basin_nodata_buffer_pixels: 0"), text);

    using advice_style = lsdtt::lsdtt_outlet_advice_style;
    const auto advice_for = [&](reason why, advice_style style, const std::string& snapping = "downstream")
    {
        verification one;
        one.failed_outlets.push_back({3, -2.65, 55.6, why});
        lsdtt::lsdtt_outlet_basin_verification_options one_options = o;
        one_options.snapping_method = snapping;
        return lsdtt::outlet_group_failure_advice(one, one_options, box, 30.0, style);
    };

    // The whole text for lsdtt-fetch-raster, word for word.
    const auto same_text = [](const std::string& name, const std::string& got, const std::string& expected)
    { check("lsdtt-fetch-raster text: " + name, got == expected, got); };
    same_text("basin cut", advice_for(reason::reaches_edge, advice_style::cli),
        "  The basin runs off the DEM, so its full extent is not known: outlet 3 (-2.65, 55.6)\n"
        "  To fix this, do one of these:\n"
        "    - set prefetch_initial_radius_km: 45 or more (this DEM reaches about 22 km from its centre)\n"
        "    - give the drainage area of each outlet (km^2) in a column of the outlet file,\n"
        "      name it in sample_points_reported_area_column, and set\n"
        "      outlet_box_choice: reported_area, which fits the DEM to each basin\n"
        "    - raise final_verify_max_iters or final_verify_expand_factor to widen further\n");
    same_text("near nodata", advice_for(reason::near_nodata, advice_style::cli),
        "  The basin touches nodata: outlet 3 (-2.65, 55.6)\n"
        "  To fix this, look at the DEM and do one of these:\n"
        "    - nodata along the side of the DEM: set prefetch_initial_radius_km: 45 or more\n"
        "    - a gap in the data: use another dem_source, or run_fetched_nodata_fill: true\n"
        "      in a separate run with bounds_mode: manual\n"
        "    - only the sea next to a coastal outlet: set final_basin_nodata_buffer_pixels: 0\n");
    same_text("no channel", advice_for(reason::not_snapped, advice_style::cli),
        "  No channel was found for the outlet: outlet 3 (-2.65, 55.6)\n"
        "  A channel needs basin_outlet_contributing_pixels_threshold: 1000 (0.9 km^2 at 30 m)\n"
        "  To fix this, do one of these:\n"
        "    - check that the outlet lies on or next to its channel, and move it if not\n"
        "    - set basin_outlet_snapping_method: largest_area, which takes the largest\n"
        "      channel within basin_outlet_snap_max_search_radius_pixels (25 now)\n"
        "    - for a small basin, lower basin_outlet_contributing_pixels_threshold\n"
        "    - for a large river, set prefetch_initial_radius_km: 45 or more, as the DEM may cut it\n");
    same_text("no data at the outlet", advice_for(reason::not_snapped, advice_style::cli, "none"),
        "  There is no data at the outlet: outlet 3 (-2.65, 55.6)\n"
        "  To fix this, check its coordinates (WGS84 longitude, latitude), or use a\n"
        "  dem_source that covers it\n");
    same_text("outlet off the DEM", advice_for(reason::outside_dem, advice_style::cli),
        "  The outlet is not on the DEM: outlet 3 (-2.65, 55.6)\n"
        "  To fix this, check its coordinates (WGS84 longitude, latitude) and that the\n"
        "  dem_source covers it\n");
    check("the lsdtt-fetch-raster text is the default",
          lsdtt::outlet_group_failure_advice(nodata, o, box, 30.0) ==
              lsdtt::outlet_group_failure_advice(nodata, o, box, 30.0, advice_style::cli));

    // The text for Python names the keywords of fetch_dem_for_outlets, and no
    // parameter that only lsdtt-fetch-raster has.
    struct python_case { reason why; const char* snapping; std::vector<std::string> keywords; };
    for (const python_case& c : std::vector<python_case>{
             {reason::reaches_edge, "downstream", {"set initial_radius_km=45 ", "verify_max_iters",
              "verify_expand_factor", "fetch_dem_fitted_to_basins"}},
             {reason::near_nodata, "downstream", {"set initial_radius_km=45 ", "another source",
              "nodata_buffer_pixels=0", "fetch_dem(..., run_fetched_nodata_fill=True)"}},
             {reason::not_snapped, "downstream", {"contributing_pixels_threshold=1000 (0.9 km^2 at 30 m)",
              "snapping_method=\"largest_area\"", "max_search_radius_pixels (25 now)",
              "set initial_radius_km=45 "}},
             {reason::not_snapped, "none", {"  source that covers it"}},
             {reason::outside_dem, "downstream", {"  source covers it"}}})
    {
        text = advice_for(c.why, advice_style::python, c.snapping);
        const std::string name = "Python text " + std::to_string(static_cast<int>(c.why)) + " (" + c.snapping + "): ";
        bool named = has(text, "outlet 3 (-2.65, 55.6)");
        for (const std::string& keyword : c.keywords) named = named && has(text, keyword);
        check(name + "the outlet and the keywords", named, text);
        bool none = true;
        for (const char* cli_name : {"prefetch_", "final_verify_", "final_basin_", "basin_outlet_",
                                     "dem_source", "bounds_mode"})
            none = none && !has(text, cli_name);
        check(name + "no lsdtt-fetch-raster parameter", none, text);
    }

    const verification good = verify(dem_around(3000, 4000, 12000, 4000, false), {outlet_at(7, 0, 0)});
    check("a pass has no failed outlets and no advice",
          good.failed_outlets.empty() && lsdtt::outlet_group_failure_advice(good, o, box, 30.0).empty());
    bool all = true, python_names = true;
    for (const char* status : {"incomplete", "not_snapped", "area_mismatch", "fetch_failed", "invalid_coordinate"})
    {
        all = all && !lsdtt::outlet_dem_size_advice(status).empty();
        text = lsdtt::outlet_dem_size_advice(status, advice_style::python);
        all = all && !text.empty();
        for (const char* cli_name : {"final_verify_", "sample_basin_", "sample_points_", "prefetch_initial_"})
            python_names = python_names && !has(text, cli_name);
    }
    check("reported_area: every status but complete has advice",
          all && lsdtt::outlet_dem_size_advice("complete").empty() &&
              lsdtt::outlet_dem_size_advice("complete", advice_style::python).empty());
    check("reported_area: the Python advice names no parameter that only the CLI has", python_names);
}

int main()
{
    lsdtt::gdal_init();
    test_pit();
    test_incomplete_basin();
    test_outlet_kept_in_box();
    test_nodata_ring();
    test_refetch_decisions();
    test_grows_to_the_basin();
    test_advice();
    std::cout << "\n" << g_n_checks - g_n_failed << " / " << g_n_checks << " checks passed\n";
    return g_n_failed == 0 ? 0 : 1;
}
