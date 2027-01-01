#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <map>
#include <optional>
#include <utility>
#include <stdexcept>
#include <string>
#include <cstdint>
#include <optional>

#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <gdal_priv.h>
#include <Python.h>

#include <core/lsdtt_gdal_init.hpp>
#include <core/lsdtt_secret.hpp>
#include <core/lsdtt_dem_grouping.hpp>
#include <cpu/lsdtt_outlet_basin_verification_cpu.hpp>
#include <cpu/lsdtt_outlet_dem_sizing_cpu.hpp>
#include <cpu/lsdtt_raster_fetch_void_fill_cpu.hpp>
#include <cpu/lsdtt_sea_mask_cpu.hpp>
#include <core/lsdtt_http_fetch.hpp>
#include <core/lsdtt_macrostrat_fetch.hpp>
#include <core/lsdtt_octopus_fetch.hpp>
#include <core/lsdtt_river_line_fetch.hpp>
#include <chrono>

#include "binding_common.hpp"
#include "rotation_frames.hpp"

namespace lsdtt3_python {
namespace {

lsdtt::lsdtt_dem_source source_from_name(const std::string& source)
{
    lsdtt::lsdtt_dem_source parsed;
    if (!lsdtt::parse_dem_source(source, parsed))
    {
        throw std::invalid_argument(
            "source must be one of " + lsdtt::dem_source_name_list()
        );
    }
    return parsed;
}

// The catalogue sources (national and polar DEMs), as opposed to the frozen
// Copernicus / OpenTopography / Planetary Computer paths.
bool is_catalogue_source(lsdtt::lsdtt_dem_source source)
{
    return !lsdtt::dem_source_info(source).legacy_path;
}

void warn(const std::string& text)
{
    if (PyErr_WarnEx(PyExc_UserWarning, text.c_str(), 2) < 0) throw nb::python_error();
}

// The OpenTopography key, from the environment only (never prompted for).
lsdtt::lsdtt_secret_result opentopography_secret()
{
    lsdtt::lsdtt_secret_result secret = lsdtt::resolve_secret({
        "OT_API_KEY", "OT_API_KEY_FILE", "OpenTopography API key", false
    });
    if (!secret.warning.empty()) warn(secret.warning);
    return secret;
}

// The limits lsdtt-fetch-raster applies to every source, and its link
// diagnosis (on in the CLI and here; off by default in the library).
void set_fetch_limits(lsdtt::lsdtt_fetch_options& options, std::int64_t max_output_pixels,
                      double max_download_megabytes, int max_tiles,
                      int request_delay_milliseconds)
{
    options.diagnose_link_failures = true;
    options.max_output_pixels = max_output_pixels;
    options.max_download_megabytes = max_download_megabytes;
    options.max_tiles = max_tiles;
    options.request_delay_milliseconds = request_delay_milliseconds;
}

Raster fetch_dem(
    double west, double south, double east, double north,
    const std::string& source, int target_epsg,
    std::optional<double> grid_spacing_given, const std::string& resampling, double nodata_value,
    int size_pixels, const std::string& cache_dir, const std::string& ot_dem_type,
    const std::string& pc_collection, const std::string& pc_asset,
    int http_timeout_seconds, int http_connect_timeout_seconds, int http_max_retry,
    nb::object frame, bool fetch_from_linear_feature, const std::string& fetch_feature_fname,
    const std::string& fetch_feature_layer, double linear_feature_fetch_width,
    double linear_feature_fetch_end_buffer, bool rotate_after_fetch,
    double source_resolution_metres, const std::string& surface_model_choice,
    const std::string& source_collection_choice, std::int64_t max_output_pixels,
    double max_download_megabytes, int max_tiles, int request_delay_milliseconds,
    bool run_fetched_nodata_fill, const std::string& nodata_fill_secondary_source,
    const std::string& nodata_fill_method_choice, const std::string& nodata_fill_scope_choice,
    double nodata_fill_sea_tolerance_metres, double nodata_fill_min_elevation,
    const std::string& sea_mask_fname, const std::string& sea_mask_layer,
    const std::string& sea_mask_side_choice, double sea_mask_max_distance_metres,
    bool nodata_fill_allow_datum_mismatch, int nodata_fill_max_iter)
{
    lsdtt::gdal_init();
    // The fill options, checked before any download (as lsdtt-fetch-raster).
    lsdtt::lsdtt_fetched_void_fill_options fill;
    if (run_fetched_nodata_fill)
    {
        fill.secondary_source = source_from_name(nodata_fill_secondary_source);
        fill.stage.fill.method = nodata_fill_method_choice;
        fill.stage.fill.scope = nodata_fill_scope_choice;
        fill.stage.fill.sea_tolerance_metres = nodata_fill_sea_tolerance_metres;
        fill.stage.fill.max_iter = nodata_fill_max_iter;
        if (nodata_fill_max_iter <= 0)
            throw std::invalid_argument("nodata_fill_max_iter must be positive");
        fill.stage.resampling = resampling;
        fill.stage.allow_datum_mismatch = nodata_fill_allow_datum_mismatch;
        if (!sea_mask_fname.empty())
        {
            fill.stage.sea_vector_path = sea_mask_fname;
            fill.stage.sea_vector_layer = sea_mask_layer;
            fill.stage.sea_vector_options.side =
                lsdtt::parse_sea_side_choice(sea_mask_side_choice, "sea_mask_side_choice");
            fill.stage.sea_vector_options.max_distance_metres = sea_mask_max_distance_metres;
            if (nodata_fill_min_elevation != -9999.0)
                warn("nodata_fill_min_elevation is ignored: sea_mask_fname decides the sea "
                     "(every other void is land)");
        }
        else if (nodata_fill_min_elevation != -9999.0)
            fill.stage.fill.min_elevation = nodata_fill_min_elevation;
        const std::string fill_error = lsdtt::check_void_fill_options(
            fill.stage.fill, true, "nodata_fill_secondary_source");
        if (!fill_error.empty()) throw std::invalid_argument(fill_error);
        if (fill.secondary_source == lsdtt::lsdtt_dem_source::opentopography)
        {
            const lsdtt::lsdtt_secret_result secret = opentopography_secret();
            if (!secret.found)
                throw std::runtime_error("the void-fill secondary (opentopography) needs an "
                                         "OpenTopography API key: " + secret.message);
            fill.secondary_api_key = secret.value;
        }
    }
    const lsdtt::lsdtt_dem_source parsed_source = source_from_name(source);
    // grid_spacing not given: the frame's cell size, or the source's default.
    double grid_spacing = 0.0;
    if (grid_spacing_given) grid_spacing = *grid_spacing_given;
    else if (!frame.is_none())
        grid_spacing = nb::cast<const RotationFrame&>(frame).native().frame.cell_size;
    else grid_spacing = lsdtt::default_dem_grid_spacing(
        parsed_source, source_resolution_metres, source_collection_choice);
    lsdtt::lsdtt_fetch_options options;
    options.west = west;
    options.south = south;
    options.east = east;
    options.north = north;

    // The area from a frame or a feature file (lsdtt-fetch-raster's
    // fetch_from_linear_feature), refusing every other way of giving one.
    const bool have_frame = !frame.is_none();
    const bool any_edge = std::isfinite(west) || std::isfinite(south) ||
                          std::isfinite(east) || std::isfinite(north);
    if (have_frame || fetch_from_linear_feature)
    {
        const char* what = have_frame ? "frame" : "fetch_from_linear_feature";
        if (have_frame && fetch_from_linear_feature)
            throw std::invalid_argument("frame and fetch_from_linear_feature cannot be combined");
        if (any_edge)
            throw std::invalid_argument(std::string(what) + " defines the area itself, so it "
                                        "cannot be combined with west/south/east/north");
        if (size_pixels != 0)
            throw std::invalid_argument(std::string(what) + " cannot be combined with size_pixels");
    }
    else if (!std::isfinite(west) || !std::isfinite(south) ||
             !std::isfinite(east) || !std::isfinite(north))
    {
        throw std::invalid_argument(
            "give west, south, east and north, or frame, or fetch_from_linear_feature");
    }
    if (!fetch_from_linear_feature && !fetch_feature_fname.empty())
    {
        if (PyErr_WarnEx(PyExc_UserWarning,
                         "fetch_feature_fname is set but fetch_from_linear_feature is False, "
                         "so it is ignored", 2) < 0)
            throw nb::python_error();
    }
    if (have_frame)
    {
        const RotationFrame& rf = nb::cast<const RotationFrame&>(frame);
        if (target_epsg != 0)
            throw std::invalid_argument(
                "target_epsg cannot be given with frame: the frame carries its rotate-back "
                "target (RotationFrame.from_feature(..., target_epsg=...))");
        if (std::abs(rf.native().frame.cell_size - grid_spacing) > 1e-9 * grid_spacing)
            throw std::invalid_argument(
                "grid_spacing (" + std::to_string(grid_spacing) + ") must equal the frame's "
                "cell_size (" + std::to_string(rf.native().frame.cell_size) + ")");
        options.use_frame = true;
        options.frame = rf.native().frame;
        options.target_epsg = rf.native().target.epsg;
    }
    else if (fetch_from_linear_feature)
    {
        if (fetch_feature_fname.empty())
            throw std::invalid_argument(
                "fetch_from_linear_feature needs fetch_feature_fname (a line, two points or "
                "polygon file)");
        const lsdtt::lsdtt_frame_from_feature_result fr = lsdtt::frame_from_feature_file(
            fetch_feature_fname, fetch_feature_layer, linear_feature_fetch_width,
            linear_feature_fetch_end_buffer, grid_spacing);
        for (const auto& w : fr.warnings)
            if (PyErr_WarnEx(PyExc_UserWarning, w.c_str(), 2) < 0) throw nb::python_error();
        if (!fr.ok) throw std::invalid_argument(fr.message);
        if (rotate_after_fetch)
        {
            options.use_frame = true;
            options.frame = fr.frame;
        }
        else
        {
            lsdtt::fetch_bbox_for_frame(fr.frame, 0.0, options.west, options.south,
                                        options.east, options.north);
        }
    }
    options.source = parsed_source;
    options.target_epsg = target_epsg;
    options.grid_spacing = grid_spacing;
    options.resampling = resampling;
    options.no_data_value = nodata_value;
    options.size_px = size_pixels;
    options.cache_dir = cache_dir;
    options.ot_dem_type = ot_dem_type;
    options.pc_collection = pc_collection;
    options.pc_asset = pc_asset;
    options.http_timeout_seconds = http_timeout_seconds;
    options.http_connect_timeout_seconds = http_connect_timeout_seconds;
    options.http_max_retry = http_max_retry;
    options.source_resolution_metres = source_resolution_metres;
    options.surface_model_choice = surface_model_choice;
    options.source_collection_choice = source_collection_choice;
    set_fetch_limits(options, max_output_pixels, max_download_megabytes, max_tiles,
                     request_delay_milliseconds);
    // As lsdtt-fetch-raster: an area with no valid cell is kept so it can be filled.
    options.allow_no_valid_cells = run_fetched_nodata_fill;
    const std::string lerc_warning = lsdtt::lerc_source_warning(options.source);
    if (!lerc_warning.empty()) warn(lerc_warning);

    if (options.source == lsdtt::lsdtt_dem_source::opentopography)
    {
        const lsdtt::lsdtt_secret_result secret = opentopography_secret();
        if (secret.found) options.api_key = secret.value;
    }
    static std::uint64_t request_id = 0;
    const std::string temporary_path =
        "/vsimem/lsdtt3-fetch-" + std::to_string(++request_id) + ".tif";
    const lsdtt::lsdtt_fetch_result result =
        lsdtt::fetch_dem(options, temporary_path);
    if (!result.ok)
    {
        throw std::runtime_error(lsdtt::mask_secret(result.message, options.api_key));
    }

    try
    {
        for (const std::string& w : result.warnings) warn(lsdtt::mask_secret(w, options.api_key));
        if (run_fetched_nodata_fill)
        {
            const lsdtt::lsdtt_void_fill_stage_result vf =
                lsdtt::fill_fetched_dem_voids(temporary_path, options, fill);
            const auto masked = [&](const std::string& text)
            {
                return lsdtt::mask_secret(lsdtt::mask_secret(text, options.api_key),
                                          fill.secondary_api_key);
            };
            for (const std::string& w : vf.warnings) warn(masked(w));
            if (!vf.ok) throw std::runtime_error(masked(vf.message));
            if (vf.fill.n_sea > 0 && fill.stage.sea_vector_path.empty() &&
                !std::isfinite(fill.stage.fill.min_elevation))
                warn("the sea was found by the about-0 m rule (edge-connected voids where the "
                     "secondary is within nodata_fill_sea_tolerance_metres of 0 m). Low coastal "
                     "land near 0 m joined to the sea can be called sea by it; give the "
                     "coastline as sea_mask_fname to fill every land void.");
        }
        Raster raster = Raster::read(temporary_path);
        VSIUnlink(temporary_path.c_str());
        return raster;
    }
    catch (...)
    {
        VSIUnlink(temporary_path.c_str());
        throw;
    }
}

// ---- run_source_link_check (every fetch CLI) ----
nb::list run_source_link_check(const std::string& tool, const std::string& dem_source)
{
    lsdtt::gdal_init();
    std::vector<lsdtt::lsdtt_link_check_entry> entries;
    if (tool == "fetch_raster")
    {
        if (!dem_source.empty())
        {
            const auto info = lsdtt::dem_source_info(source_from_name(dem_source));
            entries.push_back({info.name, lsdtt::dem_source_link_probe(info)});
        }
        else
            for (const auto& info : lsdtt::dem_source_catalogue())
                entries.push_back({info.name, lsdtt::dem_source_link_probe(info)});
    }
    else
    {
        if (!dem_source.empty())
            throw std::invalid_argument("dem_source is only used with tool='fetch_raster'");
        if (tool == "fetch_lithology")
            entries = {{"macrostrat_tiles", lsdtt::macrostrat_tile_link_probe()},
                       {"macrostrat_api", lsdtt::macrostrat_api_link_probe()}};
        else if (tool == "fetch_erosion_rates")
            entries = {{"octopus", lsdtt::octopus_link_probe()}};
        else if (tool == "fetch_river_lines")
            entries = {{"gb_os_open_rivers", lsdtt::os_open_rivers_api_link_probe()}};
        else
            throw std::invalid_argument("tool must be fetch_raster, fetch_lithology, "
                                        "fetch_erosion_rates or fetch_river_lines");
    }
    nb::list rows;
    for (const auto& e : entries)
    {
        lsdtt::lsdtt_link_diagnosis d;
        double ms = 0.0;
        {
            nb::gil_scoped_release release;
            const auto start = std::chrono::steady_clock::now();
            d = lsdtt::diagnose_link(e.spec);
            ms = std::chrono::duration<double, std::milli>(
                     std::chrono::steady_clock::now() - start).count();
        }
        nb::dict row;
        row["source"] = e.name;
        row["url"] = lsdtt::mask_url_query(e.spec.url);
        row["outcome"] = lsdtt::link_outcome_name(d.outcome);
        row["http_status"] = d.http_status;
        row["milliseconds"] = ms;
        row["reason"] = d.reason;
        row["reference_host_answered"] = d.reference_host_answered;
        rows.append(row);
    }
    return rows;
}

// A fetched DEM and what the fetch warned of, for the caller to issue if it
// keeps the DEM.
struct FetchedDem
{
    Raster raster;
    std::vector<std::string> warnings;   // masked
};

// A moved download link: every later fetch would fail too.
struct stale_link_error : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

FetchedDem fetch_with_options(const lsdtt::lsdtt_fetch_options& options, bool trim_nodata_ring = false)
{
    static std::uint64_t request_id = 0;
    const std::string temporary_path =
        "/vsimem/lsdtt3-outlet-fetch-" + std::to_string(++request_id) + ".tif";
    const lsdtt::lsdtt_fetch_result result =
        lsdtt::fetch_dem(options, temporary_path);
    if (!result.ok)
    {
        const std::string text = lsdtt::mask_secret(result.message, options.api_key);
        if (result.link_stale) throw stale_link_error(text);
        throw std::runtime_error(text);
    }
    std::vector<std::string> warnings;
    for (const std::string& w : result.warnings)
        warnings.push_back(lsdtt::mask_secret(w, options.api_key));
    try
    {
        if (trim_nodata_ring) lsdtt::trim_outer_nodata_ring(temporary_path);
        Raster raster = Raster::read(temporary_path);
        VSIUnlink(temporary_path.c_str());
        return {std::move(raster), std::move(warnings)};
    }
    catch (...)
    {
        VSIUnlink(temporary_path.c_str());
        throw;
    }
}

// The basin of each cell, nodata outside the basins. A group that failed the
// check has no labels (verify_outlet_group_basins clears them): all nodata.
Raster basin_label_raster(
    const Raster& reference,
    const lsdtt::lsdtt_outlet_basin_verification_result& verification)
{
    const std::size_t n_cells = reference.native().get_mask().size();
    std::vector<float> labels(n_cells, -1.0F);
    std::vector<std::uint8_t> mask(n_cells, 0);
    if (verification.basin_labels.size() == n_cells)
        for (std::size_t i = 0; i < n_cells; ++i)
            if (verification.basin_labels[i] >= 0)
            {
                labels[i] = static_cast<float>(verification.basin_labels[i]);
                mask[i] = 1;
            }
    auto label_meta = reference.native().get_meta();
    label_meta.no_data_value = -1.0;
    return Raster(lsdtt::lsdtt_raster_cpu(std::move(labels), std::move(mask), label_meta));
}

// The DEM with every cell outside the basins nodata; unchanged for a group
// that failed the check, whose basins are not known.
Raster mask_to_selected_basins(
    const Raster& raster,
    const lsdtt::lsdtt_outlet_basin_verification_result& verification)
{
    auto data = raster.native().get_data();
    auto mask = raster.native().get_mask();
    if (verification.basin_labels.size() != mask.size()) return raster;
    for (std::size_t i = 0; i < mask.size(); ++i)
        if (verification.basin_labels[i] < 0)
        {
            data[i] = static_cast<float>(raster.native().get_meta().no_data_value);
            mask[i] = 0;
        }
    return Raster(lsdtt::lsdtt_raster_cpu(
        std::move(data), std::move(mask), raster.native().get_meta()));
}

// The options of the basin check, refused with the rules lsdtt-fetch-raster has.
lsdtt::lsdtt_outlet_basin_verification_options outlet_check_options(
    std::string snapping_method, int contributing_pixels_threshold,
    int min_search_radius_pixels, int max_search_radius_pixels, int edge_buffer_pixels,
    int nodata_buffer_pixels, int tight_bbox_buffer_pixels)
{
    std::transform(snapping_method.begin(), snapping_method.end(), snapping_method.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (snapping_method != "none" && snapping_method != "expanding_square" &&
        snapping_method != "downstream" && snapping_method != "largest_area")
        throw std::invalid_argument(
            "snapping_method must be none, expanding_square, downstream or largest_area");
    if (contributing_pixels_threshold <= 0)
        throw std::invalid_argument("contributing_pixels_threshold must be > 0");
    if (min_search_radius_pixels < 0)
        throw std::invalid_argument("min_search_radius_pixels must be >= 0");
    if (max_search_radius_pixels < min_search_radius_pixels)
        throw std::invalid_argument(
            "max_search_radius_pixels must be >= min_search_radius_pixels");
    if (edge_buffer_pixels < 0) throw std::invalid_argument("edge_buffer_pixels must be >= 0");
    if (nodata_buffer_pixels < 0) throw std::invalid_argument("nodata_buffer_pixels must be >= 0");
    if (tight_bbox_buffer_pixels < 0)
        throw std::invalid_argument("tight_bbox_buffer_pixels must be >= 0");

    lsdtt::lsdtt_outlet_basin_verification_options o;
    o.snapping_method = snapping_method;
    o.contributing_pixels_threshold = static_cast<std::uint64_t>(contributing_pixels_threshold);
    o.min_search_radius_pixels = min_search_radius_pixels;
    o.max_search_radius_pixels = max_search_radius_pixels;
    o.required_edge_buffer_pixels = edge_buffer_pixels;
    o.required_nodata_buffer_pixels = nodata_buffer_pixels;
    o.tight_bbox_buffer_pixels = tight_bbox_buffer_pixels;
    return o;
}

std::vector<lsdtt::lsdtt_outlet_point_wgs84> wgs84_outlet_points(nb::object outlets)
{
    nb::object geopandas = nb::module_::import_("geopandas");
    if (!nb::isinstance(outlets, geopandas.attr("GeoDataFrame")))
        throw std::invalid_argument("outlets must be a GeoDataFrame of point geometries");
    if (outlets.attr("crs").is_none())
        throw std::invalid_argument("outlets must define a CRS");

    nb::object wgs84 = outlets.attr("to_crs")("EPSG:4326");
    nb::object geometry = wgs84.attr("geometry");
    std::vector<lsdtt::lsdtt_outlet_point_wgs84> points;
    const std::size_t n = nb::cast<std::size_t>(wgs84.attr("shape")[0]);
    points.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        nb::object point = geometry.attr("iloc")[i];   // by position, whatever the index
        if (point.is_none() || nb::cast<std::string>(point.attr("geom_type")) != "Point")
            throw std::invalid_argument("outlets must contain only non-empty Point geometries");
        points.push_back({static_cast<int>(i), nb::cast<double>(point.attr("x")),
                          nb::cast<double>(point.attr("y"))});
    }
    if (points.empty()) throw std::invalid_argument("outlets must not be empty");
    return points;
}

class OutletFetchResult
{
public:
    OutletFetchResult(std::vector<Raster> rasters,
                      lsdtt::lsdtt_outlet_bounds_discovery_result discovery,
                      std::vector<lsdtt::lsdtt_dem_group> groups,
                      std::vector<lsdtt::lsdtt_outlet_basin_verification_result> verification,
                      std::vector<Raster> basin_labels)
        : rasters_(std::move(rasters)), discovery_(std::move(discovery)), groups_(std::move(groups)),
          verification_(std::move(verification)), basin_labels_(std::move(basin_labels)) {}

    const std::vector<Raster>& rasters() const noexcept { return rasters_; }
    const lsdtt::lsdtt_outlet_bounds_discovery_result& discovery() const noexcept { return discovery_; }
    const std::vector<lsdtt::lsdtt_dem_group>& groups() const noexcept { return groups_; }
    const std::vector<lsdtt::lsdtt_outlet_basin_verification_result>& verification() const noexcept
    { return verification_; }
    const std::vector<Raster>& basin_labels() const noexcept { return basin_labels_; }

private:
    std::vector<Raster> rasters_;
    lsdtt::lsdtt_outlet_bounds_discovery_result discovery_;
    std::vector<lsdtt::lsdtt_dem_group> groups_;
    std::vector<lsdtt::lsdtt_outlet_basin_verification_result> verification_;
    std::vector<Raster> basin_labels_;
};

nb::object snapped_outlet_table(const OutletFetchResult& result)
{
    nb::dict columns;
    nb::list group_ids, outlet_ids, rows, cols, x, y;
    for (std::size_t i = 0; i < result.verification().size(); ++i)
    {
        const auto& meta = result.rasters()[i].native().get_meta();
        for (const auto& outlet : result.verification()[i].snapped_outlets)
        {
            group_ids.append(result.groups()[i].group_id); outlet_ids.append(outlet.outlet_id);
            rows.append(outlet.snapped_row); cols.append(outlet.snapped_col);
            x.append(meta.x_min + (static_cast<double>(outlet.snapped_col) + 0.5) * meta.cell_size);
            y.append(meta.y_max() - (static_cast<double>(outlet.snapped_row) + 0.5) * meta.cell_size);
        }
    }
    columns["group_id"] = std::move(group_ids); columns["outlet_id"] = std::move(outlet_ids);
    columns["row"] = std::move(rows); columns["col"] = std::move(cols);
    columns["x"] = std::move(x); columns["y"] = std::move(y);
    return nb::module_::import_("pandas").attr("DataFrame")(columns);
}

nb::object outlet_table(const OutletFetchResult& result)
{
    nb::dict columns;
    nb::list ids, longitude, latitude, status, iterations, west, south, east, north, message;
    for (const auto& record : result.discovery().records)
    {
        ids.append(record.point_id); longitude.append(record.longitude); latitude.append(record.latitude);
        status.append(record.status); iterations.append(record.iterations); west.append(record.west);
        south.append(record.south); east.append(record.east); north.append(record.north);
        message.append(record.message);
    }
    columns["outlet_id"] = std::move(ids); columns["longitude"] = std::move(longitude);
    columns["latitude"] = std::move(latitude); columns["status"] = std::move(status);
    columns["iterations"] = std::move(iterations); columns["west"] = std::move(west);
    columns["south"] = std::move(south); columns["east"] = std::move(east);
    columns["north"] = std::move(north); columns["message"] = std::move(message);
    return nb::module_::import_("pandas").attr("DataFrame")(columns);
}

nb::object group_table(const OutletFetchResult& result)
{
    nb::dict columns;
    nb::list ids, west, south, east, north, area, outlet_ids, verified, messages;
    for (std::size_t i = 0; i < result.groups().size(); ++i)
    {
        const auto& group = result.groups()[i];
        const auto& check = result.verification()[i];
        nb::list members;
        for (std::size_t index : group.record_indices)
            members.append(result.discovery().records[index].point_id);
        ids.append(group.group_id); west.append(group.west); south.append(group.south);
        east.append(group.east); north.append(group.north); area.append(group.area_km2);
        outlet_ids.append(std::move(members));
        verified.append(check.ok); messages.append(check.message);
    }
    columns["group_id"] = std::move(ids); columns["west"] = std::move(west);
    columns["south"] = std::move(south); columns["east"] = std::move(east);
    columns["north"] = std::move(north); columns["area_km2"] = std::move(area);
    columns["outlet_ids"] = std::move(outlet_ids);
    columns["basins_verified"] = std::move(verified);
    columns["verification_message"] = std::move(messages);
    return nb::module_::import_("pandas").attr("DataFrame")(columns);
}

OutletFetchResult fetch_dem_for_outlets(
    nb::object outlets, const std::string& source, int target_epsg,
    std::optional<double> grid_spacing,
    double initial_radius_km, bool auto_split_disconnected_basins,
    double split_cluster_gap_km, double max_final_dem_area_km2, double split_overlap_km,
    int max_basins_per_dem, const std::string& cache_dir, const std::string& resampling,
    double nodata_value, const std::string& snapping_method,
    int contributing_pixels_threshold, int edge_buffer_pixels,
    int nodata_buffer_pixels, int tight_bbox_buffer_pixels,
    double verify_expand_factor, int verify_max_iters, bool tight_bbox_refetch,
    int min_search_radius_pixels, int max_search_radius_pixels, bool mask_outside_basins,
    std::int64_t max_output_pixels, double max_download_megabytes, int max_tiles,
    int request_delay_milliseconds)
{
    lsdtt::gdal_init();
    const lsdtt::lsdtt_dem_source parsed_source = source_from_name(source);
    // As lsdtt-fetch-raster's bounds_mode: outlets.
    if (is_catalogue_source(parsed_source))
        throw std::invalid_argument(
            "source " + source + " cannot be used with fetch_dem_for_outlets in this "
            "version: fetch the outlet groups with cop30_aws, then fetch each "
            "group's area with fetch_dem(..., source=\"" + source + "\")");
    // Every option is checked here, before anything is fetched.
    const lsdtt::lsdtt_outlet_basin_verification_options verify_options = outlet_check_options(
        snapping_method, contributing_pixels_threshold, min_search_radius_pixels,
        max_search_radius_pixels, edge_buffer_pixels, nodata_buffer_pixels,
        tight_bbox_buffer_pixels);
    if (!(verify_expand_factor > 1.0))
        throw std::invalid_argument("verify_expand_factor must be > 1.0");
    if (verify_max_iters < 1) throw std::invalid_argument("verify_max_iters must be >= 1");
    lsdtt::lsdtt_outlet_refetch_options refetch_options;
    refetch_options.verify = true;
    refetch_options.max_iters = verify_max_iters;
    refetch_options.expand_factor = verify_expand_factor;
    refetch_options.tight_refetch = tight_bbox_refetch;

    lsdtt::lsdtt_outlet_bounds_discovery_options discovery_options;
    discovery_options.initial_radius_km = initial_radius_km;
    const auto discovery = lsdtt::discover_outlet_bounds(
        wgs84_outlet_points(outlets), discovery_options);
    if (!discovery.ok) throw std::runtime_error(discovery.message);

    lsdtt::lsdtt_dem_grouping_options grouping_options;
    grouping_options.auto_split_disconnected_basins = auto_split_disconnected_basins;
    grouping_options.split_cluster_gap_km = split_cluster_gap_km;
    grouping_options.max_final_dem_area_km2 = max_final_dem_area_km2;
    grouping_options.split_overlap_km = split_overlap_km;
    grouping_options.max_basins_per_dem = max_basins_per_dem;
    auto groups = lsdtt::group_outlet_bounds(discovery.records, grouping_options);
    if (groups.empty()) throw std::runtime_error("could not form any outlet DEM groups");

    lsdtt::lsdtt_fetch_options options;
    options.source = parsed_source;
    options.target_epsg = target_epsg;
    options.grid_spacing = grid_spacing ? *grid_spacing : lsdtt::default_dem_grid_spacing(parsed_source);
    options.resampling = resampling;
    options.no_data_value = nodata_value;
    options.cache_dir = cache_dir;
    set_fetch_limits(options, max_output_pixels, max_download_megabytes, max_tiles,
                     request_delay_milliseconds);
    if (parsed_source == lsdtt::lsdtt_dem_source::opentopography)
    {
        const lsdtt::lsdtt_secret_result secret = opentopography_secret();
        if (secret.found) options.api_key = secret.value;
    }

    std::vector<Raster> rasters;
    std::vector<lsdtt::lsdtt_outlet_basin_verification_result> verification;
    std::vector<Raster> basin_labels;
    std::vector<std::string> failures;   // one text per group that failed the check
    rasters.reserve(groups.size());
    verification.reserve(groups.size());
    basin_labels.reserve(groups.size());
    for (auto& group : groups)
    {
        // Which box to fetch next, and when to stop, is lsdtt-fetch-raster's
        // decision. refetch.box() is always the box of the last DEM.
        lsdtt::lsdtt_outlet_group_refetch refetch(
            {group.west, group.south, group.east, group.north}, refetch_options);
        std::optional<FetchedDem> dem;
        lsdtt::lsdtt_outlet_basin_verification_result check;
        lsdtt::lsdtt_outlet_refetch_action action = lsdtt::lsdtt_outlet_refetch_action::fail;
        int n_fetches = 0;
        do
        {
            options.west = refetch.box().west; options.south = refetch.box().south;
            options.east = refetch.box().east; options.north = refetch.box().north;
            dem.reset();   // one DEM of the group in memory at a time
            dem.emplace(fetch_with_options(options));
            ++n_fetches;
            check = lsdtt::verify_outlet_group_basins(
                dem->raster.native(), group, discovery.records, verify_options);
            action = refetch.next(check);
        } while (action != lsdtt::lsdtt_outlet_refetch_action::keep &&
                 action != lsdtt::lsdtt_outlet_refetch_action::fail);

        for (const std::string& w : dem->warnings) warn(w);
        group.west = refetch.box().west; group.south = refetch.box().south;
        group.east = refetch.box().east; group.north = refetch.box().north;
        group.area_km2 = lsdtt::approximate_bbox_area_km2(
            group.west, group.south, group.east, group.north);
        if (action == lsdtt::lsdtt_outlet_refetch_action::fail)
            failures.push_back(
                "group " + std::to_string(group.group_id) + " failed the basin check after " +
                std::to_string(n_fetches) + " fetch(es): " + check.message +
                ". Do not use its DEM for these basins.\n" +
                lsdtt::outlet_group_failure_advice(check, verify_options, refetch.box(),
                                                   options.grid_spacing,
                                                   lsdtt::lsdtt_outlet_advice_style::python));
        basin_labels.push_back(basin_label_raster(dem->raster, check));
        rasters.push_back(mask_outside_basins ? mask_to_selected_basins(dem->raster, check)
                                              : std::move(dem->raster));
        verification.push_back(std::move(check));
    }
    if (failures.size() == groups.size())
    {
        std::string text = "every outlet group failed the basin check\n";
        for (const std::string& failure : failures) text += failure;
        throw std::runtime_error(text);
    }
    for (const std::string& failure : failures) warn(failure);
    return OutletFetchResult(
        std::move(rasters), discovery, groups, std::move(verification), std::move(basin_labels));
}

// ---- fetch_dem_fitted_to_basins (lsdtt-fetch-raster outlet_box_choice: reported_area) ----
struct FittedDemResult
{
    std::vector<Raster> rasters;
    std::vector<lsdtt::lsdtt_dem_group> groups;                 // those with a DEM; box of that DEM
    std::vector<lsdtt::lsdtt_fitted_group_result> fits;         // one per group
    std::vector<lsdtt::lsdtt_sizing_outlet> outlets;
    std::vector<lsdtt::lsdtt_outlet_dem_size> sizes;            // one per outlet
    std::vector<int> group_of;                                  // one per outlet; 0 = no DEM
    std::vector<bool> has_box;                                  // one per outlet; its basin was located
};

nb::object fitted_outlet_table(const FittedDemResult& result)
{
    nb::object pandas = nb::module_::import_("pandas");
    nb::list ids, status, detail, group_ids, n_dems;
    std::map<std::string, nb::list> numbers;
    for (std::size_t i = 0; i < result.outlets.size(); ++i)
    {
        const auto& p = result.outlets[i];
        const auto& z = result.sizes[i];
        const bool has_dem = result.group_of[i] > 0;
        ids.append(i); status.append(z.status); detail.append(z.detail); n_dems.append(z.n_dems);
        if (has_dem) group_ids.append(result.group_of[i]);
        else         group_ids.append(nb::none());
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const auto box_edge = [&](double edge) { return result.has_box[i] ? edge : nan; };
        for (const auto& [name, value] : std::initializer_list<std::pair<const char*, double>>{
                 {"longitude", p.longitude}, {"latitude", p.latitude},
                 {"reported_area_km2", p.reported_area_km2}, {"dem_area_km2", z.basin.dem_area_km2},
                 {"area_ratio", z.basin.area_ratio}, {"snapped_longitude", z.basin.snapped_longitude},
                 {"snapped_latitude", z.basin.snapped_latitude},
                 {"snap_distance_m", z.basin.snap_distance_m},
                 {"located_grid_spacing_m", z.n_dems > 0 ? z.located_grid_spacing_m : nan},
                 {"west", box_edge(z.box.west)}, {"south", box_edge(z.box.south)},
                 {"east", box_edge(z.box.east)}, {"north", box_edge(z.box.north)}})
            numbers[name].append(value);
    }
    nb::dict columns;
    const auto add_numbers = [&](std::initializer_list<const char*> names)
    { for (const char* name : names) columns[name] = numbers[name]; };
    columns["outlet_id"] = std::move(ids);
    add_numbers({"longitude", "latitude", "reported_area_km2"});
    columns["status"] = std::move(status); columns["status_detail"] = std::move(detail);
    columns["group_id"] = pandas.attr("array")(group_ids, nb::arg("dtype") = "Int64");
    add_numbers({"dem_area_km2", "area_ratio", "snapped_longitude", "snapped_latitude",
                 "snap_distance_m"});
    columns["n_locate_dems"] = std::move(n_dems);
    add_numbers({"located_grid_spacing_m", "west", "south", "east", "north"});
    return pandas.attr("DataFrame")(columns);
}

nb::object fitted_group_table(const FittedDemResult& result)
{
    nb::dict columns;
    nb::list ids, west, south, east, north, area, outlet_ids, verified, messages;
    for (std::size_t g = 0; g < result.groups.size(); ++g)
    {
        const auto& group = result.groups[g];
        const int n_incomplete = result.fits[g].n_incomplete;
        nb::list members;
        for (const std::size_t i : group.record_indices) members.append(i);
        ids.append(group.group_id); west.append(group.west); south.append(group.south);
        east.append(group.east); north.append(group.north); area.append(group.area_km2);
        outlet_ids.append(std::move(members));
        verified.append(n_incomplete == 0);
        messages.append(n_incomplete == 0 ? std::string()
                                          : std::to_string(n_incomplete) + " incomplete basin(s)");
    }
    columns["group_id"] = std::move(ids); columns["west"] = std::move(west);
    columns["south"] = std::move(south); columns["east"] = std::move(east);
    columns["north"] = std::move(north); columns["area_km2"] = std::move(area);
    columns["outlet_ids"] = std::move(outlet_ids);
    columns["basins_verified"] = std::move(verified);
    columns["verification_message"] = std::move(messages);
    return nb::module_::import_("pandas").attr("DataFrame")(columns);
}

// The column in km^2, by position; NaN where blank or not > 0, as
// lsdtt-fetch-raster reads it.
std::vector<double> reported_areas_km2(nb::object outlets, const std::string& column)
{
    if (!nb::cast<bool>(outlets.attr("columns").attr("__contains__")(column)))
        throw std::invalid_argument(
            "outlets has no column '" + column + "' (reported_area_column); the columns are: " +
            nb::cast<std::string>(nb::str(", ").attr("join")(
                outlets.attr("columns").attr("astype")("str"))));
    nb::object values = nb::module_::import_("pandas").attr("to_numeric")(outlets.attr("__getitem__")(column));
    std::vector<double> areas;
    for (nb::handle value : values.attr("astype")("float64").attr("tolist")())
    {
        const double area = nb::cast<double>(value);
        areas.push_back(std::isfinite(area) && area > 0.0 ? area
                                                          : std::numeric_limits<double>::quiet_NaN());
    }
    return areas;
}

FittedDemResult fetch_dem_fitted_to_basins(
    nb::object outlets, const std::string& reported_area_column, const std::string& source,
    int target_epsg, std::optional<double> grid_spacing, const std::string& prefetch_source,
    std::string snapping_method, double snap_max_search_radius_metres, double area_mismatch_tolerance,
    double outlet_box_area_factor, double outlet_box_min_half_width_km, double initial_radius_km,
    double outlet_coarse_locate_min_area_km2, double outlet_coarse_locate_grid_spacing,
    double prefetch_expand_factor, int prefetch_max_iters, int prefetch_edge_buffer_pixels,
    double max_final_dem_area_km2, int max_basins_per_dem, int edge_buffer_pixels,
    double verify_expand_factor, int verify_max_iters, const std::string& cache_dir,
    const std::string& resampling, double nodata_value, std::int64_t max_output_pixels,
    double max_download_megabytes, int max_tiles, int request_delay_milliseconds)
{
    lsdtt::gdal_init();
    const lsdtt::lsdtt_dem_source parsed_source = source_from_name(source);
    const lsdtt::lsdtt_dem_source locate_source = source_from_name(prefetch_source);
    for (const auto& [name, id] : {std::pair{"source", parsed_source}, {"prefetch_source", locate_source}})
        if (is_catalogue_source(id))
            throw std::invalid_argument(
                std::string(name) + " " + lsdtt::dem_source_name(id) + " cannot be used with "
                "fetch_dem_fitted_to_basins in this version: fetch with cop30_aws, then fetch each "
                "group's area with fetch_dem");

    // Every option is checked here, before anything is fetched.
    std::transform(snapping_method.begin(), snapping_method.end(), snapping_method.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    const auto need = [](bool ok, const char* text) { if (!ok) throw std::invalid_argument(text); };
    need(snapping_method == "reported_area" || snapping_method == "expanding_square" ||
         snapping_method == "downstream" || snapping_method == "largest_area" || snapping_method == "none",
         "snapping_method must be reported_area, expanding_square, downstream, largest_area or none");
    need(std::isfinite(snap_max_search_radius_metres) && snap_max_search_radius_metres >= 0.0,
         "snap_max_search_radius_metres must be >= 0");
    need(std::isfinite(area_mismatch_tolerance) && area_mismatch_tolerance > 1.0,
         "area_mismatch_tolerance must be > 1");
    need(std::isfinite(initial_radius_km) && initial_radius_km > 0.0, "initial_radius_km must be > 0");
    need(edge_buffer_pixels >= 1, "edge_buffer_pixels must be >= 1");
    need(std::isfinite(verify_expand_factor) && verify_expand_factor > 1.0, "verify_expand_factor must be > 1");
    need(verify_max_iters >= 1, "verify_max_iters must be >= 1");
    need(std::isfinite(max_final_dem_area_km2) && max_final_dem_area_km2 > 0.0, "max_final_dem_area_km2 must be > 0");
    need(max_basins_per_dem >= 0, "max_basins_per_dem must be >= 0");

    lsdtt::lsdtt_fetch_options options;
    options.source = parsed_source;
    options.target_epsg = target_epsg;
    options.grid_spacing = grid_spacing ? *grid_spacing : lsdtt::default_dem_grid_spacing(parsed_source);
    options.resampling = resampling;
    options.no_data_value = nodata_value;
    options.cache_dir = cache_dir;
    set_fetch_limits(options, max_output_pixels, max_download_megabytes, max_tiles,
                     request_delay_milliseconds);

    lsdtt::lsdtt_outlet_dem_sizing_options sizing;
    sizing.area_factor = outlet_box_area_factor;
    sizing.min_half_width_km = outlet_box_min_half_width_km;
    sizing.no_area_half_width_km = initial_radius_km;
    sizing.coarse_min_area_km2 = outlet_coarse_locate_min_area_km2;
    sizing.coarse_grid_spacing_m = outlet_coarse_locate_grid_spacing;
    sizing.final_grid_spacing_m = std::max(90.0, options.grid_spacing);
    sizing.expand_factor = prefetch_expand_factor;
    sizing.max_passes = prefetch_max_iters;
    sizing.edge_buffer_pixels = prefetch_edge_buffer_pixels;
    sizing.snapping.snapping_method = snapping_method;
    sizing.snapping.snap_max_distance_m = snap_max_search_radius_metres;
    sizing.snapping.area_ratio_tolerance = area_mismatch_tolerance;
    lsdtt::check_outlet_dem_sizing_options(sizing);
    need(std::isfinite(options.grid_spacing) && options.grid_spacing > 0.0, "grid_spacing must be > 0");

    lsdtt::lsdtt_fitted_group_options group_options;
    group_options.max_fetches = verify_max_iters;
    group_options.expand_factor = verify_expand_factor;
    group_options.check = sizing;
    group_options.check.edge_buffer_pixels = edge_buffer_pixels;

    FittedDemResult result;
    const std::vector<lsdtt::lsdtt_outlet_point_wgs84> points = wgs84_outlet_points(outlets);
    const std::vector<double> areas = reported_areas_km2(outlets, reported_area_column);
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        lsdtt::lsdtt_sizing_outlet p;
        p.longitude = points[i].longitude;
        p.latitude = points[i].latitude;
        p.reported_area_km2 = areas[i];
        result.outlets.push_back(p);
    }

    lsdtt::lsdtt_fetch_options locate_options = options;
    locate_options.source = locate_source;
    locate_options.use_source_overviews = true;
    if (parsed_source == lsdtt::lsdtt_dem_source::opentopography ||
        locate_source == lsdtt::lsdtt_dem_source::opentopography)
    {
        const lsdtt::lsdtt_secret_result secret = opentopography_secret();
        if (secret.found) options.api_key = locate_options.api_key = secret.value;
    }

    // Fetches one box. The sizing takes any exception as "this DEM could not be
    // had" and goes on; a moved link is kept, to stop the run.
    std::string stale_link;
    const auto fetch_box = [&](lsdtt::lsdtt_fetch_options o, const lsdtt::lsdtt_lonlat_box& box, bool trim)
    {
        o.west = box.west; o.south = box.south; o.east = box.east; o.north = box.north;
        try { return fetch_with_options(o, trim); }
        catch (const stale_link_error& e) { stale_link = e.what(); throw; }
    };

    const std::size_t n = result.outlets.size();
    result.group_of.assign(n, 0);
    std::vector<lsdtt::lsdtt_outlet_bounds_record> boxes;
    for (std::size_t i = 0; i < n; ++i)
    {
        result.sizes.push_back(lsdtt::size_dem_for_outlet(
            result.outlets[i], sizing, [&](const lsdtt::lsdtt_sizing_dem_request& q)
            {
                lsdtt::lsdtt_fetch_options o = locate_options;
                o.grid_spacing = q.grid_spacing_m;
                return fetch_box(o, q.box, false).raster.native();
            }));
        if (!stale_link.empty()) throw std::runtime_error(stale_link);
        boxes.push_back(lsdtt::fitted_box_record(static_cast<int>(i), result.outlets[i], result.sizes[i]));
        result.has_box.push_back(result.sizes[i].usable());
    }

    lsdtt::lsdtt_dem_grouping_options grouping;
    grouping.max_final_dem_area_km2 = max_final_dem_area_km2;
    grouping.max_basins_per_dem = max_basins_per_dem;
    for (lsdtt::lsdtt_dem_group& group : lsdtt::group_basin_boxes(boxes, grouping))
    {
        std::optional<FetchedDem> dem;
        const lsdtt::lsdtt_fitted_group_result fit = lsdtt::fetch_fitted_group_dem(
            group, result.outlets, result.sizes, group_options,
            {[&](const lsdtt::lsdtt_lonlat_box& box, int)
             {
                 dem.reset();   // one DEM of the group in memory at a time
                 dem.emplace(fetch_box(options, box, true));
             },
             [&] { return dem->raster.native(); }, {}});
        if (!stale_link.empty()) throw std::runtime_error(stale_link);
        if (!fit.ok()) continue;   // its outlets are fetch_failed
        for (const std::string& w : dem->warnings) warn(w);
        group.west = fit.box.west; group.south = fit.box.south;
        group.east = fit.box.east; group.north = fit.box.north;
        group.area_km2 = lsdtt::approximate_bbox_area_km2(group.west, group.south, group.east, group.north);
        for (const std::size_t i : group.record_indices) result.group_of[i] = group.group_id;
        result.rasters.push_back(std::move(dem->raster));
        result.groups.push_back(std::move(group));
        result.fits.push_back(fit);
    }

    // One text per status that is not complete: the outlets, why, what to change.
    std::map<std::string, std::string> texts;
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto& z = result.sizes[i];
        if (lsdtt::outlet_dem_size_advice(z.status, lsdtt::lsdtt_outlet_advice_style::python).empty()) continue;
        std::string& text = texts[z.status];
        text += "\n  outlet " + std::to_string(i) + (z.detail.empty() ? "" : ": " + z.detail);
        if (z.status == "fetch_failed" && result.has_box[i])
        {
            char box[160];
            std::snprintf(box, sizeof box, " (the box fitted to its basin: west=%.6f, south=%.6f, "
                          "east=%.6f, north=%.6f)", z.box.west, z.box.south, z.box.east, z.box.north);
            text += box;
        }
    }
    std::string all;
    for (auto& [status, text] : texts)
    {
        text = "outlets that are " + status + ":" + text + "\n  To fix this: " +
               lsdtt::outlet_dem_size_advice(status, lsdtt::lsdtt_outlet_advice_style::python) + ".";
        all += "\n" + text;
    }
    if (result.rasters.empty()) throw std::runtime_error("no DEM was fetched for any outlet" + all);
    for (const auto& [status, text] : texts) warn(text);
    return result;
}

nb::list opentopography_datasets()
{
    nb::list result;
    for (const auto& dataset : lsdtt::ot_dataset_catalogue())
    {
        nb::dict item;
        item["demtype"] = dataset.demtype;
        item["name"] = dataset.name;
        item["resolution"] = dataset.resolution;
        item["coverage"] = dataset.coverage;
        item["description"] = dataset.description;
        item["citation"] = dataset.citation;
        item["max_area_km2"] = dataset.max_area_km2;
        result.append(std::move(item));
    }
    return result;
}

nb::list dem_sources()
{
    nb::list result;
    for (const auto& info : lsdtt::dem_source_catalogue())
    {
        nb::dict item;
        item["dem_source"] = info.name;
        item["title"] = info.title;
        item["provider"] = info.provider;
        item["description"] = info.description;
        item["coverage"] = info.coverage_text;
        item["native_resolutions_metres"] = info.native_resolutions_metres;
        item["default_resolution_metres"] = info.default_resolution_metres;
        item["surface_models"] = info.surface_models;
        item["default_surface_model"] = info.default_surface_model;
        item["vertical_datum"] = info.vertical_datum;
        nb::list collections;
        for (const auto& c : info.grid_collections) collections.append(c.label);
        item["collections"] = std::move(collections);
        item["attribution"] = info.licence_attribution;
        item["accessed"] = info.accessed;
        item["requires_lerc"] = info.requires_lerc;
        result.append(std::move(item));
    }
    return result;
}

} // namespace

void bind_raster_fetch(nb::module_& module)
{
    nb::class_<OutletFetchResult>(module, "OutletFetchResult", R"doc(
In-memory DEM groups fetched around outlet points.

``rasters``, ``basin_labels`` and ``groups`` share order: raster ``i`` is the
DEM for group ``groups.iloc[i]``. ``outlets`` records the initial WGS84
envelopes used to build those groups. ``basin_labels`` and ``snapped_outlets``
describe the verified watersheds and their snapped channel locations.

A group that failed the basin check keeps its place. Its DEM is the last one
fetched, not masked; do not use it for the basins. Its label raster is all
nodata, it has no rows in ``snapped_outlets``, and its row of ``groups`` has
``basins_verified`` False and the reason in ``verification_message``:
``result.groups[~result.groups.basins_verified]`` lists such groups.
)doc")
        .def_prop_ro("rasters", [](const OutletFetchResult& result) {
            nb::list rasters;
            for (const Raster& raster : result.rasters()) rasters.append(raster);
            return rasters;
        })
        .def_prop_ro("basin_labels", [](const OutletFetchResult& result) {
            nb::list labels;
            for (const Raster& raster : result.basin_labels()) labels.append(raster);
            return labels;
        })
        .def_prop_ro("outlets", &outlet_table, nb::sig("def outlets(self) -> pandas.DataFrame"),
            "Initial outlet envelopes: outlet_id, longitude, latitude, status, iterations, west, south, east, north, message.")
        .def_prop_ro("snapped_outlets", &snapped_outlet_table, nb::sig("def snapped_outlets(self) -> pandas.DataFrame"),
            "Snapped outlets: group_id, outlet_id, row, col, x, y (pixel centre in the group raster's CRS). None for a group that failed the basin check.")
        .def_prop_ro("groups", &group_table, nb::sig("def groups(self) -> pandas.DataFrame"),
            "One row per DEM: group_id, west, south, east, north (WGS84 box of the DEM returned), area_km2, outlet_ids, basins_verified (False for a group that failed the basin check), verification_message.");

    nb::class_<FittedDemResult>(module, "FittedDemResult", R"doc(
DEMs fitted to the basins of outlet points.

Returned by ``fetch_dem_fitted_to_basins()``; not constructible directly.
``rasters`` and ``groups`` share order: raster ``i`` is the DEM of
``groups.iloc[i]``. A group whose DEM could not be fetched is in neither; its
outlets have the status ``fetch_failed`` in ``outlets``, which has a row for
every outlet.
)doc")
        .def_prop_ro("rasters", [](const FittedDemResult& result) {
            nb::list rasters;
            for (const Raster& raster : result.rasters) rasters.append(raster);
            return rasters;
        }, nb::sig("def rasters(self) -> list"), "The DEMs (list of Raster), one per row of ``groups``.")
        .def_prop_ro("outlets", &fitted_outlet_table, nb::sig("def outlets(self) -> pandas.DataFrame"), R"doc(
One row per outlet, with the columns of ``<write_fname>_outlet_dem_sizes.csv``
of ``lsdtt-fetch-raster``: outlet_id (its position in the input), longitude,
latitude, reported_area_km2, status, status_detail, group_id (missing without a
DEM), dem_area_km2, area_ratio (DEM over reported), snapped_longitude,
snapped_latitude, snap_distance_m, n_locate_dems, located_grid_spacing_m, and
west, south, east, north (the WGS84 box fitted to its basin, also where the DEM
of that box could not be fetched).

status is ``complete``, ``area_mismatch`` (complete, but its area is outside
``area_mismatch_tolerance``), ``incomplete`` (runs off the DEM),
``not_snapped``, ``fetch_failed`` or ``invalid_coordinate``.
)doc")
        .def_prop_ro("groups", &fitted_group_table, nb::sig("def groups(self) -> pandas.DataFrame"),
            "One row per DEM: group_id, west, south, east, north (WGS84 box of the DEM), area_km2, outlet_ids, basins_verified (False if a basin runs off the DEM), verification_message.");

    nb::class_<lsdtt::lsdtt_bounds_from_vector_result>(module, "VectorBounds", R"doc(
WGS84 bounds derived from a vector layer.

The input may contain polygons, or exactly two points defining opposite box
corners. Geometry is transformed to WGS84 before its bounds are calculated.
)doc")
        .def_ro("ok", &lsdtt::lsdtt_bounds_from_vector_result::ok)
        .def_ro("west", &lsdtt::lsdtt_bounds_from_vector_result::west)
        .def_ro("south", &lsdtt::lsdtt_bounds_from_vector_result::south)
        .def_ro("east", &lsdtt::lsdtt_bounds_from_vector_result::east)
        .def_ro("north", &lsdtt::lsdtt_bounds_from_vector_result::north)
        .def_ro("layer_name", &lsdtt::lsdtt_bounds_from_vector_result::layer_name)
        .def_ro("geometry_kind", &lsdtt::lsdtt_bounds_from_vector_result::geometry_kind)
        .def_ro("n_features", &lsdtt::lsdtt_bounds_from_vector_result::n_features)
        .def_ro("source_crs", &lsdtt::lsdtt_bounds_from_vector_result::source_crs)
        .def_ro("warning", &lsdtt::lsdtt_bounds_from_vector_result::warning)
        .def_ro("message", &lsdtt::lsdtt_bounds_from_vector_result::message)
        .def_prop_ro("bbox", [](const lsdtt::lsdtt_bounds_from_vector_result& result) {
            return nb::make_tuple(result.west, result.south, result.east, result.north);
        });

    constexpr double no_edge = std::numeric_limits<double>::quiet_NaN();
    module.def("fetch_dem", &fetch_dem,
        nb::arg("west") = no_edge, nb::arg("south") = no_edge,
        nb::arg("east") = no_edge, nb::arg("north") = no_edge,
        nb::arg("source") = "cop30_aws",
        nb::arg("target_epsg") = 0, nb::arg("grid_spacing") = nb::none(),
        nb::arg("resampling") = "cubic", nb::arg("nodata_value") = -9999.0,
        nb::arg("size_pixels") = 0, nb::arg("cache_dir") = "",
        nb::arg("ot_dem_type") = "COP30", nb::arg("pc_collection") = "cop-dem-glo-30",
        nb::arg("pc_asset") = "data", nb::arg("http_timeout_seconds") = 60,
        nb::arg("http_connect_timeout_seconds") = 15, nb::arg("http_max_retry") = 3,
        nb::arg("frame") = nb::none(), nb::arg("fetch_from_linear_feature") = false,
        nb::arg("fetch_feature_fname") = "", nb::arg("fetch_feature_layer") = "",
        nb::arg("linear_feature_fetch_width") = 0.0,
        nb::arg("linear_feature_fetch_end_buffer") = -1.0,
        nb::arg("rotate_after_fetch") = true,
        nb::arg("source_resolution_metres") = 0.0,
        nb::arg("surface_model_choice") = "source_default",
        nb::arg("source_collection_choice") = "latest",
        nb::arg("max_output_pixels") = 250000000,
        nb::arg("max_download_megabytes") = 2048.0,
        nb::arg("max_tiles") = 256, nb::arg("request_delay_milliseconds") = 200,
        nb::arg("run_fetched_nodata_fill") = false,
        nb::arg("nodata_fill_secondary_source") = "cop30_aws",
        nb::arg("nodata_fill_method_choice") = "delta_surface",
        nb::arg("nodata_fill_scope_choice") = "all",
        nb::arg("nodata_fill_sea_tolerance_metres") = 0.5,
        nb::arg("nodata_fill_min_elevation") = -9999.0,
        nb::arg("sea_mask_fname") = "", nb::arg("sea_mask_layer") = "",
        nb::arg("sea_mask_side_choice") = "auto",
        nb::arg("sea_mask_max_distance_metres") = 500.0,
        nb::arg("nodata_fill_allow_datum_mismatch") = false,
        nb::arg("nodata_fill_max_iter") = 10000,
        R"doc(
Fetch a DEM for a WGS84 bounding box as an in-memory projected raster.

The source tiles are downloaded, mosaicked and warped to a projected grid
(UTM by default), with the same code and the same parameter names as
``lsdtt-fetch-raster``. The Copernicus DEM (the default ``cop30_aws``
source) stores the sea as exactly 0 m, not as nodata, so mask it before
flow routing: ``dem = mask_to_nodata(dem, 0.0)``. Cells outside the source
footprint are nodata.

Besides the global 30 m sources there is ``cop90_aws``, the keyless 90 m
Copernicus GLO-90, for large areas. There are also keyless national and polar
high-resolution DEMs (``us_3dep``, ``arctic_arcticdem``,
``antarctic_rema``, ``no_dtm``, ``nl_ahn``, ``es_mdt``, ``pl_nmt``,
``ca_hrdem``, ``ch_swissalti3d``, ``nz_lidar``, ``gb_eng_lidar`` (England,
1 or 2 m), ``gb_sct_lidar``, ``jp_gsi``) and Google's near-global 15 m GEM-15 (``gem15``, a terrain
model by default; its water bodies and salt pans are nodata, which
``run_fetched_nodata_fill`` fills); ``dem_sources()`` lists each one's resolutions, surface models
(DSM or DTM), vertical datum, coverage and attribution. Warnings from the
fetch (partial coverage, overviews read, a LERC-compressed source this GDAL
cannot read, older Scottish collections covering the area) are issued as
``UserWarning``.

Only a tile that the server says does not exist (HTTP 404) counts as an area
without data, as Copernicus tiles over open ocean do. Any other error on a
tile raises ``RuntimeError`` and nothing is returned, as does a file that the
source's catalogue lists but that is gone, and an area with no tile at all. A
Copernicus box (``cop30_aws``, ``cop90_aws`` or ``planetary_computer``) that
crosses 50, 60, 70, 80 or 85 degrees latitude, where the tiles' longitude
spacing changes, is read on each native grid and resampled once.

Or, with ``frame`` (a ``RotationFrame``) or ``fetch_from_linear_feature``,
fetch a strip along a fault, river or range warped straight from the source
tiles into an oblique frame (one resampling pass), with the feature along
+x. The return type is always ``Raster``; keep the ``RotationFrame`` to
rotate products back with ``rotate_back``.

Parameters
----------
west, south, east, north : float, optional
    WGS84 bounds in decimal degrees (longitude west/east, latitude
    south/north). Antimeridian-crossing requests are not supported:
    ``west`` must be less than ``east``. ``VectorBounds.bbox`` from
    ``bounds_from_vector`` can be unpacked here: ``fetch_dem(*b.bbox)``.
    Required unless ``frame`` or ``fetch_from_linear_feature`` gives the
    area; refused with them.
source : str, optional
    ``cop30_aws`` (default) is a keyless global 30 m Copernicus DEM, and
    ``cop90_aws`` its 90 m version, which reads far less data for a large area.
    OpenTopography reads its key only from the ``OT_API_KEY`` or
    ``OT_API_KEY_FILE`` environment variables (never pass a key as an
    argument). ``planetary_computer`` is keyless. The national and polar
    sources, for example ``gb_eng_lidar`` (England, 1 or 2 m), are listed by
    ``dem_sources()``.
target_epsg : int, optional
    Output EPSG code. Zero selects the UTM zone of the bounding-box centre.
grid_spacing : float or None, optional
    Output cell size in target CRS units (m for UTM). None (default) uses
    the frame's cell size with ``frame``, the source's native resolution
    (``source_resolution_metres`` if set) for ``cop90_aws`` (90) and for a
    national or polar source (that of the ``source_collection_choice`` named),
    and 30 otherwise. Output cells are always square.
resampling : str, optional
    GDAL warp resampling method (``"cubic"`` default, ``"bilinear"``,
    ``"near"``, ...).
nodata_value : float, optional
    Nodata value of the output (default -9999).
size_pixels : int, optional
    If > 0, crop an exact ``size_pixels`` x ``size_pixels`` square from the
    centre of the warped grid; 0 keeps the full extent.
cache_dir : str, optional
    Persistent cache directory. This is the only optional disk output; the
    returned raster itself is kept in memory. Empty means no caching.
ot_dem_type : str, optional
    OpenTopography dataset, for example ``"COP30"``, ``"SRTMGL1"``,
    ``"NASADEM"`` (see ``opentopography_datasets()``); other sources ignore it.
pc_collection, pc_asset : str, optional
    Planetary Computer STAC collection and asset key (defaults
    ``"cop-dem-glo-30"`` and ``"data"``); other sources ignore them.
http_timeout_seconds : int, optional
    Total time limit per HTTP request in seconds.
http_connect_timeout_seconds : int, optional
    Connection time limit per HTTP request in seconds.
http_max_retry : int, optional
    Number of retries of a failed HTTP request.
frame : RotationFrame or None, optional
    Fetch the frame's rectangle, warped into the frame. ``grid_spacing``,
    if given, must equal ``frame.cell_size``; ``target_epsg`` and ``size_pixels``
    are refused (the frame carries its rotate-back target).
fetch_from_linear_feature : bool, optional
    Build the frame from ``fetch_feature_fname`` here, as lsdtt-fetch-raster
    does; the same as ``frame=RotationFrame.from_feature(fetch_feature_fname,
    linear_feature_fetch_width, linear_feature_fetch_end_buffer,
    grid_spacing, fetch_feature_layer)``, which is the frame to keep for
    ``rotate_back``.
fetch_feature_fname : str, optional
    Line, two-point or polygon file (any OGR format and CRS).
fetch_feature_layer : str, optional
    Layer of the feature file; empty reads the first.
linear_feature_fetch_width : float, optional
    Full strip width in metres; required for a line or two points.
linear_feature_fetch_end_buffer : float, optional
    Length beyond each axis end in metres (all sides for a polygon);
    negative means 10 cells.
rotate_after_fetch : bool, optional
    With ``fetch_from_linear_feature``: True (default) returns the strip in
    the oblique frame; False returns the frame's WGS84 envelope in UTM, as a
    plain fetch.
source_resolution_metres : float, optional
    Native resolution (m) to fetch from a source that offers several (for
    example 1, 2 or 10 for ``arctic_arcticdem``); 0 (default) uses the
    source's default. Refused for a source that does not offer it.
surface_model_choice : {"source_default", "dtm", "dsm"}, optional
    Terrain (DTM) or surface (DSM) model. ``source_default`` takes the DTM
    where the source has one. Asking for a model the source lacks raises
    ``RuntimeError``; the Copernicus sources are DSMs only.
source_collection_choice : str, optional
    ``gb_sct_lidar`` only: ``latest`` (default) uses the newest collection
    with tiles in the area (a warning names older ones that also cover it);
    a collection label (``phase-1`` ... ``phase-6``,
    ``national-lidar-programme``) uses that one. Collections are never mixed.
    Each has its own cell size: 1 m for ``phase-1`` and ``phase-2``, 0.5 m for
    the others. The default ``grid_spacing`` is that of the collection named,
    and 0.5 for ``latest``. A warning says when it is finer than the survey.
max_output_pixels : int, optional
    Largest output grid (cells) allowed, checked before any download; for
    the WCS sources the native cells requested are counted too.
max_download_megabytes : float, optional
    Largest download allowed (MB): an estimate checked before the fetch,
    and a running count that stops the transfer where lsdtt3 does the HTTP.
max_tiles : int, optional
    Largest number of tiles, source files or service requests allowed
    (default 256). It also limits ``planetary_computer``, whose search is
    followed to its last page: more items than this raise ``RuntimeError``.
    ``cop30_aws``, ``cop90_aws`` and ``opentopography`` do not use it.
request_delay_milliseconds : int, optional
    Pause between requests to tile services (ms).
run_fetched_nodata_fill : bool, optional
    Fill the fetched DEM's nodata voids (GEM-15's water bodies and salt
    pans, lidar gaps) from a second DEM fetched over the same area, as
    lsdtt-fetch-raster does, with the same routine. Default False. The sea is
    never filled, and no valid cell is removed for its elevation. A secondary
    that cannot be fetched raises ``RuntimeError``.
nodata_fill_secondary_source : str, optional
    The ``source`` the voids are filled from (default ``cop30_aws``,
    Copernicus GLO-30: keyless, global, EGM2008 like GEM-15).
nodata_fill_method_choice : str, optional
    ``delta_surface`` (default: the secondary's shape, offset to meet the DEM
    at each void's rim; see :func:`fill_raster_voids`), ``secondary_direct``,
    ``laplacian``, ``iterative_weighted_average`` or ``flat_minimum``.
nodata_fill_scope_choice : {"all", "interior"}, optional
    ``all`` (default) fills voids touching the DEM edge too (a river leaving
    the area); ``interior`` only voids not joined to the edge.
nodata_fill_sea_tolerance_metres : float, optional
    The about-0 m sea rule (default 0.5): void cells joined to the edge where
    the secondary is nodata or within this of 0 m are sea. Used when neither
    ``sea_mask_fname`` nor ``nodata_fill_min_elevation`` is given; a
    ``UserWarning`` says when it found sea.
nodata_fill_min_elevation : float, optional
    When not -9999 (the default, off): void cells joined to the edge where
    the secondary is nodata or below this (m) are sea, in place of the
    about-0 m rule.
sea_mask_fname, sea_mask_layer, sea_mask_side_choice, sea_mask_max_distance_metres : optional
    A coastline or sea polygon file (any OGR format and CRS): void cells on
    its sea side are sea and every other void is filled, whatever its
    elevation. Valid cells of the DEM are not changed. As
    lsdtt-fetch-raster.
nodata_fill_allow_datum_mismatch : bool, optional
    Fill even when the two sources' vertical datums differ (default False:
    refused).
nodata_fill_max_iter : int, optional
    Iteration cap of the fill's solves (default 10000).

When a fetch fails, the source's link is checked as in lsdtt-fetch-raster: a
link that fails while other hosts answer raises ``RuntimeError`` with "the
download link for this data product does not appear to be working, please
check with the provider" and what was being downloaded. See
:func:`run_source_link_check`.

Returns
-------
Raster
    A projected raster of elevation (m): UTM (or ``target_epsg``), or the
    oblique frame.

Raises
------
RuntimeError
    Network, GDAL and invalid-request failures: an area outside the source's
    coverage or over a size limit, or a tile that could not be read for any
    reason but HTTP 404.
ValueError
    An unknown source, or an inconsistent combination of arguments.
)doc");

    module.def("run_source_link_check", &run_source_link_check,
        nb::arg("tool") = "fetch_raster", nb::arg("dem_source") = "", R"doc(
Check that each download link a fetch tool uses still works.

The ``run_source_link_check`` of the fetch CLIs, through the same probes: one
small keyless request per link (and, when it fails, a few well-known
reference hosts). Downloads no data and needs no area.

Parameters
----------
tool : str, default="fetch_raster"
    ``fetch_raster`` (every DEM source, or only ``dem_source``),
    ``fetch_lithology`` (the Macrostrat tiles and API),
    ``fetch_erosion_rates`` (the OCTOPUS WFS) or ``fetch_river_lines`` (the OS
    Downloads API for Open Rivers).
dem_source : str, default=""
    ``fetch_raster`` only: check this source alone.

Returns
-------
list of dict
    One dict per link: ``source``, ``url`` (query masked), ``outcome``
    (``fine``; ``stale``: the link fails while other hosts answer, so the
    provider has moved or removed the data; ``offline``: no host answered;
    ``not_judged``: HTTP 401, 403, 407 or 429), ``http_status``,
    ``milliseconds``, ``reason`` and ``reference_host_answered``.
    ``pandas.DataFrame(rows)`` makes a table. An unknown ``tool`` or
    ``dem_source`` raises ``ValueError``.
)doc");

    module.def("fetch_dem_for_outlets", &fetch_dem_for_outlets,
        nb::arg("outlets"), nb::arg("source") = "cop30_aws",
        nb::arg("target_epsg") = 0, nb::arg("grid_spacing") = nb::none(),
        nb::arg("initial_radius_km") = 100.0,
        nb::arg("auto_split_disconnected_basins") = true,
        nb::arg("split_cluster_gap_km") = 25.0,
        nb::arg("max_final_dem_area_km2") = 2500.0,
        nb::arg("split_overlap_km") = 2.0, nb::arg("max_basins_per_dem") = 0,
        nb::arg("cache_dir") = "", nb::arg("resampling") = "cubic",
        nb::arg("nodata_value") = -9999.0,
        nb::arg("snapping_method") = "downstream",
        nb::arg("contributing_pixels_threshold") = 1000,
        nb::arg("edge_buffer_pixels") = 3,
        nb::arg("nodata_buffer_pixels") = 1,
        nb::arg("tight_bbox_buffer_pixels") = 3,
        nb::arg("verify_expand_factor") = 1.25,
        nb::arg("verify_max_iters") = 3,
        nb::arg("tight_bbox_refetch") = true,
        nb::arg("min_search_radius_pixels") = 0,
        nb::arg("max_search_radius_pixels") = 25,
        nb::arg("mask_outside_basins") = false,
        nb::arg("max_output_pixels") = 250000000,
        nb::arg("max_download_megabytes") = 2048.0,
        nb::arg("max_tiles") = 256, nb::arg("request_delay_milliseconds") = 200,
        R"doc(
Fetch one or more in-memory DEMs around WGS84 outlet points.

Each outlet gets one box reaching ``initial_radius_km`` from it. Nearby outlets
are grouped, large groups are split, and one DEM is fetched per group. The
input GeoDataFrame is reprojected to WGS84 internally.

The basins of each group are then delineated on its DEM (D8). If one comes too
close to the edge or to nodata, or an outlet finds no channel, the box is
widened by ``verify_expand_factor`` and fetched again, up to
``verify_max_iters`` fetches: nothing else widens it, so choose
``initial_radius_km`` to hold the largest basin. A group that passes is
fetched once more on the tight box of its basins (``tight_bbox_refetch``).

A group that still fails is reported by a ``UserWarning`` that names the
outlets, the reason and the arguments to change, and the other groups go on.
Its DEM stays in ``rasters``, so that the order matches ``groups``, but do not
use it for these basins: see ``OutletFetchResult``.

Parameters
----------
outlets : geopandas.GeoDataFrame
    Point geometries defining outlet locations, in any declared CRS.
source : {"cop30_aws", "cop90_aws", "opentopography", "planetary_computer"}, optional
    DEM source, as in ``fetch_dem``. The national and polar sources are
    refused here, as in ``lsdtt-fetch-raster`` outlets mode: find the groups
    with ``cop30_aws``, then ``fetch_dem`` each group's area.
target_epsg : int, optional
    Output EPSG code; 0 selects UTM from each group's centre.
grid_spacing : float or None, optional
    Output cell size in target CRS units (m for UTM). None (default) uses 90
    for ``cop90_aws`` and 30 for the other sources, as ``fetch_dem`` does.
initial_radius_km : float, optional
    Half-width (km) of the box around each outlet before grouping.
auto_split_disconnected_basins : bool, optional
    Split groups whose outlets form separate clusters.
split_cluster_gap_km : float, optional
    Gap (km) between outlet clusters above which a group is split.
max_final_dem_area_km2 : float, optional
    Largest allowed grouped initial extent (km^2) before splitting it.
split_overlap_km : float, optional
    Overlap (km) between split extents.
max_basins_per_dem : int, optional
    Largest number of outlets per DEM; 0 means no limit.
cache_dir : str, optional
    Persistent download cache directory; empty means none.
resampling : str, optional
    GDAL warp resampling method.
nodata_value : float, optional
    Nodata value of the output DEMs.
snapping_method : {"none", "expanding_square", "downstream", "largest_area"}, optional
    Outlet snapping used before each basin delineation; the same rules as
    ``FlowInfo.snap_points`` and the CLI ``basin_outlet_snapping_method``.
contributing_pixels_threshold : int, optional
    Channel threshold (contributing pixels) that outlets are snapped to.
edge_buffer_pixels, nodata_buffer_pixels : int, optional
    Required basin clearance (pixels) from the DEM edge and invalid cells.
tight_bbox_buffer_pixels : int, optional
    Margin (pixels) added around the verified basins for the tight refetch.
verify_expand_factor : float, optional
    Factor (> 1) by which the box grows about its centre after a failed check.
verify_max_iters : int, optional
    Largest number of fetches per group for the check; the tight refetch is
    one more.
tight_bbox_refetch : bool, optional
    Refetch a smaller final DEM around the verified basin footprint. If that
    DEM fails the check, its box is widened while fetches remain, and then the
    box that passed is fetched again.
min_search_radius_pixels : int, optional
    Smallest expanding-square snap radius (pixels).
max_search_radius_pixels : int, optional
    Largest expanding-square snap radius when ``snapping_method`` is
    ``"expanding_square"``, and the half-width of the square searched for
    ``"largest_area"``.
mask_outside_basins : bool, optional
    Set cells outside the selected basin union to nodata in returned DEMs. The
    DEM of a group that failed the check is not masked.
max_output_pixels, max_download_megabytes, max_tiles, request_delay_milliseconds
    Size limits and request pacing for each group's fetch, as in
    ``fetch_dem``.

Returns
-------
OutletFetchResult
    Grouped raster collection and copied outlet/group diagnostic tables.
    ``groups.basins_verified`` is False for a group that failed the check.

Raises
------
RuntimeError
    Every group failed the basin check (the message says what to change), or
    a fetch failed or is over a size limit, for any group.
ValueError
    An unknown source or a national or polar one, or an invalid option. These
    are checked before anything is fetched.
)doc");

    module.def("fetch_dem_fitted_to_basins", &fetch_dem_fitted_to_basins,
        nb::arg("outlets"), nb::arg("reported_area_column") = "reported_area_km2",
        nb::arg("source") = "cop30_aws", nb::arg("target_epsg") = 0,
        nb::arg("grid_spacing") = nb::none(), nb::arg("prefetch_source") = "cop90_aws",
        nb::arg("snapping_method") = "reported_area",
        nb::arg("snap_max_search_radius_metres") = 300.0,
        nb::arg("area_mismatch_tolerance") = 1.25,
        nb::arg("outlet_box_area_factor") = 1.5,
        nb::arg("outlet_box_min_half_width_km") = 10.0,
        nb::arg("initial_radius_km") = 100.0,
        nb::arg("outlet_coarse_locate_min_area_km2") = 200.0,
        nb::arg("outlet_coarse_locate_grid_spacing") = 450.0,
        nb::arg("prefetch_expand_factor") = 1.8, nb::arg("prefetch_max_iters") = 6,
        nb::arg("prefetch_edge_buffer_pixels") = 3,
        nb::arg("max_final_dem_area_km2") = 2500.0, nb::arg("max_basins_per_dem") = 0,
        nb::arg("edge_buffer_pixels") = 3,
        nb::arg("verify_expand_factor") = 1.25, nb::arg("verify_max_iters") = 3,
        nb::arg("cache_dir") = "", nb::arg("resampling") = "cubic",
        nb::arg("nodata_value") = -9999.0,
        nb::arg("max_output_pixels") = 250000000,
        nb::arg("max_download_megabytes") = 2048.0,
        nb::arg("max_tiles") = 256, nb::arg("request_delay_milliseconds") = 200,
        R"doc(
Fetch DEMs that fit the basins of outlets with a known drainage area.

The ``outlet_box_choice: reported_area`` mode of ``lsdtt-fetch-raster``, through
the same C++ routines. The reported area of an outlet sets a first box. The
basin is delineated on a coarse DEM of it, each side the basin reaches is moved
out and that DEM fetched again, and the box is then cropped to the basin. Basins
share a DEM where that costs no extra area. Each basin is checked once more on
its final DEM, which is widened if the basin reaches a side.

Use ``fetch_dem_for_outlets`` when no drainage areas are known.

Outlets without a complete basin are reported by one ``UserWarning`` per kind
of problem, naming the outlets and the arguments to change; the others go on.

Parameters
----------
outlets : geopandas.GeoDataFrame
    Point geometries of the outlets, in any declared CRS.
reported_area_column : str, optional
    Column with each outlet's drainage area (km^2). A missing value, or one
    that is not > 0, means unknown.
source : {"cop30_aws", "cop90_aws", "opentopography", "planetary_computer"}, optional
    Source of the final DEMs. National and polar sources are refused, as in
    ``fetch_dem_for_outlets``.
target_epsg : int, optional
    Output EPSG code; 0 selects UTM from the centre of each DEM.
grid_spacing : float or None, optional
    Cell size of the final DEMs in target CRS units (m for UTM). None uses 90
    for ``cop90_aws`` and 30 for the other sources.
prefetch_source : str, optional
    Source of the DEMs that locate the basins; the same choices as ``source``.
snapping_method : {"reported_area", "expanding_square", "downstream", "largest_area", "none"}, optional
    How an outlet is moved to a channel (``sample_basin_snapping_method``).
    ``"reported_area"`` takes the nearest channel cell whose drainage area
    matches the reported one.
snap_max_search_radius_metres : float, optional
    Largest snap distance (``sample_basin_snap_max_search_radius_metres``).
area_mismatch_tolerance : float, optional
    Largest ratio (> 1), either way, of the basin's area to the reported one
    (``sample_basin_area_mismatch_tolerance``).
outlet_box_area_factor : float, optional
    Half-width of the first box as a multiple of the square root of the
    reported area.
outlet_box_min_half_width_km : float, optional
    Smallest half-width (km) of the first box.
initial_radius_km : float, optional
    Half-width (km) of the first box of an outlet with no reported area
    (``prefetch_initial_radius_km``).
outlet_coarse_locate_min_area_km2 : float, optional
    Basins with a larger reported area are located on a coarser grid first; 0
    never does so.
outlet_coarse_locate_grid_spacing : float, optional
    Cell size (m) of that coarser grid. The other basins are located on 90 m,
    or on ``grid_spacing`` if that is larger.
prefetch_expand_factor : float, optional
    Factor (> 1) by which a side the basin reaches moves away from the outlet
    while the basin is located.
prefetch_max_iters : int, optional
    Largest number of DEMs per outlet and grid to locate its basin.
prefetch_edge_buffer_pixels : int, optional
    A basin this close (pixels) to a side reaches it, while it is located.
max_final_dem_area_km2 : float, optional
    Largest DEM (km^2) that basins are put together on. A single larger basin
    still gets its DEM.
max_basins_per_dem : int, optional
    Largest number of outlets per DEM; 0 means no limit.
edge_buffer_pixels : int, optional
    As ``prefetch_edge_buffer_pixels``, on the final DEM
    (``final_basin_edge_buffer_pixels``).
verify_expand_factor, verify_max_iters : float, int, optional
    As ``prefetch_expand_factor`` and ``prefetch_max_iters``, for the final DEM
    of each group (``final_verify_expand_factor``, ``final_verify_max_iters``).
cache_dir : str, optional
    Persistent download cache directory; empty means none.
resampling : str, optional
    GDAL warp resampling method.
nodata_value : float, optional
    Nodata value of the output DEMs.
max_output_pixels, max_download_megabytes, max_tiles, request_delay_milliseconds
    Size limits and request pacing of each fetch, as in ``fetch_dem``.

Returns
-------
FittedDemResult
    The DEMs (``rasters``), one row per DEM (``groups``) and one row per outlet
    (``outlets``).

Raises
------
RuntimeError
    No DEM was fetched for any outlet (the message gives the reasons), or a
    download link has moved.
ValueError
    An unknown or a national or polar source, a missing column, or an invalid
    option. These are checked before anything is fetched.
)doc");

    module.def("bounds_from_vector", [](const std::string& path, const std::string& layer) {
        lsdtt::gdal_init();
        return lsdtt::bounds_from_vector_file(path, layer);
    }, nb::arg("path"), nb::arg("layer") = "", R"doc(
Derive WGS84 ``(west, south, east, north)`` bounds from a vector file.

The layer must contain polygons or exactly two points (opposite corners of
a box). Geometry is transformed to WGS84 first. ``bbox`` is a tuple
``(west, south, east, north)``, so ``fetch_dem(*b.bbox)`` fetches the area.

Parameters
----------
path : str
    Vector file readable by GDAL/OGR (GeoPackage, shapefile, GeoJSON, ...).
layer : str, default=""
    Layer name; empty uses the first layer.

Returns
-------
VectorBounds
    Bounds in decimal degrees plus diagnostics (``ok``, ``message``).
)doc");

    module.def("http_available", &lsdtt::http_available,
        R"doc(Return whether the bundled GDAL has HTTP support.

Returns
-------
bool
    True if remote downloads (``fetch_dem``) can work.
)doc");
    module.def("utm_epsg_for_point", &lsdtt::utm_epsg_for_point,
        nb::arg("longitude"), nb::arg("latitude"), R"doc(
Return the UTM EPSG code containing a WGS84 point.

Parameters
----------
longitude, latitude : float
    WGS84 position in decimal degrees (longitude first).

Returns
-------
int
    EPSG code of the WGS84 UTM zone: 326zz in the northern hemisphere,
    327zz in the southern (for example 32633 for UTM 33N).
)doc");
    module.def("cop30_tiles_for_bbox", &lsdtt::cop30_tiles_for_bbox,
        nb::arg("west"), nb::arg("south"), nb::arg("east"), nb::arg("north"), R"doc(
Return the Copernicus 30 m DEM tile names covering a WGS84 box.

Parameters
----------
west, south, east, north : float
    WGS84 bounds in decimal degrees.

Returns
-------
list of str
    Tile identifiers of the 1 x 1 degree tiles intersecting the box.
)doc");
    module.def("dem_sources", &dem_sources,
        R"doc(Return the ``fetch_dem`` DEM source catalogue as dictionaries.

The same rows ``lsdtt-fetch-raster -h dem_source`` describes.

Returns
-------
list of dict
    One dict per source with keys ``dem_source`` (the ``source`` value for
    ``fetch_dem``), ``title``, ``provider``, ``description``, ``coverage``,
    ``native_resolutions_metres``, ``default_resolution_metres``,
    ``surface_models`` (``"dtm"`` and/or ``"dsm"``),
    ``default_surface_model``, ``vertical_datum``, ``collections`` (the
    ``source_collection_choice`` labels; empty for most sources),
    ``attribution`` (to cite when you use the data), ``accessed`` (when the
    access details were last checked) and ``requires_lerc``.
)doc");
    module.def("opentopography_datasets", &opentopography_datasets,
        R"doc(Return OpenTopography DEM catalogue records as dictionaries.

Returns
-------
list of dict
    One dict per dataset with keys ``demtype`` (the ``ot_dem_type`` value
    for ``fetch_dem``), ``name``, ``resolution``, ``coverage``,
    ``description``, ``citation`` and ``max_area_km2``.
)doc");
}

} // namespace lsdtt3_python
