// lsdtt_raster_fetch_detail.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Internals of lsdtt_raster_fetch, exposed so tests can pin them without the
// network. Not part of the public API: callers use fetch_dem().
//
// The pure functions here are what makes the Copernicus path checkable
// offline: the cache key, the Planetary Computer search body and the warp
// argument vector fully determine what that path asks GDAL to do, so pinning
// their exact output pins its behaviour on any machine.
// -----------------------------------------------------------------------------

#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "lsdtt_http_fetch.hpp"
#include "lsdtt_raster_fetch.hpp"

namespace lsdtt {
namespace fetch_detail {

// An extent in the target CRS (projection units).
struct fetch_extent
{
    double x_min = 0.0;
    double y_min = 0.0;
    double x_max = 0.0;
    double y_max = 0.0;
};

// The cache file name for a request: everything that changes the pixels.
std::string fetch_cache_key(const lsdtt_fetch_options& options);

// The JSON body of the Planetary Computer STAC search.
std::string pc_stac_search_body(const lsdtt_fetch_options& options);

// The Planetary Computer search: every page (rel=next is followed, each page
// asked with the original filter), items in search order, filtered by
// source_resolution_metres. More than max_tiles items is an error (is_error),
// as is a resolution no item has; a page that fails, a next link that repeats,
// or an item without the asset is a failed search, never a shorter list.
// `request` performs one request (an empty body is a GET); hrefs are unsigned.
using stac_page_request = std::function<bool(const std::string& url, const std::string& body,
                                             std::string& response, std::string& error)>;
struct stac_item;
bool pc_search_items(const lsdtt_fetch_options& options,
                     const stac_page_request&   request,
                     std::vector<stac_item>&    items,
                     std::vector<std::string>&  warnings,
                     bool&                      is_error,
                     std::string&               error);

// The JSON body of a catalogue source's STAC search: its collection for the
// resolved resolution, the bbox, and the fields filter if the row has one.
// For us_3dep (no fields filter) it equals pc_stac_search_body on that
// collection.
std::string catalogue_stac_search_body(const lsdtt_fetch_options& options);

// The STAC collection a catalogue source searches at `resolution_metres`.
std::string catalogue_stac_collection(const lsdtt_dem_source_info& info,
                                      double                       resolution_metres);

// ---- WCS (catalogue rows with a wcs_url) ----

// The row as a single-coverage WCS row for one resolution and surface model.
// A row with wcs_layers comes back with wcs_url, wcs_coverage_by_model (that
// model only) and wcs_pixel_metres taken from the matching layer; a row
// without layers comes back unchanged. False, with the row unchanged, if the
// row has layers but none for that pair.
bool wcs_layer_info(const lsdtt_dem_source_info& info,
                    double                       resolution_metres,
                    const std::string&           model,
                    lsdtt_dem_source_info&       out);

// The native-grid extent to request: the output area (the snapped target
// extent, or the bbox in frame mode) transformed to the native CRS, snapped
// outward to native pixel edges and padded for the resampling kernel.
// Throws std::runtime_error if a transform cannot be built.
fetch_extent wcs_native_extent(const lsdtt_fetch_options&   options,
                               const lsdtt_dem_source_info& info,
                               int                          target_epsg);

// Split an extent on the native grid into chunks of at most max_side pixels
// a side, row by row from the top left. Chunks abut exactly.
std::vector<fetch_extent> wcs_plan_chunks(const fetch_extent& extent, double pixel,
                                          int max_side);

// The GetCoverage URL for one chunk (WCS 1.0.0 or 2.0.1).
std::string wcs_getcoverage_url(const lsdtt_dem_source_info& info,
                                const std::string&           coverage_id,
                                const fetch_extent&          chunk);

// The message of an OGC exception report (OWS 1.1/2.0 ExceptionReport or a
// WCS 1.0 ServiceExceptionReport); empty if the text is not one.
std::string parse_ows_exception(const std::string& xml);

// The payload of the first non-XML part of a multipart MIME body; empty if
// there is none.
std::string multipart_first_payload(const std::string& body, const std::string& boundary);

// Stage one GetCoverage response as a Float32 GeoTIFF at out_path (/vsimem)
// with the native CRS (and nodata 0 where the row says so). Refuses a
// response whose grid is not exactly the requested chunk on the native
// grid: a server that resampled would add a second resampling.
bool wcs_stage_response(const lsdtt_dem_source_info& info,
                        const std::string&           body,
                        const std::string&           content_type,
                        const fetch_extent&          chunk,
                        const std::string&           out_path,
                        std::string&                 error);

// ---- Grid-keyed buckets (catalogue rows with a grid_base_url) ----

// The NZTopo50 sheet ("BQ31") holding an NZTM2000 point; empty outside the
// sheet grid. Sheets are 24 km (E) x 36 km (N): column c spans
// x = 1012000 + 24000 (c - 1), row pair r (24 letters, no I or O; AS is the
// first row) spans y = 6234000 - 36000 (r - AS) downwards.
std::string nztopo50_sheet(double x, double y);

// The Ordnance Survey grid reference of a British National Grid point:
// digits_per_axis 1 gives the 10 km square ("NH24"), 2 the 1 km square
// ("NG2004"). Empty outside the grid.
std::string os_grid_reference(double easting, double northing, int digits_per_axis);

// The 5 km quadrant reference ("NS14NE").
std::string os_grid_quadrant(double easting, double northing);

// The keys of one collection's tiles that intersect an extent (grid_epsg),
// with {model}/{MODEL} filled in, in row-major order.
std::vector<std::string> grid_keys_for_extent(
    const lsdtt_dem_source_info::grid_collection& collection, const fetch_extent& extent,
    const std::string& model);

// The area to look for tiles in, in grid_epsg: the output area padded by
// two output cells. Throws std::runtime_error if a transform fails.
fetch_extent grid_search_extent(const lsdtt_fetch_options&   options,
                                const lsdtt_dem_source_info& info,
                                int                          target_epsg);

// The cell size of the data behind a source_collection_choice: that
// collection's own where the row gives one, otherwise (and for "latest", which
// is not known before the bucket has been asked) source_resolution_metres.
double collection_resolution(const lsdtt_dem_source_info& info, const std::string& choice,
                             double source_resolution_metres);

// Which of a bucket's files exist. exists[i] is false only on an HTTP 404 for
// urls[i]; any other failure is asked once more and then stops the search:
// false, with `error` naming the file (names[i]) and the reason. A few requests
// run at once, except through the link prober hook, which is called serially.
bool find_existing_files(const std::vector<std::string>& urls,
                         const std::vector<std::string>& names,
                         std::vector<bool>&              exists,
                         std::string&                    error);

// The whole grid-keyed path for `info` (which may be a modified copy of a
// catalogue row: the tests point grid_base_url at /vsimem). A grid_base_url
// that is not http(s) is opened as a local path; whether a file exists is asked
// through the link prober either way.
lsdtt_fetch_result fetch_grid_source(const lsdtt_fetch_options&   options,
                                     const lsdtt_dem_source_info& info,
                                     const std::string&           out_path);

// ---- XYZ elevation tiles (GSI) ----

// One GSI elevation pixel: x = 65536 R + 256 G + B; x == 2^23 is NoData
// (returns false); h = 0.01 x below 2^23, 0.01 (x - 2^24) above.
bool gsi_decode_rgb(int r, int g, int b, double& height_metres);

// Decode one GSI PNG tile (bytes) into a Float32 GeoTIFF at out_path
// (/vsimem), georeferenced to the tile's EPSG:3857 bounds, nodata -9999.
bool gsi_tile_to_geotiff(const std::string& png_bytes, int z, int x, int y,
                         const std::string& out_path, std::string& error);

// The output area as a WGS84 box (west, south, east, north), padded by two
// output cells. Throws std::runtime_error if a transform fails.
fetch_extent output_area_wgs84(const lsdtt_fetch_options& options, int target_epsg);

// True if this GDAL build can decode LERC-compressed GeoTIFFs.
bool gdal_has_lerc();

// The GDALWarp argument vector. explicit_extent (target CRS) replaces -tap
// with -te on the snapped extent; nullptr gives the Copernicus arguments.
std::vector<std::string> fetch_warp_arguments(const lsdtt_fetch_options& options,
                                              int                        epsg,
                                              const fetch_extent*        explicit_extent = nullptr);

// The envelope, in `epsg`, of the WGS84 box with every edge densified
// (64 points per side), snapped outward to multiples of grid_spacing. Throws
// std::runtime_error if the transform cannot be built.
fetch_extent target_extent_for_bbox(double west, double south, double east, double north,
                                    int epsg, double grid_spacing);

// One STAC item as the catalogue path needs it.
struct stac_item
{
    std::string id;
    std::string href;        // asset href, unsigned
    double      gsd = 0.0;   // 0 if the item carries none
    std::string datetime;
    double      bbox[4] = {0.0, 0.0, 0.0, 0.0};   // WGS84 west, south, east, north
};

// Parse a STAC ItemCollection (search response). Items without the asset are
// skipped and named in `missing_asset`. Returns false (with error) only for
// unparseable JSON. next_body / next_href: the rel=next link, if any.
// asset_key empty: take the GeoTIFF asset whose gsd (or eo:gsd) equals
// asset_gsd, for hosts that key assets by file name.
bool parse_stac_items(const std::string&        json,
                      const std::string&        asset_key,
                      std::vector<stac_item>&   items,
                      std::vector<std::string>& missing_asset,
                      std::string&              next_href,
                      std::string&              next_body,
                      std::string&              error,
                      double                    asset_gsd = 0.0);

// The body for the next page: the original search body with the rel=next
// body's members laid over it. Some hosts (swisstopo) put only a cursor in
// the next body; sent alone it drops the collection and bbox filter.
std::string merge_stac_next_body(const std::string& original, const std::string& next);

// The latest item (by datetime, then id) per tile, the tile being the item
// id with its four-digit year token removed. Output in id order.
std::vector<stac_item> latest_stac_item_per_tile(const std::vector<stac_item>& items);

// Items whose bbox intersects the WGS84 box.
std::vector<stac_item> stac_items_in_bbox(const std::vector<stac_item>& items, double west,
                                          double south, double east, double north);

// Keep the items with gsd == resolution (0 = keep all), in their original
// order. The identity for resolution 0 is what keeps planetary_computer's
// default behaviour unchanged.
std::vector<stac_item> filter_stac_items_by_gsd(const std::vector<stac_item>& items,
                                                double resolution_metres);

// Sorted distinct gsd values (0 means "none given").
std::vector<double> distinct_gsds(const std::vector<stac_item>& items);

// Sort by id: STAC search order is not guaranteed, and later inputs win where
// GDALWarp inputs overlap, so the order is part of the result.
void sort_stac_items(std::vector<stac_item>& items);

// ---- Static STAC catalogues (no search API: catalogue -> child -> item) ----

// The hrefs of the links whose rel equals `rel` ("child", "item"), in order.
// Returns false (with error) only for text that is not a JSON object.
bool parse_stac_link_hrefs(const std::string&        json,
                           const std::string&        rel,
                           std::vector<std::string>& hrefs,
                           std::string&              error);

// The directory a relative link points into: "./p40_p0/catalog.json" ->
// "p40_p0", "./w0s40/w0s40.json" -> "w0s40". Empty for any other form
// (absolute URLs, "../", no directory), which a static catalogue walk must
// not follow.
std::string stac_relative_link_name(const std::string& href);

// One STAC Item document (a single Feature, not an ItemCollection).
struct stac_single_item
{
    std::string id;
    std::string href;      // the asset's href
    std::string updated;   // properties/updated, "" if absent
    int         epsg = 0;  // properties/proj:epsg
};

// Parse an Item and take `asset_key`'s href and the item's proj:epsg. Returns
// false with error when the text is not a Feature, the asset or its href is
// missing, or proj:epsg is missing.
bool parse_stac_single_item(const std::string& json,
                            const std::string& asset_key,
                            stac_single_item&  item,
                            std::string&       error);

// ---- GEM-15 cells (1 x 1 degree, named by the south-west corner) ----

// A signed whole number as GEM-15 writes it in a cell id: 6 -> "6", -9 -> "m9".
std::string gem15_cell_token(int value);

// The cell id: "w" + lon token + "s" + lat token ("w6s45", "wm9s41", "wm1sm1").
std::string gem15_cell_id(int lon_sw, int lat_sw);

// The 10 x 10 degree group holding a cell, latitude first, with "p"/"m" for
// the sign of the group's south-west corner ("p40_p0", "m10_m10", "p30_m120").
std::string gem15_group_id(int lon_sw, int lat_sw);

struct gem15_cell
{
    int lon_sw = 0;
    int lat_sw = 0;
    std::string id;
    std::string group;
};

// The cells a WGS84 box touches, clipped to the GEM-15 grid
// [-180, 180) x [-60, 84). A box edge on a whole degree does not add the next
// cell (east = 7.0 stops at the cell starting at 6). Ordered south to north,
// west to east. Empty if the box lies wholly outside the grid.
std::vector<gem15_cell> gem15_cells_for_box(double west, double south, double east, double north);

// ---- Static STAC walk (catalogue rows with a static_stac_root) ----

// Every request the walk makes (collection, group catalogues, Items) goes
// through one function of the URL. The default (an empty hook) is http_probe
// with the fetch's timeout and retry options and a body cap of
// k_static_stac_max_body_bytes, so the HTTP status is kept. Tests install a
// hook that serves canned bodies and statuses, so every outcome of the walk
// is checkable offline. Not thread-safe: set it before fetching, and restore
// the previous hook (the return value) afterwards.
using static_stac_request_hook = std::function<lsdtt_http_probe_result(const std::string& url)>;
static_stac_request_hook set_static_stac_request_hook(static_stac_request_hook hook);

// The largest catalogue or Item body the walk reads (GEM-15's collection.json
// is about 45 kB); a longer body counts as not the expected JSON.
constexpr std::size_t k_static_stac_max_body_bytes = 4u * 1024u * 1024u;

// GEM-15 COGs are tiled in 512 x 512 blocks on a lattice whose origin is a
// multiple of 512 native cells in the cell's UTM zone (checked on five cells,
// 2026-12-05). The smallest download is one compressed block.
constexpr int k_gem15_block_pixels = 512;

// The block-rounded download estimate (MB) for a static-STAC row: for each
// cell the output area touches, the 512 x 512 blocks (at the native or the
// overview resolution GDAL will read) that the area touches in that cell's
// UTM zone, times 512^2 cells, times the model's bytes per cell. The area is
// clipped to the cell widened by 0.5 degrees, standing in for the file's NaN
// padding (the file is larger than its cell). target_epsg 0: frame mode / the
// bbox. Throws std::runtime_error if a transform fails.
double static_stac_download_megabytes(const lsdtt_fetch_options&   options,
                                      const lsdtt_dem_source_info& info,
                                      int                          target_epsg);

// Write a VRT at vrt_path (/vsimem) holding band 1 of src only (GDALTranslate
// -b 1 -of VRT). Used for multi-band sources such as the GEM-15 DSM (band 1
// is the mean surface): fetch_warp_arguments carries no band option and
// gdalwarp -srcband needs GDAL >= 3.7. Nothing is downloaded beyond the
// header. Returns false with error if src does not open or the VRT fails.
bool stage_band1_vrt(const std::string& src, const std::string& vrt_path, std::string& error);

// The whole static-STAC path for `info` (which may be a modified copy of a
// catalogue row, e.g. a local allowed_asset_prefix in the tests): walk the
// catalogue, wrap multi-band files, warp onto the snapped target grid, check
// and stamp. Asset hrefs that are not http(s) URLs are opened as local paths.
// options.source should be the row's source (gem15).
lsdtt_fetch_result fetch_static_stac_source(const lsdtt_fetch_options&   options,
                                            const lsdtt_dem_source_info& info,
                                            const std::string&           out_path);

// ---- Link diagnosis (lsdtt_fetch_options::diagnose_link_failures) ----

// The probe for a fetch: the row's link_probe_* fields, with the STAC
// collection the fetch actually uses where the row searches a STAC API (the
// resolved resolution's collection; planetary_computer: options.pc_collection),
// and any test override (set_link_probe_overrides) taking precedence.
lsdtt_link_probe_spec link_probe_for_fetch(const lsdtt_dem_source_info& info,
                                           const lsdtt_fetch_options&   options);

// What a site does when the link probe is fine (plan section 4.4).
enum class link_fine_rule
{
    keep_original,        // the original result stands
    cop30_no_tiles_here,  // cop30_aws tiles would not open: a skip saying no
                          // GLO-30 tiles exist here (open ocean); `detail` = the tiles
    listed_file_missing   // a file the catalogue lists would not open: the
                          // catalogue is stale, an error; `detail` = the file
};

// Diagnose a failed fetch at one site. Returns `original` unchanged when it
// is ok, already link_stale, or options.diagnose_link_failures is false (no
// request is made). Otherwise probes the source (link_probe_for_fetch) and
// the reference hosts, and:
//   stale       ok = false, skipped = false, link_stale = true,
//               link_tested_url (masked), link_http_status, the standard
//               message (link_stale_message) ending with the original
//   offline     the original
//   not_judged  the original, its message noting the HTTP status
//   fine        per `if_fine`
lsdtt_fetch_result diagnose_link_failure(const lsdtt_dem_source_info& info,
                                         const lsdtt_fetch_options&   options,
                                         const lsdtt_fetch_result&    original,
                                         link_fine_rule               if_fine = link_fine_rule::keep_original,
                                         const std::string&           detail = "");

// The one stale-link message. Starts with "the download link for this data
// product does not appear to be working, please check with the provider",
// then what was being downloaded (title, name, surface model, resolution,
// provider, from the row and the resolved options), the link tested (query
// masked, the API key masked), the response (with "(the provider may be
// temporarily down)" after a 5xx), whether other hosts answered, and
// `extra_lines` (masked). void_fill_secondary: the product was being fetched
// as the void-fill secondary (said in the "trying to download" line).
std::string link_stale_message(const lsdtt_dem_source_info&    info,
                               const lsdtt_fetch_options&      options,
                               const lsdtt_link_diagnosis&     diagnosis,
                               const std::vector<std::string>& extra_lines = {},
                               bool                            void_fill_secondary = false);

// The OpenTopography download-failure site: an over-limit download is an
// error; an auth or quota failure (key, 401, 403, quota) a skip with its
// message unchanged and never diagnosed, so the CLI's keyless fallback still
// recognises it; anything else a skip, then diagnose_link_failure.
// `download_error` must already be masked.
lsdtt_fetch_result opentopography_download_failure(const lsdtt_fetch_options& options,
                                                   const std::string&         download_error);

// Test hooks. Not thread-safe: set before fetching, restore the previous
// value (the return value) afterwards.
//   set_link_prober            every link-check request goes through `prober`
//                              (empty: http_probe), so tests serve canned
//                              replies and count calls
//   set_link_probe_overrides   replaces the probe of the sources it names
//   set_simulate_no_http       fetch_dem behaves as on a GDAL without curl
//   set_quiet_passes_debug     GDAL debug messages (which carry URLs) pass
//                              the fetch's silenced error handler, for the
//                              test byte counter only
lsdtt_link_prober set_link_prober(lsdtt_link_prober prober);
std::vector<std::pair<lsdtt_dem_source, lsdtt_link_probe_spec>>
set_link_probe_overrides(std::vector<std::pair<lsdtt_dem_source, lsdtt_link_probe_spec>> overrides);
bool set_simulate_no_http(bool simulate);
bool set_quiet_passes_debug(bool pass);

// ---- Does a source file exist? ----

// One small request for a file, through the link prober (set_link_prober), and
// what the reply means. Only an HTTP 404 says the file does not exist: a
// timeout, a 5xx or a 403 says nothing about it.
enum class source_file_state { present, absent, failed };
struct source_file_reply
{
    source_file_state state = source_file_state::failed;
    std::string       reason;   // "HTTP 503", "no reply from the server"
};
source_file_reply probe_source_file(const std::string& url);

// ---- Source tiles of the legacy path (cop30_aws, cop90_aws, planetary_computer) ----

// Opens every tile of a mosaic. GDALBuildVRT skips a file it cannot open with
// no more than a warning, and the gap then reads as 0 m; so each tile is opened
// here, and one that will not open is accounted for:
//   absent_allowed and its server answers HTTP 404: `absent` (Copernicus has no
//     tile over open ocean). The status comes from one small request through
//     the link prober (set_link_prober).
//   anything else (after one more try): false, with `error` naming the tile.
// `names` are used in messages, so a signed URL is never shown. The datasets
// (GDALDatasetH) are the caller's to close, also when false is returned.
struct opened_source_tiles
{
    std::vector<void*>       datasets;
    std::vector<std::string> present;   // names, in step with datasets
    std::vector<std::string> absent;
};
bool open_source_tiles(const std::vector<std::string>& paths,
                       const std::vector<std::string>& names,
                       bool                            absent_allowed,
                       opened_source_tiles&            out,
                       std::string&                    error);

// Tiles of one longitude spacing between two parallels. Copernicus longitude
// spacing changes at 50, 60, 70, 80 and 85 degrees; the latitude spacing does
// not, so bands meet along a parallel.
struct native_spacing_band
{
    std::vector<int> tiles;      // indices into the datasets
    double x_spacing = 0.0;      // degrees
    double y_spacing = 0.0;
    double west = 0.0;           // of the band's tiles
    double east = 0.0;
    double north = 0.0;
    double south = 0.0;
    // The window the request needs, in cells from (west, north). It leaves
    // the tiles only where the request does (absent tiles).
    int col_first = 0, col_end = 0;
    int row_first = 0, row_end = 0;
};

// The bands of the tiles (GDALDatasetH, geographic) that the box needs, north to
// south; bands the box does not reach are left out. Empty when the tiles are not
// such bands (another CRS, or different spacings side by side or overlapping):
// they are then one mosaic, as are the tiles of a single band.
std::vector<native_spacing_band> native_spacing_bands(const lsdtt_fetch_options& options,
                                                      const std::vector<void*>&  datasets);

// Fetch two or more bands: each is cut on its own grid and warped once, with
// the exact transform. Next to a parallel, where each band alone would give the
// resampling kernel one side only, the cells are warped from a strip with rows
// of both. `base` carries epsg, in_frame and warnings. Not ok and skipped if a
// tile could not be read.
lsdtt_fetch_result warp_spacing_bands(const lsdtt_fetch_options&              options,
                                      const std::vector<void*>&               datasets,
                                      const std::vector<native_spacing_band>& bands,
                                      const lsdtt_fetch_result&               base,
                                      const std::string&                      out_path);

// ---- Cache ----

// Copies a finished fetch into the cache, creating the directory. The copy is
// made beside the entry and renamed, so an interrupted copy is never served.
// Returns "" or a warning saying why nothing was cached: the fetch itself is
// good either way.
std::string store_in_cache(const std::string& out_path, const std::string& cached_path);

// Pre-flight size estimates. Pixels of the output grid for `extent` at
// grid_spacing; bytes downloaded for `n_cells` source cells of `bytes_per_cell`.
std::int64_t estimate_output_pixels(const fetch_extent& extent, double grid_spacing);
double       estimate_download_megabytes(double n_cells, double bytes_per_cell);

// Source cells covered by a WGS84 box on a grid of `cell_degrees`.
double geographic_cell_count(double west, double south, double east, double north,
                             double cell_degrees);

// Write the provenance items into an existing GeoTIFF's default metadata
// domain. Band values, geotransform, CRS and nodata are not touched.
bool stamp_provenance(const std::string&                                       path,
                      const std::vector<std::pair<std::string, std::string>>& items,
                      std::string&                                             error);

// The catalogue path after discovery, on local or remote files: open them,
// refuse non-metre vertical units, warp onto the snapped target grid (square
// cells), check the output and stamp its provenance. options.source must be
// a catalogue source. Used by the offline tests with synthetic files.
lsdtt_fetch_result warp_catalogue_files(const lsdtt_fetch_options&      options,
                                        const std::vector<std::string>& paths,
                                        const std::string&              out_path);

} // namespace fetch_detail
} // namespace lsdtt
