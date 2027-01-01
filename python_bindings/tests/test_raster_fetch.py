import inspect
import math
import os
import re
import unittest
import warnings
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import geopandas as gpd
import numpy as np
import pytest
from pyproj import CRS, Transformer
from shapely.geometry import Point

import lsdtt3

pytestmark = [pytest.mark.unit]

# Nothing here may reach the network: a request that a test did not expect goes
# to a closed local port and fails.
NO_NETWORK = {"GDAL_HTTP_PROXY": "127.0.0.1:9", "GDAL_HTTP_MAX_RETRY": "0"}


def _defaults(function):
    """The default of every parameter that has one, and the names of all of them."""
    (definition, _doc, values), = inspect.unwrap(function).__nb_signature__
    names = re.findall(r"(?:\(|, )(\w+):", definition)
    slots = re.findall(r"(?:\(|, )(\w+): [^=]*? = \\(\d+)", definition)
    return {name: values[int(slot)] for name, slot in slots}, names


def _output_pixels(function, *args, **kwargs):
    """The size of the output grid, from the refusal of max_output_pixels=100. It is
    checked before any request."""
    with pytest.raises(RuntimeError, match="max_output_pixels") as refusal:
        function(*args, max_output_pixels=100, **kwargs)
    return int(re.search(r"would be (\d+) pixels", str(refusal.value)).group(1))


def _cache_valley_dem(cache_dir, longitude, latitude, radius_km, east_reach, box=None, suffix=""):
    """Puts a 90 m DEM in cache_dir under the name cop90_aws has for the box of one outlet
    (radius_km around it, or box). The DEMs that locate a basin have the suffix _overviews.

    Parallel valleys 3 km apart drain west, down to the outlet from a divide 9 km east
    of it, so its basin is 9 km x 3 km. The DEM ends east_reach metres east of the
    outlet: under 9 km, it cuts the basin.
    """
    x0, y0 = Transformer.from_crs(4326, 32632, always_xy=True).transform(longitude, latitude)
    west, south, north = (math.ceil(d / 90.0) for d in (3000.0, 4000.0, 4000.0))
    east = math.ceil(east_reach / 90.0)
    rows, cols = np.indices((south + north + 1, west + east + 1))
    dx, dy = (cols - west) * 90.0, (north - rows) * 90.0
    z = (5000.0 + 0.002 * (9000.0 - np.abs(dx - 9000.0))
         + 0.1 * np.abs(dy - 3000.0 * np.round(dy / 3000.0)))
    meta = lsdtt3.RasterMeta.from_shape(
        *z.shape, x_min=x0 - (west + 0.5) * 90.0, y_min=y0 - (south + 0.5) * 90.0,
        cell_size=90.0, crs_wkt=CRS.from_epsg(32632).to_wkt(), epsg_code=32632)
    dem = lsdtt3.Raster.from_numpy(z.astype(np.float32), np.ones(z.shape, dtype=bool), meta)

    half_height = radius_km / 111.32
    half_width = half_height / math.cos(math.radians(latitude))
    box = box or (longitude - half_width, latitude - half_height,
                  longitude + half_width, latitude + half_height)
    name = ("cop90_aws_" + "_".join(f"{edge:.6f}" for edge in box)
            + "_epsg0_res90.0000_cubic_px0_nd-9999.0000" + suffix)
    dem.write(str(Path(cache_dir) / (re.sub(r"[.\- ]", "_", name) + ".tif")), "gtiff")
    return dem


class RasterFetchTest(unittest.TestCase):
    @pytest.mark.exact_solution
    def test_vector_bounds_and_local_helpers(self):
        """Offline helpers: the UTM EPSG code for a point, the Copernicus tiles covering a
        box, a non-empty OpenTopography dataset list, and the box, geometry type and
        feature count read from a polygon GeoJSON.
        """
        self.assertEqual(lsdtt3.utm_epsg_for_point(-3.0, 50.0), 32630)
        self.assertEqual(
            lsdtt3.cop30_tiles_for_bbox(-3.1, 50.1, -2.9, 50.2),
            ["N50_00_W004_00", "N50_00_W003_00"],
        )
        self.assertTrue(lsdtt3.opentopography_datasets())

        with TemporaryDirectory() as directory:
            vector = Path(directory) / "bounds.geojson"
            vector.write_text(
                """{
                    "type": "FeatureCollection",
                    "name": "bounds",
                    "crs": {"type": "name", "properties": {"name": "EPSG:4326"}},
                    "features": [{"type": "Feature", "properties": {}, "geometry": {
                        "type": "Polygon",
                        "coordinates": [[[2.0, 48.0], [2.2, 48.0], [2.2, 48.1], [2.0, 48.1], [2.0, 48.0]]]
                    }}]
                }"""
            )
            bounds = lsdtt3.bounds_from_vector(str(vector))

        self.assertTrue(bounds.ok, bounds.message)
        self.assertEqual(bounds.geometry_kind, "polygon")
        self.assertEqual(bounds.n_features, 1)
        self.assertEqual(bounds.bbox, (2.0, 48.0, 2.2, 48.1))

    @pytest.mark.negative
    def test_invalid_fetch_raises(self):
        """fetch_dem refuses a box whose west edge is east of its east edge."""
        with self.assertRaisesRegex(RuntimeError, "west must be less"):
            lsdtt3.fetch_dem(2.0, 48.0, 1.0, 48.1)

    @pytest.mark.negative
    def test_outlet_fetch_validates_inputs_before_network_access(self):
        """fetch_dem_for_outlets refuses a negative initial radius and an unknown source,
        before any download.
        """
        outlets = gpd.GeoDataFrame(geometry=[Point(25.5, 47.1)], crs="EPSG:4326")
        with self.assertRaisesRegex(RuntimeError, "initial outlet radius must be positive"):
            lsdtt3.fetch_dem_for_outlets(outlets, initial_radius_km=-1.0)
        with self.assertRaisesRegex(ValueError, "source must be"):
            lsdtt3.fetch_dem_for_outlets(outlets, source="not-a-source")

    @pytest.mark.exact_solution
    def test_dem_source_catalogue(self):
        """dem_sources lists the national sources with their surface models (AHN: DSM and
        DTM), collections (Scottish phases; none for 3DEP), the LERC requirement (New
        Zealand) and attribution (Japan).
        """
        sources = {row["dem_source"]: row for row in lsdtt3.dem_sources()}
        for name in ("cop30_aws", "us_3dep", "arctic_arcticdem", "nl_ahn",
                     "gb_sct_lidar", "nz_lidar", "jp_gsi"):
            self.assertIn(name, sources)
        self.assertEqual(sorted(sources["nl_ahn"]["surface_models"]), ["dsm", "dtm"])
        self.assertIn("phase-1", sources["gb_sct_lidar"]["collections"])
        self.assertEqual(sources["us_3dep"]["collections"], [])
        self.assertTrue(sources["nz_lidar"]["requires_lerc"])
        self.assertTrue(sources["jp_gsi"]["attribution"])
        self.assertEqual(sources["cop90_aws"]["default_resolution_metres"], 90.0)
        self.assertEqual(sorted(sources["gb_eng_lidar"]["surface_models"]), ["dsm", "dtm"])
        self.assertEqual(sorted(sources["gb_eng_lidar"]["native_resolutions_metres"]), [1.0, 2.0])

    @pytest.mark.negative
    def test_unknown_source_lists_the_catalogue(self):
        """fetch_dem with an unknown source is refused with a message listing the known
        ones.
        """
        with self.assertRaisesRegex(ValueError, "gb_sct_lidar"):
            lsdtt3.fetch_dem(2.0, 48.0, 2.1, 48.1, source="not-a-source")

    @pytest.mark.negative
    def test_source_options_are_checked_before_any_download(self):
        """fetch_dem refuses, before any download, a collection for a source without
        collections, an unknown Scottish phase, and a DTM choice for a source that has
        only a DSM.
        """
        with self.assertRaisesRegex(RuntimeError, "source_collection_choice"):
            lsdtt3.fetch_dem(8.0, 61.0, 8.01, 61.01, source="no_dtm",
                             source_collection_choice="phase-1")
        with self.assertRaisesRegex(RuntimeError, "phase-9"):
            lsdtt3.fetch_dem(-4.9, 55.7, -4.89, 55.71, source="gb_sct_lidar",
                             source_collection_choice="phase-9")
        with self.assertRaisesRegex(RuntimeError, "DSM"):
            lsdtt3.fetch_dem(2.0, 48.0, 2.1, 48.1, surface_model_choice="dtm")

    @pytest.mark.negative
    def test_lerc_source_warns_before_fetching(self):
        """Asking for New Zealand lidar warns about LERC before the fetch fails (outside
        New Zealand).
        """
        # Outside New Zealand, so it fails in pre-flight whether or not this
        # GDAL can read LERC; the warning comes first either way.
        with self.assertWarnsRegex(UserWarning, "LERC"):
            with self.assertRaises(RuntimeError):
                lsdtt3.fetch_dem(2.0, 48.0, 2.1, 48.1, source="nz_lidar")

    @pytest.mark.negative
    def test_outlet_fetch_refuses_high_resolution_sources(self):
        """fetch_dem_for_outlets refuses a high-resolution source such as us_3dep."""
        outlets = gpd.GeoDataFrame(geometry=[Point(-105.5, 40.0)], crs="EPSG:4326")
        with self.assertRaisesRegex(ValueError, "us_3dep"):
            lsdtt3.fetch_dem_for_outlets(outlets, source="us_3dep")

    @pytest.mark.exact_solution
    def test_signature_defaults(self):
        """max_tiles is 256 and grid_spacing None in both functions, and the file outputs
        of lsdtt-fetch-raster are not parameters.
        """
        for function in (lsdtt3.fetch_dem, lsdtt3.fetch_dem_for_outlets):
            defaults, names = _defaults(function)
            self.assertEqual(defaults["max_tiles"], 256)
            self.assertIn("grid_spacing", defaults)
            self.assertIsNone(defaults["grid_spacing"])
            for name in ("write_discovered_bounds", "write_discovered_basin_polygons",
                         "discovered_bounds_fname"):
                self.assertNotIn(name, names)

    @pytest.mark.metamorphic
    def test_default_grid_spacing_is_that_of_the_source(self):
        """Without grid_spacing the output grid is that of 90 m for cop90_aws, of 30 m for
        cop30_aws and of source_resolution_metres for a national source, in fetch_dem and
        (the first two) fetch_dem_for_outlets.
        """
        box = (2.0, 48.0, 2.1, 48.1)
        outlets = gpd.GeoDataFrame(geometry=[Point(9.0, 46.5)], crs="EPSG:4326")
        for source, spacing in (("cop90_aws", 90.0), ("cop30_aws", 30.0)):
            for function, args, options in (
                    (lsdtt3.fetch_dem, box, {}),
                    (lsdtt3.fetch_dem_for_outlets, (outlets,), {"initial_radius_km": 5.0})):
                with self.subTest(source=source, function=function.__name__):
                    self.assertEqual(
                        _output_pixels(function, *args, source=source, **options),
                        _output_pixels(function, *args, source=source, grid_spacing=spacing,
                                       **options))
        england = (-2.60, 54.50, -2.59, 54.51)
        self.assertEqual(
            _output_pixels(lsdtt3.fetch_dem, *england, source="gb_eng_lidar",
                           source_resolution_metres=2.0),
            _output_pixels(lsdtt3.fetch_dem, *england, source="gb_eng_lidar",
                           source_resolution_metres=2.0, grid_spacing=2.0))

    @pytest.mark.metamorphic
    def test_outlets_are_read_by_position(self):
        """A filtered or reordered GeoDataFrame, whose index does not start at 0, gives the
        same output grid as a fresh one with the same points in the same order.
        """
        points = [Point(9.0, 46.5), Point(9.0, 60.5)]
        both = gpd.GeoDataFrame(geometry=points, crs="EPSG:4326")
        options = dict(source="cop90_aws", initial_radius_km=5.0)
        for order in ([1], [1, 0]):
            with self.subTest(order=order):
                fresh = gpd.GeoDataFrame(geometry=[points[i] for i in order], crs="EPSG:4326")
                self.assertEqual(
                    _output_pixels(lsdtt3.fetch_dem_for_outlets, both.iloc[order], **options),
                    _output_pixels(lsdtt3.fetch_dem_for_outlets, fresh, **options))

    @pytest.mark.negative
    def test_max_tiles_is_checked_before_any_request(self):
        """An area of more tiles than max_tiles is refused for the sources whose tiles are
        counted without a request (jp_gsi, gem15).
        """
        with mock.patch.dict(os.environ, NO_NETWORK):
            for source, box in (("jp_gsi", (139.0, 35.6, 139.1, 35.7)),
                                ("gem15", (9.95, 46.4, 10.05, 46.5))):
                with self.subTest(source=source):
                    with self.assertRaisesRegex(RuntimeError, "more than max_tiles \\(1\\)"):
                        lsdtt3.fetch_dem(*box, source=source, max_tiles=1)

    @pytest.mark.negative
    def test_outlet_options_are_checked_before_any_fetch(self):
        """fetch_dem_for_outlets refuses each invalid option of the basin check, naming it."""
        outlets = gpd.GeoDataFrame(geometry=[Point(9.0, 46.5)], crs="EPSG:4326")
        with mock.patch.dict(os.environ, NO_NETWORK):
            for name, value in (("verify_expand_factor", 1.0), ("verify_max_iters", 0),
                                ("contributing_pixels_threshold", 0),
                                ("min_search_radius_pixels", -1),
                                ("max_search_radius_pixels", -1),
                                ("edge_buffer_pixels", -1), ("nodata_buffer_pixels", -1),
                                ("tight_bbox_buffer_pixels", -1),
                                ("snapping_method", "nearest")):
                with self.subTest(option=name):
                    with self.assertRaisesRegex(ValueError, name):
                        lsdtt3.fetch_dem_for_outlets(outlets, **{name: value})

    @pytest.mark.negative
    @unittest.skipUnless(os.name == "posix", "file permissions")
    def test_key_file_warning_does_not_show_the_key(self):
        """A key file that others can read is warned of, and neither the warning nor the
        error of a refused fetch shows the key.
        """
        key = "not-a-real-key-0123456789"
        with TemporaryDirectory() as directory:
            key_file = Path(directory) / "key.txt"
            key_file.write_text(key + "\n")
            key_file.chmod(0o644)
            with mock.patch.dict(os.environ, {"OT_API_KEY": "",
                                              "OT_API_KEY_FILE": str(key_file)}):
                with self.assertWarnsRegex(UserWarning, "readable by other users") as caught:
                    with self.assertRaisesRegex(RuntimeError, "max_output_pixels") as refused:
                        lsdtt3.fetch_dem(2.0, 48.0, 2.1, 48.1, source="opentopography",
                                         max_output_pixels=100)
        self.assertNotIn(key, str(caught.warning))
        self.assertNotIn(key, str(refused.exception))

    @pytest.mark.exact_solution
    def test_failed_outlet_group_warns_and_the_others_go_on(self):
        """Two outlets, each with its own DEM in the cache. The first DEM holds the outlet's
        27 km2 basin, the second cuts it. The second group gives one warning that names
        Python arguments, an unmasked DEM, an empty label raster and
        basins_verified False; the first group is masked to its basin.
        """
        points = [(9.0, 46.5), (9.8, 46.5)]
        outlets = gpd.GeoDataFrame(geometry=[Point(*p) for p in points], crs="EPSG:4326")
        options = dict(source="cop90_aws", initial_radius_km=15.0, split_overlap_km=0.0,
                       snapping_method="none", verify_max_iters=1, tight_bbox_refetch=False,
                       mask_outside_basins=True)
        with TemporaryDirectory() as cache, mock.patch.dict(os.environ, NO_NETWORK):
            _cache_valley_dem(cache, *points[0], 15.0, east_reach=12000.0)
            cut = _cache_valley_dem(cache, *points[1], 15.0, east_reach=5000.0)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                result = lsdtt3.fetch_dem_for_outlets(outlets, cache_dir=cache, **options)
            with self.assertRaisesRegex(RuntimeError, "every outlet group failed") as all_failed:
                lsdtt3.fetch_dem_for_outlets(
                    gpd.GeoDataFrame(geometry=[Point(*points[1])], crs="EPSG:4326"),
                    cache_dir=cache, **options)

        groups = result.groups
        self.assertEqual(list(groups.outlet_ids), [[0], [1]])
        self.assertEqual(list(groups.basins_verified), [True, False])
        self.assertIn("raster edge", groups.verification_message[1])
        texts = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
        self.assertEqual(len(texts), 1, texts)
        for text in (texts[0], str(all_failed.exception)):
            self.assertIn("failed the basin check after 1 fetch(es)", text)
            self.assertIn("set initial_radius_km=", text)
            self.assertNotIn("prefetch_", text)

        good_dem, cut_dem = result.rasters
        good_labels, cut_labels = result.basin_labels
        self.assertEqual(cut_dem.shape, cut.shape)
        self.assertEqual(cut_dem.valid_pixel_count, cut.shape[0] * cut.shape[1])
        self.assertEqual(cut_labels.shape, cut.shape)
        self.assertEqual(cut_labels.valid_pixel_count, 0)
        self.assertEqual(good_dem.valid_pixel_count, good_labels.valid_pixel_count)
        self.assertAlmostEqual(good_labels.valid_pixel_count * 0.09 ** 2, 27.0, delta=1.5)
        self.assertEqual(list(result.snapped_outlets.outlet_id), [0])

    @pytest.mark.exact_solution
    def test_fitted_dem_holds_the_basin(self):
        """fetch_dem_fitted_to_basins with DEMs from the cache. The basin of outlet 0 is
        9 km x 3 km. Without its final DEM the error gives the fitted box. With it, the
        result has that DEM and a complete basin of 27 km2, and an outlet whose DEM
        cannot be had gives one warning with Python arguments and no group.
        """
        point, other = (9.0, 46.5), (9.8, 46.5)
        options = dict(reported_area_column="km2", source="cop90_aws")

        def outlets(*points):
            # An index that is not the position.
            return gpd.GeoDataFrame({"km2": [27.0] * len(points)}, index=range(5, 5 + len(points)),
                                    geometry=[Point(*p) for p in points], crs="EPSG:4326")

        with TemporaryDirectory() as cache, mock.patch.dict(os.environ, NO_NETWORK):
            # First box: outlet_box_min_half_width_km, 10 km.
            _cache_valley_dem(cache, *point, 10.0, east_reach=12000.0, suffix="_overviews")
            with self.assertRaisesRegex(RuntimeError, "no DEM was fetched for any outlet") as failed:
                lsdtt3.fetch_dem_fitted_to_basins(outlets(point), cache_dir=cache, **options)
            box = tuple(float(v) for v in re.findall(r"(?:west|south|east|north)=(-?[\d.]+)",
                                                     str(failed.exception)))
            self.assertEqual(len(box), 4, str(failed.exception))
            final = _cache_valley_dem(cache, *point, 10.0, east_reach=12000.0, box=box)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                result = lsdtt3.fetch_dem_fitted_to_basins(outlets(point, other), cache_dir=cache,
                                                           **options)

        # The box holds the basin with a margin, and is much smaller than the first one.
        km_east = 111.32 * math.cos(math.radians(46.5))
        self.assertGreater((box[2] - point[0]) * km_east, 9.0)
        self.assertLess((box[2] - point[0]) * km_east, 10.0)
        self.assertLess((box[3] - box[1]) * 111.32, 6.0)

        self.assertEqual(len(result.rasters), 1)
        np.testing.assert_array_equal(result.rasters[0].to_numpy(), final.to_numpy())
        groups, table = result.groups, result.outlets
        self.assertEqual(list(groups.outlet_ids), [[0]])
        self.assertEqual(list(groups.basins_verified), [True])
        np.testing.assert_allclose(groups.loc[0, ["west", "south", "east", "north"]].astype(float),
                                   box, atol=1e-6)
        self.assertEqual(list(table.outlet_id), [0, 1])
        self.assertEqual(list(table.status), ["complete", "fetch_failed"])
        self.assertAlmostEqual(table.dem_area_km2[0], 27.0, delta=1.5)
        self.assertEqual(table.group_id[0], groups.group_id[0])
        self.assertTrue(table.group_id.isna()[1])
        texts = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
        self.assertEqual(len(texts), 1, texts)
        self.assertIn("outlets that are fetch_failed:\n  outlet 1:", texts[0])

    @pytest.mark.negative
    def test_fitted_dem_options_are_checked_before_any_fetch(self):
        """fetch_dem_fitted_to_basins refuses each invalid option by its Python name, a
        missing area column and a national source; its defaults are the CLI's."""
        outlets = gpd.GeoDataFrame({"reported_area_km2": [10.0]}, geometry=[Point(9.0, 46.5)],
                                   crs="EPSG:4326")
        with mock.patch.dict(os.environ, NO_NETWORK):
            for name, value in (("snapping_method", "nearest"), ("snap_max_search_radius_metres", -1.0),
                                ("area_mismatch_tolerance", 1.0), ("outlet_box_area_factor", 0.0),
                                ("outlet_box_min_half_width_km", 0.0), ("initial_radius_km", 0.0),
                                ("outlet_coarse_locate_min_area_km2", -1.0),
                                ("outlet_coarse_locate_grid_spacing", 0.0),
                                ("prefetch_expand_factor", 1.0), ("prefetch_max_iters", 0),
                                ("prefetch_edge_buffer_pixels", 0), ("max_final_dem_area_km2", 0.0),
                                ("max_basins_per_dem", -1), ("edge_buffer_pixels", 0),
                                ("verify_expand_factor", 1.0), ("verify_max_iters", 0),
                                ("grid_spacing", 0.0), ("reported_area_column", "area"),
                                ("source", "us_3dep"), ("prefetch_source", "us_3dep")):
                with self.subTest(name), self.assertRaisesRegex(ValueError, name):
                    lsdtt3.fetch_dem_fitted_to_basins(outlets, **{name: value})
        defaults, _ = _defaults(lsdtt3.fetch_dem_fitted_to_basins)
        for name, value in dict(prefetch_source="cop90_aws", snapping_method="reported_area",
                                snap_max_search_radius_metres=300.0, area_mismatch_tolerance=1.25,
                                outlet_box_area_factor=1.5, outlet_box_min_half_width_km=10.0,
                                initial_radius_km=100.0, outlet_coarse_locate_min_area_km2=200.0,
                                outlet_coarse_locate_grid_spacing=450.0, prefetch_expand_factor=1.8,
                                prefetch_max_iters=6, prefetch_edge_buffer_pixels=3,
                                max_final_dem_area_km2=2500.0, edge_buffer_pixels=3,
                                verify_expand_factor=1.25, verify_max_iters=3).items():
            self.assertEqual(defaults[name], value, name)

    @pytest.mark.metamorphic
    def test_named_scottish_phase_sets_the_default_grid(self):
        """Phases 1 and 2 of gb_sct_lidar are 1 m data, so their default grid has a quarter
        of the pixels that phase-3 and latest have (0.5 m)."""
        pixels = {phase: _output_pixels(lsdtt3.fetch_dem, -4.93, 55.717, -4.885, 55.745,
                                        source="gb_sct_lidar", source_collection_choice=phase)
                  for phase in ("phase-1", "phase-2", "phase-3", "latest")}
        self.assertEqual(pixels["phase-1"], pixels["phase-2"])
        self.assertEqual(pixels["phase-3"], pixels["latest"])
        self.assertAlmostEqual(pixels["phase-3"] / pixels["phase-1"], 4.0, delta=0.01)


if __name__ == "__main__":
    unittest.main()
