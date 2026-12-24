#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Unit tests for level-set slicing and min_depth filtering."""

import os
import tempfile
import unittest

import numpy as np
import pandas as pd
from osgeo import gdal, ogr, osr

from lidar.common import join_tables
from lidar.filling import ExtractSinks
from lidar.slicing import (
    DelineateDepressions,
    extract_levels,
    levelSet,
    obj_to_level,
    read_region_ids,
    set_image_paras,
    writeObject,
)


class TestLevelSetMinDepth(unittest.TestCase):
    """Tests for min_depth handling in levelSet and related helpers."""

    def test_shallow_depression_filtered_out(self):
        """A depression shallower than min_depth should be excluded."""
        img = np.full((10, 10), 10.2, dtype=float)
        img[3:7, 3:7] = 10.0
        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.5, interval=-0.1, resolution=1.0
        )

        level_img, dep_list = levelSet(img.copy(), 1, 0, paras)

        self.assertEqual(dep_list, [])
        self.assertTrue(np.all(level_img == 0))

    def test_deep_depression_retained(self):
        """A depression with max_depth >= min_depth should be retained."""
        img = np.full((10, 10), 11.0, dtype=float)
        img[3:7, 3:7] = 10.0
        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.5, interval=-0.2, resolution=1.0
        )

        level_img, dep_list = levelSet(img.copy(), 1, 0, paras)

        self.assertEqual(len(dep_list), 1)
        self.assertEqual(dep_list[0].id, 1)
        self.assertEqual(dep_list[0].level, 1)
        self.assertGreaterEqual(dep_list[0].maxDepth, 0.5)
        self.assertTrue(np.any(level_img == 1))

    def test_zero_min_depth_keeps_shallow_depression(self):
        """min_depth=0 preserves shallow depressions."""
        img = np.full((10, 10), 10.1, dtype=float)
        img[3:7, 3:7] = 10.0
        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.0, interval=-0.05, resolution=1.0
        )

        level_img, dep_list = levelSet(img.copy(), 1, 0, paras)

        self.assertEqual(len(dep_list), 1)
        self.assertTrue(np.any(level_img == 1))

    def test_1d_line_depression_respects_min_depth(self):
        """1D line depressions should also be filtered by min_depth."""
        line = np.array([[10.2, 10.1, 10.0, 10.1, 10.2]], dtype=float)
        shallow_paras = set_image_paras(
            no_data=9999.0, min_size=2, min_depth=0.5, interval=-0.1, resolution=1.0
        )
        level_img, dep_list = levelSet(line.copy(), 1, 0, shallow_paras)
        self.assertEqual(dep_list, [])
        self.assertTrue(np.all(level_img == 0))

        deep_paras = set_image_paras(
            no_data=9999.0, min_size=2, min_depth=0.1, interval=-0.1, resolution=1.0
        )
        level_img, dep_list = levelSet(line.copy(), 1, 0, deep_paras)
        self.assertEqual(len(dep_list), 1)
        self.assertTrue(np.all(level_img == 1))

    def test_nested_shallow_child_does_not_split_parent(self):
        """A shallow sub-basin below min_depth must not cause a spurious split."""
        img = np.full((12, 20), 12.0, dtype=float)
        img[1:11, 1:19] = 11.0
        # Deep left sub-basin (depth below saddle > 0.5)
        img[3:9, 2:8] = 10.0
        img[4:8, 4:6] = 9.0
        # Shallow right sub-basin (depth below saddle = 0.1 < 0.5)
        img[3:9, 12:18] = 10.8
        img[5:7, 14:16] = 10.7

        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.5, interval=-0.2, resolution=1.0
        )
        _, dep_list = levelSet(img.copy(), 1, 0, paras)

        self.assertEqual(len(dep_list), 1)
        self.assertEqual(dep_list[0].level, 1)
        self.assertEqual(dep_list[0].inNbrId, [])

    def test_nested_deep_children_split_parent(self):
        """Two sub-basins both meeting min_depth should split the parent."""
        img = np.full((12, 20), 12.0, dtype=float)
        img[1:11, 1:19] = 11.0
        # Deep left sub-basin
        img[3:9, 2:8] = 10.0
        img[4:8, 4:6] = 9.0
        # Deep right sub-basin
        img[3:9, 12:18] = 10.0
        img[4:8, 14:16] = 9.2

        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.5, interval=-0.2, resolution=1.0
        )
        _, dep_list = levelSet(img.copy(), 1, 0, paras)

        self.assertEqual(len(dep_list), 3)
        self.assertEqual(dep_list[0].level, 2)
        self.assertEqual(dep_list[0].inNbrId, [2, 3])
        for dep in dep_list:
            self.assertGreaterEqual(dep.maxDepth, 0.5)

    def test_mixed_shallow_and_deep_regions_preserve_uid_alignment(self):
        """Skipped shallow regions should not break obj_uid or obj_to_level."""
        shallow = np.full((8, 8), 10.1, dtype=float)
        shallow[2:6, 2:6] = 10.0

        deep = np.full((8, 8), 11.5, dtype=float)
        deep[2:6, 2:6] = 10.0

        paras = set_image_paras(
            no_data=9999.0, min_size=5, min_depth=0.5, interval=-0.2, resolution=1.0
        )
        obj_image = np.zeros((16, 8), dtype=float)
        level_image = np.zeros((16, 8), dtype=float)
        global_dep_list = []
        obj_uid = 0

        for idx, (region_img, bbox) in enumerate(
            [(shallow, (0, 0, 8, 8)), (deep, (8, 0, 16, 8))], start=1
        ):
            out_obj, dep_list = levelSet(region_img.copy(), idx, obj_uid, paras)
            global_dep_list.extend(dep_list)
            obj_uid += len(dep_list)
            level_obj = obj_to_level(out_obj, global_dep_list)
            obj_image = writeObject(obj_image, out_obj, bbox)
            level_image = writeObject(level_image, level_obj, bbox)

        self.assertEqual(len(global_dep_list), 1)
        self.assertEqual(global_dep_list[0].id, 1)
        self.assertTrue(np.all(obj_image[:8, :] == 0))
        self.assertTrue(np.any(obj_image[8:, :] == 1))
        self.assertTrue(np.any(level_image[8:, :] == 1))

    def test_extract_levels_handles_empty_level_image(self):
        """extract_levels should not crash when no depressions pass min_depth."""
        zeros = np.zeros((8, 8), dtype=float)
        result = extract_levels(
            zeros,
            zeros,
            min_size=5,
            no_data=9999.0,
            out_img_dir="",
            out_shp_dir="",
            template="",
            bool_comb=False,
        )
        self.assertTrue(result)


class TestOutputIds(unittest.TestCase):
    """IDs must match between the rasters and tables of both processing steps."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out_dir = tmp.name

    def extract_sinks(self, dem, min_size=2):
        """Writes the DEM to a file and runs the first step on it."""
        dem_path = os.path.join(self.out_dir, "input.tif")
        rows, cols = dem.shape
        ds = gdal.GetDriverByName("GTiff").Create(
            dem_path, cols, rows, 1, gdal.GDT_Float32
        )
        ds.SetGeoTransform([0, 1, 0, rows, 0, -1])
        ds.GetRasterBand(1).SetNoDataValue(-9999)
        ds.GetRasterBand(1).WriteArray(dem)
        ds = None

        return ExtractSinks(dem_path, min_size, self.out_dir, engine="richdem")

    def run_workflow(self, dem, sink_size=2, dep_size=2, use_region=False):
        """Runs both steps and returns the region raster, ID raster and table."""
        sink = self.extract_sinks(dem, sink_size)
        region_path = os.path.join(self.out_dir, "region.tif")
        kwargs = {"in_region": region_path} if use_region else {}
        dep_id_path, _ = DelineateDepressions(
            sink, dep_size, 0.5, 0.2, self.out_dir, False, **kwargs
        )
        regions = gdal.Open(region_path).ReadAsArray()
        ids = gdal.Open(dep_id_path).ReadAsArray()
        info = pd.read_csv(os.path.join(self.out_dir, "depressions_info.csv"))
        return regions, ids, info

    def assert_ids_match(self, regions, ids, info):
        """Every depression is in the raster, inside the region the table names."""
        self.assertEqual(set(np.unique(ids[ids > 0])), set(info["id"]))
        for dep_id, region_id in zip(info["id"], info["region_id"]):
            self.assertEqual(set(np.unique(regions[ids == dep_id])), {region_id})

    def test_line_depressions_keep_their_own_id(self):
        """One-cell-wide depressions must not all be written with ID 1."""
        dem = np.full((12, 12), 10.0)
        dem[2, 2:7] = [9, 8, 7, 8, 9]
        dem[5, 2:7] = [9, 8, 7, 8, 9]
        dem[7:11, 9] = [9, 8, 7, 9]

        regions, ids, info = self.run_workflow(dem)

        self.assertEqual(len(info), 3)
        self.assert_ids_match(regions, ids, info)

    def test_region_id_with_larger_min_size(self):
        """Regions skipped by min_size must not renumber the remaining ones."""
        dem = np.full((14, 14), 10.0)
        dem[2:4, 2:4] = 8.0
        dem[7:12, 7:12] = 9.0
        dem[8:11, 8:11] = 8.0

        regions, ids, info = self.run_workflow(dem, sink_size=2, dep_size=10)

        self.assertEqual(list(info["region_id"]), [2])
        self.assert_ids_match(regions, ids, info)

    def test_region_id_with_sink_below_zero(self):
        """Regions below 0 m are not delineated, but still count as regions."""
        dem = np.full((14, 14), 10.0)
        dem[2:4, 2:4] = -1.0
        dem[7:12, 7:12] = 9.0
        dem[8:11, 8:11] = 8.0

        regions, ids, info = self.run_workflow(dem)

        self.assertEqual(list(info["region_id"]), [2])
        self.assert_ids_match(regions, ids, info)

    def test_region_id_with_sink_at_zero(self):
        """With in_region, sink cells at 0 m must not change the region IDs."""
        dem = np.full((14, 20), 10.0)
        dem[2:4, 2:4] = 0.0  # missing from sink.tif
        dem[6:9, 2:13] = 9.0
        dem[7, 3:12] = 8.0
        dem[6:9, 7] = 0.0  # splits the region in sink.tif
        dem[10:13, 15:19] = 9.0
        dem[11, 16:18] = 8.0

        regions, ids, info = self.run_workflow(dem, use_region=True)

        self.assertEqual(list(info["region_id"]), [2, 2, 3])
        self.assert_ids_match(regions, ids, info)

    def test_in_region_from_another_dem(self):
        """A region raster of another DEM is refused before old output is removed."""
        dem = np.full((14, 14), 10.0)
        dem[7:12, 7:12] = 9.0
        dem[8:11, 8:11] = 8.0
        sink = self.extract_sinks(dem)
        DelineateDepressions(sink, 2, 0.5, 0.2, self.out_dir, True)
        shp_dir = os.path.join(self.out_dir, "shp-level")
        old_files = sorted(os.listdir(shp_dir))
        self.assertTrue(old_files)

        utm = osr.SpatialReference()
        utm.ImportFromProj4("+proj=utm +zone=33 +datum=WGS84 +units=m")
        same = [0, 1, 0, 14, 0, -1]
        moved = [500, 1, 0, 14, 0, -1]
        other = os.path.join(self.out_dir, "other.tif")
        for size, transform, projection in [
            (5, same, ""),
            (14, moved, ""),
            (14, same, utm.ExportToWkt()),
        ]:
            ds = gdal.GetDriverByName("GTiff").Create(other, size, size, 1)
            ds.SetGeoTransform(transform)
            ds.SetProjection(projection)
            ds = None
            with self.subTest(size=size, transform=transform, projection=projection):
                with self.assertRaises(ValueError):
                    DelineateDepressions(
                        sink, 2, 0.5, 0.2, self.out_dir, in_region=other
                    )
                self.assertEqual(sorted(os.listdir(shp_dir)), old_files)

    def test_join_tables_replaces_old_file_without_sinks(self):
        """A run without sinks must not leave the previous result in place."""
        out_shp = os.path.join(self.out_dir, "joined.shp")
        dem = np.full((14, 14), 10.0)
        dem[7:12, 7:12] = 9.0
        dem[8:11, 8:11] = 8.0

        for data, count in [(dem, 1), (np.full((14, 14), 10.0), 0)]:
            self.extract_sinks(data)
            join_tables(
                os.path.join(self.out_dir, "regions.shp"),
                os.path.join(self.out_dir, "regions_info.csv"),
                out_shp,
            )
            ds = ogr.Open(out_shp)
            self.assertEqual(ds.GetLayer().GetFeatureCount(), count)
            ds = None

    def test_sink_with_positive_no_data(self):
        """No-data cells must not be delineated, whatever their value is."""
        dem = np.full((14, 14), 10.0)
        dem[2:6, 2:6] = 9.0
        dem[3:5, 3:5] = 8.0
        dem[8:12, 8:12] = 9.0
        dem[9:11, 9:11] = 8.0
        sink = self.extract_sinks(dem)
        ds = gdal.Open(sink, gdal.GA_Update)
        band = ds.GetRasterBand(1)
        data = band.ReadAsArray()
        data[data == 0] = 9999
        band.WriteArray(data)
        band.SetNoDataValue(9999)
        band = ds = None

        DelineateDepressions(sink, 2, 0.5, 0.2, self.out_dir)

        info = pd.read_csv(os.path.join(self.out_dir, "depressions_info.csv"))
        self.assertEqual(list(info["region_id"]), [1, 2])
        self.assertEqual(list(info["count"]), [16, 16])

    def test_sink_image_without_sinks(self):
        """A sink image without any sink must give empty results."""
        for no_data in [0, 9999, -9999]:
            with self.subTest(no_data=no_data):
                sink = os.path.join(self.out_dir, "empty.tif")
                ds = gdal.GetDriverByName("GTiff").Create(
                    sink, 14, 14, 1, gdal.GDT_Float32
                )
                ds.SetGeoTransform([0, 1, 0, 14, 0, -1])
                ds.GetRasterBand(1).SetNoDataValue(no_data)
                ds.GetRasterBand(1).Fill(no_data)
                ds = None

                dep_id_path, level_path = DelineateDepressions(
                    sink, 2, 0.5, 0.2, self.out_dir, True
                )

                for path in [dep_id_path, level_path]:
                    self.assertFalse(gdal.Open(path).ReadAsArray().any())
                info = pd.read_csv(os.path.join(self.out_dir, "depressions_info.csv"))
                self.assertEqual(len(info), 0)
                ds = ogr.Open(os.path.join(self.out_dir, "depressions.shp"))
                self.assertEqual(ds.GetLayer().GetFeatureCount(), 0)
                ds = None
                self.assertFalse(
                    os.path.exists(os.path.join(self.out_dir, "img-level"))
                )

    def test_grid_check_with_large_coordinates(self):
        """A shift of one small cell must be found far away from the origin."""
        paths = []
        for shift in [0, 0.01, 1e-7]:
            paths.append(os.path.join(self.out_dir, "grid{}.tif".format(len(paths))))
            ds = gdal.GetDriverByName("GTiff").Create(paths[-1], 14, 14, 1)
            ds.SetGeoTransform([20000000 + shift, 0.01, 0, 10000000, 0, -0.01])
            ds = None
        sink, moved, rounded = paths

        with self.assertRaises(ValueError):
            read_region_ids(moved, sink)
        self.assertEqual(read_region_ids(rounded, sink).shape, (14, 14))

    def test_nan_cells_are_not_a_region(self):
        """NaN cells must not be counted as a sink region."""
        dem = np.full((14, 14), 10.0)
        dem[:4, :4] = np.nan
        dem[7:12, 7:12] = 9.0
        dem[8:11, 8:11] = 8.0

        regions, ids, info = self.run_workflow(dem)

        table = pd.read_csv(os.path.join(self.out_dir, "regions_info.csv"))
        self.assertEqual(list(table["region_id"]), [1])
        self.assert_ids_match(regions, ids, info)


if __name__ == "__main__":
    unittest.main()
