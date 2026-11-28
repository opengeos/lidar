#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Unit tests for level-set slicing and min_depth filtering."""

import unittest

import numpy as np

from lidar.slicing import (
    extract_levels,
    levelSet,
    obj_to_level,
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


if __name__ == "__main__":
    unittest.main()
