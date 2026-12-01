# -*- coding: utf-8 -*-
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from proteval.pdb import parse_pdb
from proteval.metrics import common_ca, gdt_ha, gdt_ts, lddt, rmsd, tm_score
from proteval.superposition import superimpose

HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(HERE, "..", "examples", "1CRN.pdb")


class TestSuperposition(unittest.TestCase):
    def test_identity_superposition(self):
        rng = np.random.default_rng(0)
        pts = rng.normal(size=(20, 3))
        aligned = superimpose(pts, pts)
        self.assertLess(np.abs(aligned - pts).max(), 1e-8)

    def test_known_rotation(self):
        rng = np.random.default_rng(1)
        pts = rng.normal(size=(10, 3))
        theta = np.pi / 2
        R = np.array([
            [np.cos(theta), -np.sin(theta), 0],
            [np.sin(theta), np.cos(theta), 0],
            [0, 0, 1],
        ])
        moved = (pts - pts.mean(0)) @ R.T + pts.mean(0) + np.array([1.0, 2.0, 3.0])
        aligned = superimpose(moved, pts)
        self.assertLess(np.abs(aligned - pts).max(), 1e-8)


class TestMetrics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = parse_pdb(PDB)

    def test_common_residues(self):
        ref, mod = common_ca(self.ref, self.ref)
        self.assertEqual(len(ref), 46)

    def test_self_metrics_are_identity(self):
        ref, mod = common_ca(self.ref, self.ref)
        self.assertAlmostEqual(rmsd(ref, mod), 0.0, places=6)
        tm, _ = tm_score(ref, mod)
        self.assertAlmostEqual(tm, 1.0, places=4)
        self.assertAlmostEqual(gdt_ts(ref, mod), 1.0, places=6)
        self.assertAlmostEqual(gdt_ha(ref, mod), 1.0, places=6)
        self.assertAlmostEqual(lddt(ref, mod), 1.0, places=6)

    def test_noisy_structure_degrades(self):
        ref, mod = common_ca(self.ref, self.ref)
        rng = np.random.default_rng(42)
        noisy = mod + rng.normal(0.0, 2.0, size=mod.shape)
        self.assertGreater(rmsd(ref, noisy), 1.0)
        tm, _ = tm_score(ref, noisy)
        self.assertLess(tm, 1.0)
        self.assertLess(gdt_ts(ref, noisy), 1.0)
        self.assertLess(lddt(ref, noisy), 1.0)
        self.assertGreaterEqual(lddt(ref, noisy), 0.0)


if __name__ == "__main__":
    unittest.main()
