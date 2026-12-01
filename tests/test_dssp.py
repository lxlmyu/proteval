# -*- coding: utf-8 -*-
import os
import sys
import unittest
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from proteval.pdb import parse_pdb
from proteval.dssp import assign_secondary_structure
from proteval.ramachandran import ramachandran_angles

HERE = os.path.dirname(os.path.abspath(__file__))
PDB = os.path.join(HERE, "..", "examples", "1CRN.pdb")


class TestSecondaryStructure(unittest.TestCase):
    def test_assignment_length(self):
        s = parse_pdb(PDB)
        ss, seq = assign_secondary_structure(s)
        self.assertEqual(len(ss), 46)
        self.assertEqual(len(seq), 46)

    def test_crambin_has_helix_and_strand(self):
        # 牛 crambin 含有两个 α 螺旋与一个小的反平行 β 折叠
        s = parse_pdb(PDB)
        ss, _ = assign_secondary_structure(s)
        c = Counter(ss)
        self.assertGreater(c["H"], 0, "应检出 α 螺旋")
        self.assertGreater(c["E"], 0, "应检出 β 折叠")


class TestRamachandran(unittest.TestCase):
    def test_angle_ranges(self):
        s = parse_pdb(PDB)
        phis, psis = ramachandran_angles(s)
        self.assertEqual(len(phis), 46)
        self.assertEqual(len(psis), 46)
        for angles in (phis, psis):
            for a in angles:
                if a is not None:
                    self.assertGreaterEqual(a, -180.0)
                    self.assertLessEqual(a, 180.0)
        # 首残基无 φ，末残基无 ψ
        self.assertIsNone(phis[0])
        self.assertIsNone(psis[-1])


if __name__ == "__main__":
    unittest.main()
