"""Regression tests for legacy and extended PDB template identifiers."""
import unittest
from alphafold.data import parsers, templates


class ExtendedPdbIdTest(unittest.TestCase):
    def _hit(self, name):
        return parsers.TemplateHit(0, name, 3, None, "ACD", "ACD", [0, 1, 2], [0, 1, 2])

    def test_hit_identifier(self):
        for name, expected in (
            ("101M_A", ("101m", "A")),
            ("101m_AB. description", ("101m", "AB.")),
            ("pdb_0000101m_A", ("pdb_0000101m", "A")),
            ("PDB_1000AXYZ_B", ("pdb_1000axyz", "B")),
            ("pdb_1000axyy_B", ("pdb_1000axyy", "B")),
        ):
            with self.subTest(name=name):
                self.assertEqual(templates._get_pdb_id_and_chain(self._hit(name)), expected)

    def test_bad_ids(self):
        for name in ("pdb_000101m_A", "pdb_0000101mm_A", "101m", "pdb_0000101m_"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                templates._get_pdb_id_and_chain(self._hit(name))

    def test_hmmsearch_metadata(self):
        for pdb_id in ("101m", "pdb_0000101m", "pdb_1000axyz", "pdb_1000axyy"):
            with self.subTest(pdb_id=pdb_id):
                desc = f"{pdb_id}_A/1-3 [subseq from] mol:protein length:3"
                metadata = parsers._parse_hmmsearch_description(desc)
                self.assertEqual((metadata.pdb_id, metadata.chain), (pdb_id, "A"))
                hits = parsers.parse_hmmsearch_a3m("ACD", f">query\nACD\n>{desc}\nACD\n")
                self.assertEqual(len(hits), 1)
                self.assertEqual(templates._get_pdb_id_and_chain(hits[0]), (pdb_id, "A"))
