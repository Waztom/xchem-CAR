"""PubChem wrapper unit tests with an isolated external-service boundary.

CI must verify our lookup and extraction behaviour without depending on
PubChem availability, rate limits, or changes to its live compound records.
"""
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch
from urllib.error import HTTPError

from backend.pubchem_utils import get_chemical_name, get_pubchem_cas, get_pubchem_compound


class PubChemFunctionsTestCase(TestCase):
    def setUp(self) -> None:
        self.inchikey = "YZDFADGMVOSVIX-UHFFFAOYSA-N"
        self.iupac_name = "2-(4-bromo-2,3,6,7-tetrahydrofuro[2,3-f][1]benzofuran-8-yl)ethanamine"
        self.compound = SimpleNamespace(
            cid=10265873,
            iupac_name=self.iupac_name,
            synonyms=[self.iupac_name, "178557-21-6"],
        )
        lookup = patch("backend.pubchem_utils.pcp.get_compounds", return_value=[self.compound])
        self.lookup = lookup.start()
        self.addCleanup(lookup.stop)

    def test_get_pubchem_compound(self):
        compound = get_pubchem_compound(inchikey=self.inchikey)
        self.assertIs(compound, self.compound)
        self.assertEqual(compound.cid, 10265873)
        self.lookup.assert_called_once_with(self.inchikey, "inchikey")

    def test_get_pubchem_compound_fail(self):
        self.lookup.return_value = []
        self.assertIsNone(get_pubchem_compound(inchikey="OT chemistry is possible"))
        self.lookup.assert_called_once_with("OT chemistry is possible", "inchikey")

    def test_get_pubchem_cas(self):
        self.assertEqual(get_pubchem_cas(compound=self.compound), "178557-21-6")
        self.lookup.assert_not_called()

    def test_get_chemical_name(self):
        self.assertEqual(get_chemical_name(inchikey=self.inchikey), self.iupac_name)
        self.lookup.assert_called_once_with(self.inchikey, "inchikey")

    def test_get_chemical_name_fail(self):
        self.lookup.return_value = []
        self.assertIsNone(get_chemical_name(inchikey="OT chemistry is possible"))
        self.lookup.assert_called_once_with("OT chemistry is possible", "inchikey")

    def test_get_pubchem_cas_fail(self):
        self.assertIsNone(get_pubchem_cas(compound=None))
        self.lookup.assert_not_called()

    def test_pubchem_service_unavailable_is_handled(self):
        self.lookup.side_effect = HTTPError(
            "https://pubchem.ncbi.nlm.nih.gov/", 503, "PUGREST.ServerBusy", None, None,
        )
        for lookup in [get_pubchem_compound, get_chemical_name]:
            with self.subTest(function=lookup.__name__):
                self.assertIsNone(lookup(inchikey=self.inchikey))

    def test_compound_without_cid_is_not_a_match(self):
        self.compound.cid = None
        self.assertIsNone(get_pubchem_compound(inchikey=self.inchikey))

    def test_compound_without_iupac_name_returns_none(self):
        self.compound.iupac_name = None
        self.assertIsNone(get_chemical_name(inchikey=self.inchikey))

    def test_missing_or_unmatched_synonyms_return_no_cas(self):
        for synonyms in [None, [], ["Example compound", "CHEBI:1234"]]:
            with self.subTest(synonyms=synonyms):
                self.compound.synonyms = synonyms
                self.assertIsNone(get_pubchem_cas(compound=self.compound))
        self.lookup.assert_not_called()
