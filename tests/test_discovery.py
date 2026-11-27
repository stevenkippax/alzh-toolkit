import unittest

from alzh.sources.discovery import _brain, _collections, _doi


class StudyDiscovery(unittest.TestCase):
    def test_exact_ids_and_tissue_material(self):
        dataset = {
            "organism": [{"ontology_term_id": "NCBITaxon:9606"}],
            "disease": [{"ontology_term_id": "MONDO:0004975"}, {"ontology_term_id": "MONDO:0005180"}],
            "tissue": [{"label": "substantia nigra", "tissue_type": "tissue"}],
            "collection_id": "abc", "collection_name": "Two-disease study",
            "collection_doi": "https://doi.org/10.1234/Test", "dataset_id": "d",
        }
        groups = _collections([dataset, dataset, {**dataset,"dataset_id":"d2"}])
        self.assertEqual(len(groups), 2)
        self.assertEqual(groups["abc", "Alzheimer disease"]["datasets"], {"d", "d2"})
        self.assertEqual(_doi("DOI: 10.1234/Test"), "10.1234/test")
        organoid = {**dataset, "tissue": [{"label": "brain", "tissue_type": "organoid"}]}
        self.assertFalse(_collections([organoid]))

    def test_relevant_brain_regions_and_excluded_models(self):
        self.assertTrue(_brain("BA46"))
        self.assertTrue(_brain("substantia nigra pars compacta"))
        for t in ("hippocampus (mouse graft)", "iPSC-derived midbrain", "adrenal cortex", "blood", None):
            self.assertFalse(_brain(t))
