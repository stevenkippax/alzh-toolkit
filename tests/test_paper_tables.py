import unittest

from alzh.sources.paper_tables import extract


class PaperTablesTest(unittest.TestCase):
    def sample(self):
        return b'''<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta>
            <article-id pub-id-type="pmcid">PMC9729101</article-id>
            <article-id pub-id-type="doi">10.1038/s41588-022-01208-7</article-id>
            <title-group><article-title>Example table</article-title></title-group>
            <contrib-group><contrib contrib-type="author"><name><surname>A</surname><given-names>B</given-names>
            </name></contrib></contrib-group><permissions><license xlink:href="https://creativecommons.org/licenses/by/4.0/"/>
            </permissions><pub-date><day>21</day><month>11</month><year>2022</year></pub-date></article-meta></front>
            <body><p>Unrelated narrative</p><table-wrap id="t1"><label>Table 1</label><caption><p>Measurements</p></caption>
            <table><thead><tr><th rowspan="2">Gene</th><th colspan="2">Measure (pg/mL)</th></tr>
            <tr><th>Current</th><th>Prior</th></tr></thead><tbody><tr><td><italic>ABCA1</italic></td>
            <td>0.2<sup>a</sup></td><td></td></tr></tbody></table><table-wrap-foot><fn id="a"><p>Assay A</p></fn>
            </table-wrap-foot></table-wrap></body></article>'''

    def test_table_licence_rows_and_markup(self):
        tables, rows = extract(self.sample(), "PMC9729101", "2026-11-27")
        self.assertEqual(tables[0]["attribution"], "B A")
        self.assertIn("Assay A", tables[0]["table_xml"])
        self.assertNotIn("Unrelated", tables[0]["table_xml"])
        self.assertEqual(rows[0]["cells_json"][0]["rowspan"], 2)
        self.assertEqual(rows[0]["cells_json"][1]["colspan"], 2)
        self.assertEqual(rows[1]["inherited_json"][0]["text"], "Gene")
        self.assertEqual(rows[1]["cells_json"][0]["column"], 2)
        self.assertEqual(rows[-1]["cells_json"][2]["text"], "")
        self.assertIn("abca1", rows[-1]["search_text"])
        self.assertEqual(tables[0]["publication_date"], "2022-11-21")

    def test_article_and_table_rights(self):
        with self.assertRaises(ValueError):
            extract(self.sample().replace(b"licenses/by/", b"licenses/by-nc/"), "PMC9729101", "2026-11-27")
        with self.assertRaises(ValueError):
            extract(self.sample().replace(b"<caption>", b"<caption>Reproduced with permission. "), "PMC9729101", "2026-11-27")
