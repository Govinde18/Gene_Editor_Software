"""Display copies refresh separately from reaction-input validation."""
import os,unittest,copy
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.cloning_preview import CloningPreview

class CloningDisplayRefreshTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def preview(self):
        source=Sequence(seq='ACGT'*25,topology='circular',features=[Feature(name='Source feature',start=10,end=30)],primers=[Primer(name='Source primer',sequence='ACGT'*5,start=40,end=60)])
        p=CloningPreview();p.map.set_sequence(source);p.sync_source();p.views.setCurrentIndex(1);self.app.processEvents();self.addCleanup(p.close);return p,source
    def test_colors_and_hybridization_settings_refresh_existing_read_only_sequence(self):
        p,s=self.preview();s.dna_colors=[dict(start=2,end=8,strand=0,color='#ff0000')];s.history_colors=[dict(start=8,end=10,strand=0,color='#008800')];s.hybridization=dict(s.hybridization,enabled=True)
        p.sync_source();self.app.processEvents()
        self.assertEqual(p.viewer.sequence.dna_colors,s.dna_colors);self.assertEqual(p.viewer.sequence.history_colors,s.history_colors)
        self.assertTrue(p.viewer.sequence.hybridization['enabled']);self.assertIsNone(p.viewer.core)
    def test_identical_replacement_record_refreshes_annotation_identity(self):
        p,s=self.preview();replacement=Sequence.from_dict(s.to_dict());p.map.set_sequence(replacement);p.sync_source()
        self.assertIs(p._feature_records[0],replacement.features[0]);self.assertIs(p._primer_records[0],replacement.primers[0])
        self.assertIsNot(p._feature_records[0],s.features[0])
    def test_view_only_color_edit_preserves_product_and_updates_preview(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        from tests.test_cloning_interface import dna
        c=CoreEngine();c.set_sequence(Sequence(seq=dna(),topology='circular'));panel=CloningPanel(c);self.addCleanup(panel.close);g=panel._gibson;g._insert.text.setPlainText(dna(367,120));g._workflow.preview()
        product=g._workflow._product;preview=g._workflow.previews[0];preview.views.setCurrentIndex(1);self.app.processEvents()
        c._change('color','Changed display color',lambda s:s.dna_colors.append(dict(start=4,end=12,strand=0,color='#ff0000')))
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
        self.assertEqual(preview.viewer.sequence.dna_colors,c.sequence.dna_colors)

if __name__=='__main__':unittest.main()
