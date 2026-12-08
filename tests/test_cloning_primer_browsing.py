"""Read-only cloning primer lists retain source identity through sorting/filtering."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.primers import Primer
from ui.cloning_preview import CloningPreview

class CloningPrimerBrowsingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def preview(self):
        p=CloningPreview(coordinate_input=False);p.resize(850,650)
        seq=Sequence(seq='ACGT'*25,topology='circular',primers=[Primer(name='Zulu',sequence='ACGTACGTACGT',start=92,end=104,strand=-1),Primer(name='Alpha',sequence='ACGT'*5,start=10,end=30)])
        p.map.set_sequence(seq);p.sync_source();p.show();self.app.processEvents();self.addCleanup(p.close);return p,seq
    def row(self,p,name):return next(r for r in range(p.primers.rowCount()) if p.primers.item(r,0).text()==name)
    def test_sort_filter_and_selection_follow_original_record_and_origin(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());p.primers.sortItems(2,Qt.AscendingOrder);self.app.processEvents()
        row=self.row(p,'Zulu');self.assertIs(p._primer_record(row),s.primers[0]);p._primer_row(row,0)
        self.assertEqual([tuple(r) for r in p.map._selection_parts],[(92,100),(0,4)])
        p.views.setCurrentIndex(1);self.app.processEvents();self.assertEqual(p.viewer.get_selected_text(),s.seq[92:]+s.seq[:4])
        self.assertEqual(s.to_dict(),before)
    def test_filter_is_reapplied_after_numeric_sort(self):
        p,s=self.preview();p.primer_filter.setText('Zulu acgt');p.primers.sortItems(2,Qt.DescendingOrder);self.app.processEvents()
        visible=[r for r in range(2) if not p.primers.isRowHidden(r)]
        self.assertEqual(len(visible),1);self.assertIs(p._primer_record(visible[0]),s.primers[0]);self.assertEqual(p.primer_count.text(),'1 of 2')
    def test_double_click_details_and_changed_source_guard(self):
        from ui.annotation_inspector import AnnotationInspector
        p,s=self.preview();seen=[];row=self.row(p,'Zulu')
        with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.reference_text) or 0):p._inspect_primer_row(row,0)
        self.assertEqual(seen,[s.seq[92:]+s.seq[:4]])
        s.primers[0].start=40;s.primers[0].end=52
        with patch.object(AnnotationInspector,'exec') as opened:p._inspect_primer_row(row,0);opened.assert_not_called()
        self.assertIn('Source changed',p.notice.text())
    def test_filtering_does_not_invalidate_assembly_preview(self):
        from tests.test_cloning_interface import dna
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        c=CoreEngine();c.set_sequence(Sequence(seq=dna(),topology='circular',primers=[Primer(name='Generated primer',sequence=dna()[20:40],start=20,end=40)]))
        panel=CloningPanel(c);self.addCleanup(panel.close);g=panel._gibson;g._insert.text.setPlainText(dna(44,100));g._workflow.preview()
        self.assertTrue(g._workflow.assemble_button.isEnabled());product=g._workflow._product
        preview=g._workflow.previews[0];preview.primer_filter.setText('absent')
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow.assemble_button.isEnabled())
        preview.primer_filter.clear();preview._primer_row(0,0)
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow.assemble_button.isEnabled())

if __name__=='__main__':unittest.main()
