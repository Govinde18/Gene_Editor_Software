"""Sequence toolbars repaint their background after visible and hidden changes."""
import copy,unittest
from PySide6.QtWidgets import QApplication,QWidget
from core.sequence import Sequence
from ui.sequence_viewer import SequenceViewer
from ui import theme

class SequenceToolbarThemeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):self.original=theme.is_dark();self.addCleanup(theme.set_dark,self.original)
    def viewer(self):
        theme.set_dark(True);viewer=SequenceViewer();viewer.resize(950,650);source=Sequence(seq='ACGT'*30);viewer.set_sequence(source)
        self.addCleanup(viewer.deleteLater);self.addCleanup(viewer.close);return viewer,source
    def assert_bars(self,viewer):
        for name in ('sequenceToolbar','seqToolbar'):
            bar=viewer.findChild(QWidget,name);color=bar.grab().toImage().pixelColor(2,1).name()
            self.assertEqual(color,theme.c('toolbar_bg'),name)
    def test_switch_before_first_show_paints_current_theme_and_preserves_dna(self):
        viewer,source=self.viewer();before=copy.deepcopy(source.to_dict());theme.set_dark(False);viewer.show();self.app.processEvents()
        self.assert_bars(viewer);self.assertEqual(source.to_dict(),before)
    def test_visible_and_hidden_repeated_switches_keep_both_toolbars_current(self):
        viewer,source=self.viewer();before=copy.deepcopy(source.to_dict());viewer.show();self.app.processEvents()
        for visible,dark in ((True,False),(False,True),(False,False),(True,True)):
            viewer.setVisible(visible);theme.set_dark(dark);viewer.show();self.app.processEvents();self.assert_bars(viewer)
        self.assertEqual(source.to_dict(),before)
