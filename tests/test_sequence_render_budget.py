"""Wide/high-DPI sequence reading cannot allocate an unbounded pixmap cache."""
import unittest,copy
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from ui.sequence_viewer import SequenceViewer,MAX_SEQUENCE_CACHE_BYTES,MAX_LINE_IMAGE_BYTES


class SequenceRenderBudgetTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def viewer(self,n=12000):
        v=SequenceViewer();v.resize(1100,700);v.set_sequence(Sequence(name='Generated render workload',seq=('ACGT'*((n+3)//4))[:n]))
        v.show();QTest.qWait(80);self.addCleanup(self.dispose,v);return v,v.canvas()

    def test_large_font_wide_six_frame_lines_paint_without_large_cached_images(self):
        v,c=self.viewer();v.select_range(100,140);selected=v.get_selected_ranges();before=copy.deepcopy(v.sequence.to_dict())
        c.set_line_width(1000);c.set_font_size(24);v._set_translation_frames((1,2,3,-1,-2,-3))
        with patch.object(c,'_render_line',wraps=c._render_line) as render:
            image=c.viewport().grab();self.assertFalse(image.isNull())
            for call in render.call_args_list:
                line,width=call.args;dpr=c.devicePixelRatioF()
                self.assertLessEqual(int(width*dpr)*int(c.line_geometry(line).height*dpr)*4,MAX_LINE_IMAGE_BYTES)
        self.assertTrue(all(pm.width()*pm.height()*4<=MAX_LINE_IMAGE_BYTES for pm in c._cache.values()))
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.sequence.to_dict(),before)

    def test_browsing_many_lines_keeps_cache_under_a_byte_budget(self):
        v,c=self.viewer(160000);c.set_line_width(100);v.select_range(100,140);selected=v.get_selected_ranges()
        for base in range(0,120000,1000):
            c.scroll_overview_to(base);c.viewport().repaint();self.app.processEvents()
        size=sum(pm.width()*pm.height()*4 for pm in c._cache.values())
        self.assertLessEqual(size,MAX_SEQUENCE_CACHE_BYTES);self.assertTrue(c._cache)
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(len(v.sequence),160000)
