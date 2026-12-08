"""A delayed animation clock must not leave an old sequence marker visible."""
import unittest
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from ui.sequence_viewer import SequenceViewer
from ui import motion

class FlashDeadlineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def test_delayed_animation_clock_expires_hint_without_changing_selection(self):
        original=motion.reduced();self.addCleanup(motion.set_reduced,original);motion.set_reduced(False)
        viewer=SequenceViewer();self.addCleanup(viewer.deleteLater);self.addCleanup(viewer.close)
        source=Sequence(seq='ACGT'*80);viewer.set_sequence(source);canvas=viewer.canvas();canvas.select_range(10,25)
        canvas.flash_position(12)
        # Model a frame clock that stops advancing (hidden or busy view), while
        # events can still dispatch. A transient navigation marker has a deadline.
        canvas._flash_animation.pause();QTest.qWait(500)
        self.assertIsNone(canvas._flash);self.assertEqual(canvas.selected_ranges(),[(10,25)])
        self.assertEqual(source.seq,'ACGT'*80)
