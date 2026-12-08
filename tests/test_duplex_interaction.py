"""Primer evidence remains literal when navigating and copying its display."""
import copy
import unittest
from unittest.mock import patch, Mock
from PySide6.QtCore import Qt, QPoint
from PySide6.QtGui import QFontMetrics
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.primers import Primer, reverse_complement
from core.primer_duplex import primer_duplex
from ui.primer_duplex_view import PrimerDuplexView
import ui.theme as theme


class DuplexInteractionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def view(self, reverse=False, long=False):
        dna='ACGTTGCAAGTCCTGA'*(20 if long else 1)
        source=Sequence(seq=reverse_complement(dna) if reverse else dna,topology='linear')
        primer=Primer(sequence='TTGG'+dna,start=0,end=len(dna),strand=-1 if reverse else 1)
        before=copy.deepcopy(source.to_dict())
        view=PrimerDuplexView();view.resize(300,150)
        view.set_bases(primer_duplex(source,primer));view.show();view.setFocus();self.app.processEvents()
        self.addCleanup(view.deleteLater);self.addCleanup(view.close)
        return view,source,before

    def test_click_shift_and_copy_include_raised_extension(self):
        view,source,before=self.view()
        width=QFontMetrics(theme.mono_font(10)).horizontalAdvance('G')
        QTest.mouseClick(view.viewport(),Qt.LeftButton,pos=QPoint(46+width//2,12))
        for _ in range(4):QTest.keyClick(view,Qt.Key_Right,Qt.ShiftModifier)
        self.assertEqual(view.selected_text(),'TTGGA')
        clipboard=Mock()
        with patch('ui.primer_duplex_view.QApplication.clipboard',return_value=clipboard):
            QTest.keyClick(view,Qt.Key_C,Qt.ControlModifier)
        clipboard.setText.assert_called_once_with('TTGGA')
        self.assertEqual(source.to_dict(),before)

    def test_reverse_template_copy_stays_in_ordered_oligo_orientation(self):
        view,source,before=self.view(reverse=True)
        QTest.keyClick(view,Qt.Key_A,Qt.ControlModifier)
        self.assertEqual(view.selected_text(),'TTGGACGTTGCAAGTCCTGA')
        self.assertEqual([b.position for b in view.bases[4:]],list(range(15,-1,-1)))
        self.assertEqual(source.to_dict(),before)

    def test_keyboard_reveals_last_base_and_reset_clears_selection(self):
        view,source,before=self.view(long=True)
        QTest.keyClick(view,Qt.Key_End)
        self.assertGreater(view.horizontalScrollBar().value(),0)
        self.assertEqual(view.selected_text(),'A')
        QTest.keyClick(view,Qt.Key_Home,Qt.ShiftModifier)
        self.assertEqual(len(view.selected_text()),324)
        self.assertEqual(view.horizontalScrollBar().value(),46)
        QTest.keyClick(view,Qt.Key_Escape)
        self.assertEqual(view.selected_text(),'')
        view.set_bases(view.bases[:4])
        self.assertEqual(view.selected_text(),'');self.assertEqual(view.horizontalScrollBar().value(),0)
        self.assertEqual(source.to_dict(),before)

    def test_empty_preview_ignores_navigation_and_copy(self):
        view,_,_=self.view();view.set_bases(())
        clipboard=Mock()
        with patch('ui.primer_duplex_view.QApplication.clipboard',return_value=clipboard):
            for key in (Qt.Key_End,Qt.Key_Right):QTest.keyClick(view,key)
            QTest.keyClick(view,Qt.Key_A,Qt.ControlModifier)
            QTest.keyClick(view,Qt.Key_C,Qt.ControlModifier)
        clipboard.setText.assert_not_called();self.assertEqual(view.selected_text(),'')

    def test_parent_copy_and_select_all_shortcuts_do_not_intercept(self):
        from PySide6.QtGui import QAction,QKeySequence
        from PySide6.QtWidgets import QWidget,QVBoxLayout
        root=QWidget();layout=QVBoxLayout(root)
        view,_,_=self.view();layout.addWidget(view)
        self.addCleanup(root.close)
        self.addCleanup(lambda:view.setParent(None))
        fallthrough=[]
        for shortcut in (QKeySequence.Copy,QKeySequence.SelectAll):
            action=QAction(root);action.setShortcut(shortcut);action.triggered.connect(lambda:fallthrough.append(True));root.addAction(action)
        root.show();root.activateWindow();view.setFocus();self.app.processEvents()
        clipboard=Mock()
        with patch('ui.primer_duplex_view.QApplication.clipboard',return_value=clipboard):
            QTest.keyClick(view,Qt.Key_A,Qt.ControlModifier)
            QTest.keyClick(view,Qt.Key_C,Qt.ControlModifier)
        self.assertFalse(fallthrough)
        clipboard.setText.assert_called_once_with('TTGGACGTTGCAAGTCCTGA')
