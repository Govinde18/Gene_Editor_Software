"""Scrolling does not edit molecular settings until a field is focused."""
import copy,unittest
from PySide6.QtCore import Qt,QPoint,QPointF
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import QApplication,QScrollArea,QWidget,QVBoxLayout,QSpinBox,QDoubleSpinBox,QComboBox,QLineEdit
from PySide6.QtTest import QTest
from ui.form_wheel_guard import protect_form_wheels


def wheel(widget,delta=-120):
    point=widget.rect().center()
    event=QWheelEvent(QPointF(point),QPointF(widget.mapToGlobal(point)),QPoint(),QPoint(0,delta),Qt.NoButton,Qt.NoModifier,Qt.NoScrollPhase,False)
    QApplication.sendEvent(widget,event)
    QApplication.processEvents()


class FormWheelGuardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def form(self):
        root=QScrollArea();body=QWidget();layout=QVBoxLayout(body)
        edit=QLineEdit();spin=QSpinBox();spin.setRange(0,100);spin.setValue(20)
        decimal=QDoubleSpinBox();decimal.setValue(60.)
        combo=QComboBox();combo.addItems(['First','Second','Third'])
        for control in (edit,spin,decimal,combo):layout.addWidget(control)
        layout.addStretch();body.setMinimumHeight(1800)
        root.setWidgetResizable(True);root.setWidget(body);root.resize(400,250)
        protect_form_wheels(body);root.show();root.activateWindow();edit.setFocus();self.app.processEvents()
        self.addCleanup(root.deleteLater);self.addCleanup(root.close)
        return root,edit,spin,decimal,combo

    def test_unfocused_spin_and_choices_stay_unchanged(self):
        root,edit,spin,decimal,combo=self.form()
        for control in (spin,decimal,combo):
            self.assertFalse(control.hasFocus());wheel(control)
        self.assertEqual((spin.value(),decimal.value(),combo.currentIndex()),(20,60.,0))
        self.assertTrue(edit.hasFocus())

    def test_focused_fields_keep_wheel_and_keyboard_editing(self):
        root,_,spin,decimal,combo=self.form()
        for control in (spin,decimal,combo):
            root.ensureWidgetVisible(control);control.setFocus();self.app.processEvents();self.assertTrue(control.hasFocus())
            wheel(control)
        self.assertEqual((spin.value(),decimal.value(),combo.currentIndex()),(19,59.,1))
        spin.setFocus();QTest.keyClick(spin,Qt.Key_Up);self.assertEqual(spin.value(),20)

    def test_wheel_passes_to_parent_scroll_area(self):
        root,_,spin,_,_=self.form()
        self.assertEqual(root.verticalScrollBar().value(),0)
        wheel(spin)
        self.assertGreater(root.verticalScrollBar().value(),0)
        self.assertEqual(spin.value(),20)

    def test_repeated_installation_keeps_one_guard_and_existing_control(self):
        root,_,spin,_,_=self.form();guard=spin._gge_wheel_guard
        protect_form_wheels(root.widget());self.assertIs(spin._gge_wheel_guard,guard)
        self.assertEqual(spin.focusPolicy(),Qt.StrongFocus)


class CloningFormWheelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def panel(self):
        from core.engine import CoreEngine
        from core.sequence import Sequence
        from tests.test_cloning_interface import dna
        from ui.cloning_panel import CloningPanel
        core=CoreEngine();core.set_sequence(Sequence(seq=dna(),topology='circular'))
        panel=CloningPanel(core);panel.resize(1200,750);panel.show();self.app.processEvents()
        self.addCleanup(panel.deleteLater);self.addCleanup(panel.close)
        return core,panel

    def test_unfocused_overlap_wheel_preserves_ready_product_and_source(self):
        from tests.test_cloning_interface import dna
        core,panel=self.panel();g=panel._gibson;g._insert.text.setPlainText(dna(351,130));g._workflow.preview()
        product=g._workflow._product;before=copy.deepcopy(core.sequence.to_dict());g._workflow.name.setFocus();self.app.processEvents()
        self.assertIsNotNone(product);self.assertFalse(g._overlap.hasFocus());wheel(g._overlap)
        self.assertEqual(g._overlap.value(),20);self.assertIs(g._workflow._product,product)
        self.assertTrue(g._workflow.assemble_button.isEnabled());self.assertEqual(core.sequence.to_dict(),before)
        g._overlap.setFocus();self.app.processEvents();wheel(g._overlap)
        self.assertEqual(g._overlap.value(),19);self.assertIsNone(g._workflow._product)

    def test_draft_junction_and_tm_fields_are_guarded_without_changing_owner(self):
        from ui.homology_options_dialog import HomologyOptionsDialog
        _,panel=self.panel();owner=panel._gibson;dialog=HomologyOptionsDialog(owner)
        self.addCleanup(dialog.deleteLater);self.addCleanup(dialog.close)
        dialog.custom_lengths.setChecked(True);dialog.show();dialog.activateWindow();dialog.choose.setFocus();self.app.processEvents()
        before=dialog.values();wheel(dialog.controls['_tm']);wheel(dialog.junctions.cellWidget(0,1))
        self.assertEqual(dialog.values(),before);self.assertEqual(owner._tm.value(),60.)

    def test_unfocused_method_selector_does_not_switch_cloning_modules(self):
        _,panel=self.panel();g=panel._gibson;g._workflow.name.setFocus();self.app.processEvents()
        self.assertFalse(panel._method_choice.hasFocus());wheel(panel._method_choice)
        self.assertEqual(panel._tabs.currentIndex(),0);self.assertEqual(panel._method_choice.currentIndex(),0)
        panel._method_choice.setFocus();self.app.processEvents();wheel(panel._method_choice)
        self.assertEqual(panel._tabs.currentIndex(),1)
