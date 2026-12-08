"""Actual checked/mixed marks and numeric step arrows remain visible in both themes."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout,QCheckBox,QRadioButton,QSpinBox,QStyle,QStyleOptionButton,QStyleOptionSpinBox
from PySide6.QtTest import QTest
from ui import theme


class FormControlVisibilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):self.original=theme.is_dark()
    def tearDown(self):theme.set_dark(self.original)
    def test_check_marks_mixed_dash_radio_dot_and_spin_arrow_are_visible_and_usable(self):
        window=QWidget();layout=QVBoxLayout(window);checked=QCheckBox('Checked');checked.setChecked(True);mixed=QCheckBox('Mixed');mixed.setTristate(True);mixed.setCheckState(Qt.PartiallyChecked);radio=QRadioButton('Selected');radio.setChecked(True);spin=QSpinBox();spin.setRange(0,100);spin.setValue(5)
        for widget in (checked,mixed,radio,spin):layout.addWidget(widget)
        window.show()
        try:
            for dark in (False,True):
                theme.set_dark(dark);self.app.processEvents()
                for widget,element in ((checked,QStyle.SE_CheckBoxIndicator),(mixed,QStyle.SE_CheckBoxIndicator),(radio,QStyle.SE_RadioButtonIndicator)):
                    option=QStyleOptionButton();widget.initStyleOption(option);rect=widget.style().subElementRect(element,option,widget);pixmap=widget.grab(rect);image=pixmap.toImage()
                    margin=round(3*pixmap.devicePixelRatio())
                    whites=sum(image.pixelColor(x,y).red()>220 and image.pixelColor(x,y).green()>220 and image.pixelColor(x,y).blue()>220 for y in range(margin,image.height()-margin) for x in range(margin,image.width()-margin))
                    self.assertGreater(whites,2,(dark,widget.text()))
                option=QStyleOptionSpinBox();spin.initStyleOption(option);rect=spin.style().subControlRect(QStyle.CC_SpinBox,option,QStyle.SC_SpinBoxUp,spin);image=spin.grab(rect).toImage()
                gray=sum(abs(image.pixelColor(x,y).red()-123)<12 and abs(image.pixelColor(x,y).green()-132)<12 and abs(image.pixelColor(x,y).blue()-145)<12 for y in range(image.height()) for x in range(image.width()))
                self.assertGreater(gray,1,('step arrow',dark));before=spin.value();QTest.mouseClick(spin,Qt.LeftButton,pos=rect.center());self.assertEqual(spin.value(),before+1)
        finally:window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__=='__main__':unittest.main()
