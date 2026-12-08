"""Hidden labels remain discoverable without mutating source DNA or annotations."""
import copy
import unittest
from types import SimpleNamespace
from unittest.mock import patch
from PySide6.QtCore import Qt,QEvent,QCoreApplication,QPoint
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.map_widget import MapWidget
from ui.map_details import map_records,MapDetailsDialog


class MapDetailsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def map(self):
        w=MapWidget();w.resize(620,430);w.set_sequence(Sequence(name='Generated crowded map',seq='ACGT'*500,topology='circular',features=[
            Feature(name=f'Generated feature with a long readable label {i}',start=i*25,end=i*25+8) for i in range(65)] + [
            Feature(name='Joined annotation',start=20,end=1800,parts=[[20,80],[1700,1800]])],primers=[
            Primer(name='Origin binding primer',sequence='ACGT'*5,start=1990,end=2010,strand=-1)]))
        w.set_enzyme_sites([SimpleNamespace(enzyme=f'Generated enzyme {i}',cut_top=i*25+10) for i in range(65)])
        w.show();self.app.processEvents();w.canvas.grab();self.addCleanup(self.dispose,w);return w,w.canvas

    def test_all_enabled_annotations_and_compound_locations_are_listed_once(self):
        w,c=self.map();rows=map_records(c)
        self.assertEqual(len(rows),132)
        joined=next(row for row in rows if row.name=='Joined annotation')
        self.assertEqual(joined.ranges,((20,80),(1700,1800)))
        primer=next(row for row in rows if row.kind=='Primer')
        self.assertEqual(primer.ranges,((1990,2000),(0,10)))
        c.set_display(features=False,primers=False,enzymes=True,labels=True)
        self.assertEqual({row.kind for row in map_records(c)},{'Enzyme'})

    def test_circular_and_linear_omissions_have_a_clickable_notice(self):
        w,c=self.map()
        for mode in ('circular','linear'):
            c.set_view_mode(mode);c.grab()
            self.assertGreater(c._hidden_label_count,0);self.assertFalse(c._details_rect.isEmpty())
            with patch.object(c,'show_map_details') as open_details:
                QTest.mouseClick(c,Qt.LeftButton,pos=c._details_rect.center().toPoint())
                open_details.assert_called_once()
        c.set_display(features=False,primers=False,enzymes=False,labels=False);c.grab()
        self.assertTrue(c._details_rect.isEmpty())

    def test_filter_sort_and_navigation_use_original_model_rows(self):
        w,c=self.map();dialog=MapDetailsDialog(map_records(c),c.sequence.name,len(c.sequence),lambda:True,c)
        self.addCleanup(self.dispose,dialog);dialog.show();self.app.processEvents()
        dialog.kind.setCurrentText('Feature');dialog.search.setText('joined annotation')
        self.assertEqual(dialog.proxy.rowCount(),1)
        chosen=[];dialog.navigate.connect(chosen.append);dialog.table.selectRow(0);dialog.go.click()
        self.assertEqual(chosen[0].ranges,((20,80),(1700,1800)))
        dialog.search.clear();dialog.kind.setCurrentText('Enzyme');dialog.table.sortByColumn(2,Qt.AscendingOrder)
        positions=[dialog.model.records[dialog.proxy.mapToSource(dialog.proxy.index(row,2)).row()].cut for row in range(dialog.proxy.rowCount())]
        self.assertEqual(positions,sorted(positions))

    def test_stale_snapshot_disables_navigation_and_retains_read_only_data(self):
        w,c=self.map();valid=[True];dialog=MapDetailsDialog(map_records(c),'Generated',len(c.sequence),lambda:valid[0],c)
        self.addCleanup(self.dispose,dialog);dialog.table.selectRow(0);chosen=[];dialog.navigate.connect(chosen.append)
        valid[0]=False;dialog.go.click();self.assertFalse(dialog.go.isEnabled());self.assertFalse(chosen)
        self.assertIn('source has changed',dialog.status.text())

    def test_map_dialog_navigates_joined_ranges_without_editing_source(self):
        w,c=self.map();before=copy.deepcopy(c.sequence.to_dict());ranges=[];c.ranges_requested.connect(ranges.append)
        def inspect(dialog):
            dialog.search.setText('joined annotation');dialog.table.selectRow(0);dialog.go.click();return QDialog.Accepted
        with patch.object(MapDetailsDialog,'exec',inspect):c.show_map_details()
        self.assertEqual(ranges,[[(20,80),(1700,1800)]])
        self.assertEqual(c.sequence.to_dict(),before)

    def test_live_source_change_is_detected_before_the_dialog_can_navigate(self):
        w,c=self.map();chosen=[];c.ranges_requested.connect(chosen.append)
        def inspect(dialog):
            dialog.table.selectRow(0);c.sequence.seq='TGCA'*500
            dialog.go.click();self.assertFalse(dialog.go.isEnabled());return QDialog.Rejected
        with patch.object(MapDetailsDialog,'exec',inspect):c.show_map_details()
        self.assertFalse(chosen)
