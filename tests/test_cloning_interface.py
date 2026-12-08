"""Shared cloning layouts, linked read-only previews and action dispatch."""
import os,random,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer


def dna(seed=16016,n=400):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))


class CloningInterfaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,widget):
        from PySide6.QtCore import QCoreApplication,QEvent
        widget.close();widget.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def panel(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        core=CoreEngine();text=dna();core.set_sequence(Sequence(name='Synthetic UI vector',seq=text,topology='circular',features=[Feature(name='Synthetic CDS',type='CDS',start=20,end=80)],primers=[Primer(name='test primer',sequence=text[90:110],start=90,end=110)]))
        panel=CloningPanel(core);panel.resize(1150,800);panel.show();self.app.processEvents();self.addCleanup(self.cleanup,panel);return core,panel
    def view(self,preview):
        preview.views.setCurrentIndex(1);self.app.processEvents();return preview.viewer
    def test_method_selector_and_internal_navigation_stay_synchronized(self):
        core,p=self.panel();self.assertEqual(p._method_choice.count(),8)
        for i in range(8):
            p._method_choice.setCurrentIndex(i);self.assertIs(p._tabs.currentWidget(),p._methods[i]);p._tabs.setCurrentIndex((i+1)%8);self.assertEqual(p._method_choice.currentIndex(),(i+1)%8)
        tool=p._tabs.widget(0);p._tabs.removeTab(0);p._tabs.insertTab(0,tool,'Gibson Assembly');p._tabs.setCurrentIndex(0);self.assertEqual(p._method_choice.currentIndex(),0)
    def test_all_eight_workspaces_have_lazy_map_and_sequence_previews(self):
        _,p=self.panel()
        for tool in p._methods:
            self.assertTrue(tool._workflow.previews)
            for preview in tool._workflow.previews:
                self.assertIsNone(preview.viewer);viewer=self.view(preview);self.assertIsNotNone(viewer);self.assertIsNone(viewer.core);self.assertFalse(viewer._edit_btn.isEnabled())
        g=p._gateway;g._insert.text.setPlainText(dna(167,100));preview=g._workflow.previews[1];preview.sync_source();before=(g._insert.start.value(),g._insert.end.value());preview.viewer.canvas().select_range(10,30)
        self.assertFalse(preview.coordinate_input);self.assertEqual((g._insert.start.value(),g._insert.end.value()),before)
    def test_vector_sequence_selection_updates_coordinates_and_caret(self):
        core,p=self.panel();g=p._gibson;before=copy.deepcopy(core.sequence.to_dict());viewer=self.view(g._workflow.previews[0]);viewer.canvas().select_range(10,35)
        self.assertEqual((g._replace_start.value(),g._replace_end.value()),(11,35));self.assertEqual(g._lin_mode.currentIndex(),3);self.assertEqual(g._workflow.vector_map._selection,(10,35))
        viewer.canvas().select_range(57,57);self.assertEqual(g._lin_mode.currentIndex(),0);self.assertEqual(g._lin_pos.value(),58);self.assertEqual(core.sequence.to_dict(),before)
    def test_map_selection_before_sequence_creation_is_restored(self):
        _,p=self.panel();preview=p._gibson._workflow.previews[0];preview.map.region_selected.emit(50,70);viewer=self.view(preview);self.assertEqual(viewer.get_selected_ranges(),[(50,70)])
        preview.map.position_clicked.emit(91);self.assertEqual(viewer.canvas()._caret,91)
    def test_fragment_region_and_copy_preserve_source_annotations(self):
        _,p=self.panel();g=p._gibson;donor=Sequence(name='Synthetic donor',seq=dna(161,150),topology='linear',features=[Feature(name='donor CDS',type='CDS',start=20,end=80)])
        original=copy.deepcopy(donor.to_dict());g._insert._source_sequence=donor;g._insert.name.setText(donor.name);g._insert.text.setPlainText(donor.seq);g._workflow.refresh_sources();preview=g._workflow.previews[1];viewer=self.view(preview);viewer.canvas().select_range(20,60)
        self.assertEqual((g._insert.start.value(),g._insert.end.value()),(21,60));viewer.canvas().copy_selection();self.assertEqual(self.app.clipboard().text(),donor.seq[20:60]);self.assertEqual(donor.to_dict(),original)
        self.assertIsNot(viewer.sequence,donor);self.assertEqual(viewer.sequence.features[0].name,'donor CDS')
    def test_product_sequence_inspection_does_not_invalidate_assembly(self):
        core,p=self.panel();g=p._gibson;g._insert.text.setPlainText(dna(162,100));g._workflow.preview();product=g._workflow._product;self.assertIsNotNone(product)
        viewer=self.view(g._workflow.previews[-1]);viewer.canvas().select_range(15,45);viewer._find.setText('ACG');self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow.assemble_button.isEnabled())
        emitted=[];g.product_ready.disconnect();g.product_ready.connect(lambda *args:emitted.append(args));g._workflow.name.setText('Chosen product');g._workflow.assemble();self.assertEqual(emitted[0][0].name,'Chosen product');self.assertEqual(core.seq_len,400)
    def test_source_annotation_change_refreshes_copy_and_clears_product(self):
        core,p=self.panel();g=p._gibson;viewer=self.view(g._workflow.previews[0]);g._insert.text.setPlainText(dna(162,100));g._workflow.preview();pv=self.view(g._workflow.previews[-1]);self.assertIsNotNone(pv.sequence)
        core.add_feature(Feature(name='New source feature',start=100,end=130));self.assertIn('New source feature',[f.name for f in viewer.sequence.features]);self.assertIsNone(g._workflow._product);self.assertIsNone(pv.sequence)
    def test_golden_gate_selected_fragment_updates_sequence_view(self):
        from PySide6.QtWidgets import QTableWidgetItem
        _,p=self.panel();g=p._gg;g._add_row();g._table.setItem(0,1,QTableWidgetItem(dna(163,100)));viewer=self.view(g._workflow.previews[0]);self.assertEqual(viewer.sequence.seq,dna(163,100));g._add_row();g._table.setItem(1,1,QTableWidgetItem(dna(164,110)));self.assertEqual(viewer.sequence.seq,dna(164,110));g._table.setCurrentCell(0,0);self.assertEqual(viewer.sequence.seq,dna(163,100))
    def test_compound_feature_requires_explicit_contiguous_cloning_region(self):
        core,p=self.panel();g=p._gibson;feature=Feature(name='Joined feature',start=10,end=90,parts=[[10,20],[80,90]]);core.add_feature(feature);preview=g._workflow.previews[0];viewer=self.view(preview);before=(g._lin_mode.currentIndex(),g._replace_start.value(),g._replace_end.value())
        preview.map.feature_clicked.emit(feature);self.assertIn('contiguous',g._workflow.status.text());self.assertEqual([tuple(p) for p in viewer.get_selected_ranges()],[(10,20),(80,90)]);self.assertEqual((g._lin_mode.currentIndex(),g._replace_start.value(),g._replace_end.value()),before)
    def test_preview_is_read_only_and_display_options_do_not_change_source(self):
        core,p=self.panel();before=copy.deepcopy(core.sequence.to_dict());viewer=self.view(p._gibson._workflow.previews[0]);viewer.canvas().select_range(10,20);self.app.clipboard().setText('AAAA');viewer.canvas().paste();viewer.canvas().delete_selection();viewer._act_comp.setChecked(False);viewer._set_translation_frames((1,2,3));self.assertEqual(core.sequence.to_dict(),before)
    def test_actions_submenus_route_to_correct_tools_and_pcr_shortcut(self):
        from ui.main_window import MainWindow
        window=MainWindow();self.addCleanup(self.cleanup,window)
        with patch.object(window,'_show_cloning_tool',return_value=None) as open_tool:
            for index,menu in window._cloning_menus.items():menu.actions()[0].trigger();self.assertEqual(open_tool.call_args.args,(index,))
        actions=window._actions_menu
        self.assertEqual(actions.actions()[0].text(),'Restriction and Insertion Cloning');pcr=next(a for a in actions.actions() if a.text()=='PCR…');self.assertEqual(pcr.shortcut().toString(),'Ctrl+D')
    def test_destroyed_workflow_unsubscribes_preview_source_events(self):
        from PySide6.QtCore import QCoreApplication,QEvent
        core,p=self.panel();callback=p._gibson._workflow._reference_changed;p.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
        self.assertTrue(all(callback not in core._listeners[event] for event in ('sequence_loaded','sequence_edited','features_changed','primers_changed')))
        self._cleanups.pop()


if __name__=='__main__':unittest.main()
