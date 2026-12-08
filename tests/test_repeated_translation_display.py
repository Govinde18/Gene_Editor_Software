"""Every declared residue remains visible/selectable even at repeated genomic centres."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPointF,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from smart_tools.sequence_tracks import feature_translation_records,feature_translation_cells
from ui.sequence_viewer import SequenceViewer

PROTEIN='MKGGWP*'
CODING='ATGAAAGGGGGGTGGCCCTAA'

def source(reverse=False,copies=2):
    prefix='ACGT'*30;gene='ATGAAAGGGTGGCCCTAA';text=prefix+gene+'ACGT'*40;a=len(prefix)
    parts=[[a,a+9]]+[[a+6,a+9]]*(copies-2)+[[a+6,a+18]]
    if reverse:text=reverse_complement(text);parts=[[len(text)-b,len(text)-a] for a,b in parts]
    f=Feature(name='Declared codon repeat',type='CDS',start=min(a for a,b in parts),end=max(b for a,b in parts),strand=-1 if reverse else 1,parts=parts,qualifiers={'ribosomal_slippage':''})
    return Sequence(name='Generated repeated translation',seq=text,topology='linear',features=[f])

class RepeatedTranslationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,v):v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def viewer(self,reverse=False,copies=2,width=60):
        s=source(reverse,copies);v=SequenceViewer();v.resize(1250,650);v.set_sequence(s);v.canvas().set_line_width(width);v.show();QTest.qWait(20);self.addCleanup(self.cleanup,v);return v,v.canvas(),s
    def cells(self,c):
        key=('cds',id(c.sequence.features[0]));return [cell for line in range(c.n_lines) for cell in c._translation_geometry(line*c._bases_per_line,min(len(c.sequence),(line+1)*c._bases_per_line)) if cell[0]==key]
    def click(self,c,cell,mods=Qt.NoModifier):
        line=cell[3][1]//c._bases_per_line;c.ensure_line_rect_visible(line,cell[-1]);QTest.qWait(10);point=QPointF(cell[-1].center().x()-c.horizontalScrollBar().value(),cell[-1].center().y()+c.line_view_y(line)).toPoint()
        self.assertTrue(c.viewport().rect().contains(point));self.assertEqual(c._annotation_at(point)[1][1],cell[1]);QTest.mouseClick(c.viewport(),Qt.LeftButton,mods,pos=point)
    def test_complete_record_api_preserves_every_residue_in_both_strands(self):
        for reverse in (False,True):
            s=source(reverse);records=feature_translation_records(s)[0][1]
            self.assertEqual(''.join(aa for aa,pos in records),PROTEIN);self.assertEqual(len(records),7)
            self.assertEqual(len(feature_translation_cells(s)[0][1]),6)  # legacy mapping is explicitly not the UI source
    def test_every_repeated_residue_has_its_own_visible_cell_and_hit(self):
        for reverse in (False,True):
            v,c,s=self.viewer(reverse);before=copy.deepcopy(s.to_dict());cells=sorted(self.cells(c),key=lambda x:x[1])
            self.assertEqual(len(cells),7);self.assertEqual(''.join(cell[2] for cell in cells),PROTEIN);self.assertEqual(cells[2][3],cells[3][3]);self.assertFalse(cells[2][-1].intersects(cells[3][-1]))
            for cell in cells:
                self.click(c,cell);self.assertEqual(c.selected_protein(),cell[2]);self.assertEqual(c._protein_selection,(cell[0],cell[1],cell[1]))
            self.assertEqual(s.to_dict(),before)
    def test_shift_selection_and_coding_copy_retain_repeated_codon_order(self):
        for reverse in (False,True):
            v,c,s=self.viewer(reverse);cells=sorted(self.cells(c),key=lambda x:x[1]);self.click(c,cells[2]);self.click(c,cells[3],Qt.ShiftModifier)
            self.assertEqual(c.selected_protein(),'GG');self.assertEqual(c.selected_coding_dna(),'GGGGGG');self.assertEqual(sum(b-a for a,b in c.selected_ranges()),3)
            QTest.keyClick(c,Qt.Key_C,Qt.ControlModifier);self.assertEqual(self.app.clipboard().text(),'GG')
            c.select_translation();self.assertEqual(c.selected_protein(),PROTEIN);self.assertEqual(c.selected_coding_dna(),CODING)
    def test_keyboard_traverses_each_coincident_residue(self):
        for reverse in (False,True):
            v,c,s=self.viewer(reverse);cells=sorted(self.cells(c),key=lambda x:x[1]);self.click(c,cells[2]);key=Qt.Key_Left if reverse else Qt.Key_Right
            QTest.keyClick(c,key);self.assertEqual(c._protein_selection[1:],(3,3));self.assertEqual(c.selected_protein(),'G')
            QTest.keyClick(c,key);self.assertEqual(c._protein_selection[1:],(4,4));self.assertEqual(c.selected_protein(),'W')
    def test_protein_find_can_match_across_the_repeated_codon(self):
        for reverse in (False,True):
            v,c,s=self.viewer(reverse);key=('cds',id(s.features[0]));v._search_mode.setCurrentText('Protein');v._find.setText('GG')
            index=next(i for i,(kind,data,ranges) in enumerate(v._search_results) if kind=='Protein' and data[0]==key)
            v._search_index=(index-1)%len(v._search_results);v._navigate_find(1)
            self.assertEqual(c.selected_protein(),'GG');self.assertEqual(c._protein_selection,(key,2,3));self.assertEqual(c.selected_coding_dna(),'GGGGGG')
    def test_rewrap_three_letter_and_numbering_do_not_drop_or_reassign_records(self):
        v,c,s=self.viewer();s.features[0].qualifiers['gge_translation_number_start']='100';c.annotations_changed()
        for width in (10,20,30,60,90):
            c.set_line_width(width);cells=sorted(self.cells(c),key=lambda x:x[1]);self.assertEqual([cell[1] for cell in cells],list(range(7)));self.click(c,cells[3]);self.assertEqual(c._protein_selection[1:],(3,3))
        c.set_extended_options(True,False,(),False,True,75,auto_frame=False);self.assertEqual(''.join(cell[2] for cell in sorted(self.cells(c),key=lambda x:x[1])),PROTEIN)
        self.click(c,next(cell for cell in self.cells(c) if cell[1]==3));self.assertEqual(c.selected_protein(),'G')
    def test_multiple_repeats_use_local_rows_without_reserving_them_elsewhere(self):
        v,c,s=self.viewer(copies=4);cells=self.cells(c);self.assertEqual(len(cells),9);duplicate=[cell for cell in cells if cell[2]=='G'];self.assertEqual(len(duplicate),4)
        self.assertEqual(len({cell[-1].top() for cell in duplicate}),4);self.assertEqual(c.line_geometry(0).coding_rows,0)
        for i,first in enumerate(duplicate):
            for second in duplicate[i+1:]:self.assertFalse(first[-1].intersects(second[-1]))
        for cell in duplicate:self.click(c,cell)
    def test_other_overlapping_features_and_frames_do_not_cover_repeat_cells(self):
        v,c,s=self.viewer();f=s.features[0];s.features.append(f.copy(name='Second coding path'));c.annotations_changed();c.set_extended_options(True,False,(1,2,3,-1,-2,-3),False,False,75,auto_frame=False)
        cells=self.cells(c);self.assertEqual(len(cells),7)
        for cell in cells:self.click(c,cell)
    def test_hide_show_and_annotation_refresh_keep_model_immutable(self):
        v,c,s=self.viewer();before=copy.deepcopy(s.to_dict());c.set_extended_options(False,False,(),False,False,75,auto_frame=False);self.assertEqual(self.cells(c),[])
        c.set_extended_options(True,False,(),False,False,75,auto_frame=False);self.assertEqual(len(self.cells(c)),7);self.assertEqual(s.to_dict(),before)
    def test_height_only_resize_preserves_pixel_scroll_inside_a_dna_block(self):
        v,c,s=self.viewer();s.seq+='ACGT'*400;v.set_sequence(s);c.set_line_width(60);QTest.qWait(20)
        value=c._line_offsets[8]+13;c.verticalScrollBar().setValue(value);v.resize(v.width(),v.height()+70);QTest.qWait(20)
        self.assertEqual(c._bases_per_line,60);self.assertEqual(c.verticalScrollBar().value(),value)
    def test_dense_block_paints_visible_rows_without_a_tall_pixmap(self):
        from unittest.mock import patch
        s=source(copies=2500);before=copy.deepcopy(s.to_dict());v=SequenceViewer();v.resize(1250,650);self.addCleanup(self.cleanup,v)
        v.set_sequence(s);c=v.canvas();c.set_line_width(60);render=c._render_line
        def bounded(line,width):
            self.assertLessEqual(c.line_geometry(line).height,4096)
            return render(line,width)
        with patch.object(c,'_render_line',side_effect=bounded):
            v.show();QTest.qWait(30);cells=sorted(self.cells(c),key=lambda cell:cell[1])
            self.assertEqual(len(cells),2505)
            target=cells[2501];line=target[3][1]//c._bases_per_line
            self.assertGreater(c.line_geometry(line).height,40000)
            self.click(c,target);c.viewport().repaint();QTest.qWait(20)
            self.assertNotIn(line,c._cache);self.assertEqual(c._protein_selection[1:],(2501,2501))
            bounds=(-c.line_view_y(line),c.viewport().height()-c.line_view_y(line))
            visible=list(c._translation_geometry(line*60,min(len(s),(line+1)*60),bounds))
            self.assertLess(len(visible),60);self.assertIn(2501,[cell[1] for cell in visible])
            c.select_translation();self.assertEqual(len(c.selected_protein()),2505)
            self.assertEqual(len(c.selected_coding_dna()),7515)
        self.assertEqual(s.to_dict(),before)
    def test_overlapping_codon_hit_regions_choose_the_nearest_residue(self):
        for reverse in (False,True):
            v,c,s=self.viewer(reverse);f=s.features[0];a,b=f.start,f.end
            f.parts=[[b-5,b],[a,b-4]] if reverse else [[a,a+5],[a+4,b]];c.annotations_changed();cells=sorted(self.cells(c),key=lambda x:x[1]);first,second=cells[1:3];overlap=first[-1].intersected(second[-1]);self.assertFalse(overlap.isEmpty())
            direction=1 if second[-1].center().x()>first[-1].center().x() else -1
            local=QPointF(overlap.center().x()+direction*overlap.width()/4,overlap.center().y());line=second[3][1]//c._bases_per_line;c.ensure_line_rect_visible(line,second[-1]);QTest.qWait(10)
            point=QPointF(local.x()-c.horizontalScrollBar().value(),local.y()+c.line_view_y(line)).toPoint();self.assertEqual(c._annotation_at(point)[1][1],second[1])
