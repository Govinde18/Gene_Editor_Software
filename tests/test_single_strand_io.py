"""Molecule flags survive import/export without reviving stale archives."""
import os,tempfile,unittest,struct
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.features import Feature
from core.file_io.snapgene_parser import decode_snapgene
from core.file_io.snapgene_writer import encode_snapgene
from core.file_io.genbank_parser import parse_genbank_text
from core.file_io.genbank_writer import write_genbank
from core.compatibility import content_fingerprint

def sample(single=True):
    s=Sequence(name='Generated oligo',seq='ACGT'*20,topology='linear',features=[Feature(name='Generated marker',start=10,end=30)])
    s.file_metadata['strandedness']='single' if single else 'double';return s
def flags(data):
    offset=0
    while offset<len(data):
        t=data[offset];n=struct.unpack('>I',data[offset+1:offset+5])[0]
        if t==0:return data[offset+5]
        offset+=5+n
    raise AssertionError('Missing DNA packet')

class SingleStrandIOTests(unittest.TestCase):
    def test_snapgene_single_and_double_flags_survive_both_unchanged_and_edited_exports(self):
        for single in (False,True):
            source=sample(single);data=encode_snapgene(source);self.assertEqual(bool(flags(data)&2),not single)
            loaded=decode_snapgene(data);self.assertEqual(loaded.file_metadata['strandedness'],'single' if single else 'double')
            self.assertEqual(encode_snapgene(loaded),data)
            loaded.name='Edited';loaded.seq+='A';edited=decode_snapgene(encode_snapgene(loaded))
            self.assertEqual(edited.seq,source.seq+'A');self.assertEqual(edited.file_metadata['strandedness'],loaded.file_metadata['strandedness'])

    def test_switching_strand_type_invalidates_the_opaque_original(self):
        for single in (False,True):
            loaded=decode_snapgene(encode_snapgene(sample(single)));before=content_fingerprint(loaded)
            loaded.file_metadata['strandedness']='double' if single else 'single'
            self.assertNotEqual(content_fingerprint(loaded),before)
            self.assertEqual(bool(flags(encode_snapgene(loaded))&2),single)

    def test_genbank_locus_retains_single_strand_during_edited_roundtrip(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'oligo.gb';write_genbank(sample(),path);text=path.read_text();self.assertIn('ss-DNA',text.splitlines()[0])
            loaded=parse_genbank_text(text);self.assertEqual(loaded.file_metadata['strandedness'],'single')
            loaded.name='Changed';write_genbank(loaded,path);edited=parse_genbank_text(path.read_text())
            self.assertEqual(edited.file_metadata['strandedness'],'single');self.assertEqual(edited.seq,sample().seq)
            loaded.file_metadata['strandedness']='double';write_genbank(loaded,path);self.assertNotIn('ss-DNA',path.read_text().splitlines()[0])

    def test_restriction_engine_does_not_digest_a_declared_single_strand(self):
        from core.engine import CoreEngine
        from restriction.digest import RestrictionDigestEngine
        s=sample();s.seq='ACGT'*10+'GAATTC'+'ACGT'*10;core=CoreEngine();core.set_sequence(s);engine=RestrictionDigestEngine(core)
        self.assertEqual(engine.find_cut_sites(['EcoRI']),[])
        with self.assertRaisesRegex(ValueError,'double-stranded'):engine.digest(['EcoRI'])

class SingleStrandDisplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_single_strand_hides_phantom_complement_and_enzyme_cuts_then_restores_choices(self):
        from ui.sequence_viewer import SequenceViewer
        w=SequenceViewer();self.addCleanup(self.dispose,w);w._act_comp.setChecked(True);w._act_enz.setChecked(False)
        w.set_sequence(sample());self.assertFalse(w.canvas()._show_complement);self.assertFalse(w.canvas()._show_enzymes)
        self.assertFalse(w._act_comp.isEnabled());self.assertFalse(w._act_enz.isEnabled())
        w._act_comp.setChecked(True);self.assertFalse(w._act_comp.isChecked());self.assertFalse(w.canvas()._show_complement)
        w.set_sequence(sample(False));self.assertTrue(w._act_comp.isChecked());self.assertFalse(w._act_enz.isChecked());self.assertTrue(w._act_comp.isEnabled())

    def test_cloning_inspection_keeps_only_the_known_strand_marker(self):
        from ui.cloning_preview import CloningPreview
        w=CloningPreview();self.addCleanup(self.dispose,w);source=sample();source.file_metadata['arbitrary_source_archive']={'opaque':'do not copy'}
        w.map.set_sequence(source);w.views.setCurrentIndex(1);w.sync_source()
        self.assertEqual(w.viewer.sequence.file_metadata,{'strandedness':'single'});self.assertFalse(w.viewer.canvas()._show_complement)

    def test_restriction_catalogue_and_cloning_block_single_stranded_vector(self):
        from core.engine import CoreEngine
        from ui.restriction_panel import RestrictionPanel
        from ui.cloning_panel import GibsonTab
        core=CoreEngine();core.set_sequence(sample());panel=RestrictionPanel(core);self.addCleanup(self.dispose,panel);panel.refresh();self.assertEqual(panel._counts,{})
        tool=GibsonTab(core,lambda:None);self.addCleanup(self.dispose,tool);tool.refresh();tool._insert.text.setPlainText('ACGT'*30);tool._workflow.preview()
        self.assertIsNone(tool._workflow._product);self.assertIn('double-stranded vector',tool._result.toPlainText())

if __name__=='__main__':unittest.main()
