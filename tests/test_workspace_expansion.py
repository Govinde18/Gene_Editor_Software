"""Synthetic persistence, interoperability, indexing and publication checks."""
import copy,json,os,random,struct,tempfile,unittest
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from core.sequence import Sequence
from core.features import Feature
from core.engine import CoreEngine
from core.commands import InsertCommand
from core.gel_calibration import validate_calibration,migration_mm,validate_gel
from core.experiment_history import validate_history,unpack_snapshot,link_product
from core.rna import RNARecord,fold_rna,save_rna,load_rna,paired_positions
from core.alignment_io import read_alignment,write_alignment
from core.collection_project import save_collection,load_collection
from core.project_index import search_index,compact_record,buffer_hash


def dna(seed,n):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))


def calibration():return dict(format='gge-gel-calibration',version=1,source='SYNTHETIC TEST measurements, not experimental validation',conditions=dict(buffer='TBE',agarose_percent=1,field_v_cm=5,run_minutes=45,gel_length_mm=80),points=[[100,70],[1000,40],[10000,15]])


class GelCalibrationTests(unittest.TestCase):
    def test_measured_standards_interpolation_and_no_extrapolation(self):
        c=calibration();self.assertEqual(migration_mm(1000,c),40)
        import math
        self.assertAlmostEqual(migration_mm(math.sqrt(100*1000),c),55)
        self.assertIsNone(migration_mm(50,c));self.assertIsNone(migration_mm(20000,c))
    def test_nonphysical_or_unidentified_calibrations_reject(self):
        for change in ('order','source','condition','nan','shape'):
            c=calibration()
            if change=='order':c['points'][1][1]=75
            elif change=='source':c['source']=''
            elif change=='condition':c['conditions']['run_minutes']=0
            elif change=='nan':c['points'][0][1]=float('nan')
            else:c['points'][0]=1
            with self.subTest(change=change),self.assertRaises(ValueError):validate_calibration(c)
    def test_saved_scene_retains_lanes_custom_ladder_and_conditions(self):
        scene=validate_gel(dict(format='gge-gel',version=1,lanes=[['sample',[100,1000]]],ladder=[100,500,1000],calibration=calibration()))
        self.assertEqual(validate_gel(json.loads(json.dumps(scene))),scene)
        scene['lanes'][0][1]=[-10]
        with self.assertRaises(ValueError):validate_gel(scene)


class ConstructHistoryTests(unittest.TestCase):
    def test_linked_snapshots_native_roundtrip_and_edit_coalescing(self):
        core=CoreEngine();core.set_sequence(Sequence(name='source',seq='ACGT',topology='linear'))
        core.do(InsertCommand(2,'A'));core.do(InsertCommand(3,'C'))
        self.assertEqual(len(core.experiment_history['nodes']),2)
        self.assertEqual(unpack_snapshot(core.experiment_history['nodes'][0]['snapshot']).seq,'ACGT')
        self.assertEqual(unpack_snapshot(core.experiment_history['nodes'][-1]['snapshot']).seq,core.seq_str)
        core.checkpoint_construct('Reviewed construct');core.do(InsertCommand(4,'G'))
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'history.gge');core.save(path);other=CoreEngine();other.load_file(path)
        self.assertEqual(other.experiment_history,core.experiment_history)
        self.assertFalse(other.can_undo);validate_history(other.experiment_history)
    def test_product_links_vector_and_fragment_states_without_mutating_source(self):
        core=CoreEngine();core.set_sequence(Sequence(name='vector',seq=dna(1,100)))
        core.checkpoint_construct('Vector reviewed');before=copy.deepcopy(core.experiment_history)
        product=Sequence(name='product',seq=core.seq_str+dna(2,40))
        link_product(core,product,'Synthetic assembly',[('insert',dna(2,40))])
        graph=validate_history(product._saved_provenance);last=graph['nodes'][-1]
        self.assertEqual(len(last['parents']),2);self.assertEqual(unpack_snapshot(last['snapshot']).seq,product.seq)
        self.assertEqual(core.experiment_history,before)
    def test_corrupt_checksum_or_forward_parent_is_rejected(self):
        c=CoreEngine();c.new_sequence('synthetic','ACGT');c.checkpoint_construct('state')
        bad=copy.deepcopy(c.experiment_history);bad['nodes'][0]['snapshot']['sha256']='0'*64
        with self.assertRaises(ValueError):validate_history(bad)
        bad=copy.deepcopy(c.experiment_history);bad['nodes'][0]['parents']=['future']
        with self.assertRaises(ValueError):validate_history(bad)


class InteroperabilityTests(unittest.TestCase):
    def test_opaque_snapgene_packets_preserve_exact_original_and_survive_native_save(self):
        from core.file_io.snapgene_writer import encode_snapgene
        from core.file_io.snapgene_parser import decode_snapgene
        base=Sequence(name='synthetic',seq=dna(1,90),features=[Feature(name='test',start=10,end=20,qualifiers={'note':['one','two']})])
        opaque=b'opaque synthetic metadata';original=encode_snapgene(base)+bytes([0x30])+struct.pack('>I',len(opaque))+opaque
        seq=decode_snapgene(original)
        self.assertEqual(encode_snapgene(seq),original);self.assertEqual(seq.features[0].qualifiers['note'],['one','two'])
        c=CoreEngine();c.set_sequence(seq);c.do(InsertCommand(0,'A'))
        self.assertNotIn(opaque,encode_snapgene(c.sequence));self.assertIn('snapgene_original',c.sequence.file_metadata)
        c.undo();self.assertEqual(encode_snapgene(c.sequence),original)
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'archive.gge');c.save(path);other=CoreEngine();other.load_file(path)
            self.assertEqual(encode_snapgene(other.sequence),original)
    def test_fastq_quality_roundtrip_and_edit_guard(self):
        with tempfile.TemporaryDirectory() as folder:
            source=Path(folder)/'reads.fastq';record=SeqRecord(Seq('ACGTACGT'),id='synthetic',description='test')
            record.letter_annotations['phred_quality']=[20,21,22,23,24,25,26,27];SeqIO.write(record,source,'fastq')
            c=CoreEngine();c.load_file(str(source));out=Path(folder)/'copy.fastq';c.export_additional(str(out),'fastq')
            self.assertEqual(SeqIO.read(out,'fastq').letter_annotations['phred_quality'],record.letter_annotations['phred_quality'])
            before=out.read_bytes();c.do(InsertCommand(3,'A'))
            with self.assertRaises(ValueError):c.export_additional(str(out),'fastq')
            self.assertEqual(out.read_bytes(),before)
    def test_embl_annotation_and_genpept_import(self):
        with tempfile.TemporaryDirectory() as folder:
            from core.file_io.genbank_writer import write_additional
            seq=Sequence(name='synthetic',seq=dna(1,90),topology='linear',features=[Feature(name='joined',start=5,end=50,parts=[[5,20],[35,50]],strand=-1)])
            path=Path(folder)/'sequence.embl';write_additional(seq,path,'embl');loaded=CoreEngine.parse_file(str(path))
            self.assertEqual(loaded.seq,seq.seq);self.assertEqual(loaded.features[0].parts,seq.features[0].parts)
            protein=SeqRecord(Seq('MKKW'),id='synthetic_protein',annotations={'molecule_type':'protein'})
            path=Path(folder)/'protein.gp';SeqIO.write(protein,path,'genbank')
            from core.protein import read_protein
            self.assertEqual(read_protein(path).sequence,'MKKW')
    def test_swissprot_import(self):
        from core.protein import read_protein
        text='ID   SYNTHETIC Reviewed; 4 AA.\nAC   TEST0001;\nDE   RecName: Full=Synthetic test;\nSQ   SEQUENCE   4 AA;  600 MW;  000000000000000 CRC64;\n     MKKW\n//\n'
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'protein.swiss';path.write_text(text)
            self.assertEqual(read_protein(path).sequence,'MKKW')
    def test_alignment_standard_and_native_roundtrips(self):
        data=dict(format='gge-alignment',version=1,names=['one','two'],rows=['ACGT--AA','AC--GGAA'],molecule='DNA')
        with tempfile.TemporaryDirectory() as folder:
            for ext in ('.ggealign','.aln','.sto','.phy','.nex','.afa'):
                with self.subTest(ext=ext):
                    p=Path(folder)/('alignment'+ext);write_alignment(data,p);result=read_alignment(p)
                    self.assertEqual(result['rows'],data['rows']);self.assertEqual(result['names'],data['names'])
    def test_portable_mixed_collection_retains_rna_and_history(self):
        from core.protein import ProteinRecord
        from dataclasses import asdict
        core=CoreEngine();core.new_sequence('DNA','ATGAAA');core.checkpoint_construct('review')
        entries=[dict(kind='dna',record=core.sequence.to_dict(),construct_history=core.experiment_history),dict(kind='protein',record=asdict(ProteinRecord(sequence='MKK'))),dict(kind='rna',record=RNARecord(sequence='AUGAAA').to_dict()),dict(kind='alignment',record=dict(format='gge-alignment',version=1,names=['one'],rows=['AC-G'],molecule='DNA'))]
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'collection.ggecollection';save_collection(p,entries);result=load_collection(p)
        self.assertEqual(result['entries'],entries)


class IndexedProjectTests(unittest.TestCase):
    def test_incremental_cache_changed_deleted_and_equal_timestamp_sources(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'one.fasta';p.write_text('>one\nATGAAACC\n');db=Path(folder)/'index.sqlite'
            first=search_index(folder,'ATG',index_path=str(db));self.assertEqual(len(first['hits']),1)
            again=search_index(folder,'ATG',index_path=str(db));self.assertEqual(again['index_reused'],1)
            stat=p.stat();p.write_text('>one\nCCGAAACC\n');os.utime(p,ns=(stat.st_atime_ns,stat.st_mtime_ns))
            changed=search_index(folder,'ATG',index_path=str(db));self.assertEqual(changed['hits'],[]);self.assertEqual(changed['index_reused'],0)
            p.unlink();self.assertEqual(search_index(folder,'CCG',index_path=str(db))['hits'],[])
    def test_live_overlay_replaces_saved_source_and_tracks_signature(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'one.fasta';p.write_text('>one\nATGAAACC\n')
            data=compact_record('dna',Sequence(name='edited',seq='CCGAAACC',topology='linear'))
            overlay=dict(token='open1',kind='dna',record=data,path=str(p))
            self.assertEqual(search_index(folder,'ATG',overlays=[overlay])['hits'],[])
            hit=search_index(folder,'CCG',overlays=[overlay])['hits'][0]
            self.assertEqual(hit['source'],'buffer');self.assertEqual(hit['signature'],buffer_hash('dna',data))
    def test_circular_reverse_protein_rna_and_collection_search(self):
        from core.file_io.project import write_project
        from core.protein import ProteinRecord,save_protein
        with tempfile.TemporaryDirectory() as folder:
            write_project(Sequence(name='circle',seq='AAACCCATG',topology='circular'),Path(folder)/'circle.gge',[])
            save_protein(ProteinRecord(name='protein',sequence='MKKW'),Path(folder)/'protein.ggp')
            save_rna(RNARecord(name='RNA',sequence='AUGAAA'),Path(folder)/'rna.ggrna')
            self.assertTrue(search_index(folder,'ATGAAA')['hits'])
            self.assertTrue(search_index(folder,'TTTCAT')['hits'])
            self.assertTrue(search_index(folder,'KK',mode='protein')['hits'])
            self.assertTrue(search_index(folder,'AUG',mode='rna')['hits'])
            entries=[dict(kind='protein',record={'name':'p','sequence':'MKK'}),dict(kind='dna',record=Sequence(name='bundled',seq='AGTCCG',topology='linear').to_dict())]
            save_collection(Path(folder)/'bundle.ggecollection',entries)
            hit=search_index(folder,'AGTCCG')['hits'][0];self.assertEqual(hit['record_index'],1);self.assertTrue(hit['path'].endswith('.ggecollection'))
    def test_index_root_is_scoped_and_partial_input_is_reported(self):
        with tempfile.TemporaryDirectory() as a,tempfile.TemporaryDirectory() as b:
            db=Path(a)/'cache.sqlite';search_index(a,'ATG',index_path=str(db))
            with self.assertRaises(ValueError):search_index(b,'ATG',index_path=str(db))
            (Path(a)/'broken.gge').write_text('broken');result=search_index(a,'ATG',index_path=str(db))
            self.assertFalse(result['complete']);self.assertEqual(result['skipped'],1)


class RNATests(unittest.TestCase):
    def test_malformed_workspace_files_are_rejected(self):
        curve=calibration();curve['conditions']=None
        with self.assertRaises(ValueError):validate_calibration(curve)
        from core.collection_project import validate_collection
        with self.assertRaises(ValueError):validate_collection(dict(format='gge-collection',version=1,entries=[dict(kind='dna',record=None)]))
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'bad.ggrna';p.write_text(json.dumps(dict(format='gge-rna',version=1,record=None)))
            with self.assertRaises(ValueError):load_rna(p)
    def test_local_vienna_mfe_probabilities_and_native_roundtrip(self):
        import RNA
        seq='GGGAAACCC';result=fold_rna(seq);fc=RNA.fold_compound(seq);structure,energy=fc.mfe()
        self.assertEqual(result['structure'],structure);self.assertAlmostEqual(result['mfe_kcal_mol'],energy)
        self.assertEqual(result['pairs'],paired_positions(structure));self.assertTrue(result['pair_probabilities'])
        record=RNARecord(sequence=seq,analysis=result)
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'rna.ggrna';save_rna(record,p);self.assertEqual(load_rna(p),record)
    def test_ambiguity_wrong_reference_and_prediction_limits(self):
        self.assertEqual(RNARecord(sequence='AUGN').sequence,'AUGN')
        for seq in ('ATGC','AUGZ'):
            with self.assertRaises(ValueError):RNARecord(sequence=seq)
        for seq in ('AUGN','A'*1001):
            with self.assertRaises(ValueError):fold_rna(seq)
        a=fold_rna('GGGAAACCC')
        with self.assertRaises(ValueError):RNARecord(sequence='AAAGGGCCC',analysis=a)


class WorkspaceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Match the module's original RNA-before-Qt initialization order when
        # these cases run individually. Frozen builds bundle matching C++ DLLs;
        # installed source wheels otherwise depend on which runtime loads first.
        import RNA
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
        # The offscreen Windows platform does not enumerate installed fonts.
        from PySide6.QtGui import QFontDatabase
        for font in ('consola.ttf','arial.ttf'):
            path=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/font
            if path.exists():QFontDatabase.addApplicationFont(str(path))
    def window(self):
        from ui.main_window import MainWindow
        w=MainWindow();self.addCleanup(self.close_window,w);return w
    def close_window(self,w):
        for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        for r in w._rna_windows:r._close_approved=True;r.document.dirty=False;r._saved=copy.deepcopy(r.document.record)
        for p in w._protein_windows:p.document._saved=p.document.record
        from unittest.mock import patch
        with patch('PySide6.QtWidgets.QMessageBox.question',return_value=__import__('PySide6.QtWidgets',fromlist=['QMessageBox']).QMessageBox.Discard):w.close()
    def test_history_graph_restores_selected_construct_as_independent_document(self):
        w=self.window();w.core.new_sequence('history','ACGT','linear');w.core.do(InsertCommand(2,'A'))
        panel=w.current_tab().history_panel;node=w.core.experiment_history['nodes'][0]
        box=next(i for i in panel._scene.items() if i.data(0)==node['id']);box.setSelected(True)
        before=w.core.seq_str;panel._restore_selected();self.assertEqual(w.core.seq_str,'ACGT')
        self.assertEqual(w._tabs.widget(0).core.seq_str,before);self.assertEqual(w._tabs.count(),2)
    def test_saved_read_alignment_context_and_dna_edit_invalidation(self):
        from smart_tools.coverage import review_reads
        from core.workspace_state import capture_tab,validate_workspace
        w=self.window();reference=dna(99,180);w.core.new_sequence('reads',reference,'linear');tab=w.current_tab()
        result=review_reads(reference,['synthetic'],[reference[20:70]])
        tab.seq_viewer.set_read_alignment(result);tab.seq_viewer.goto(40);tab.seq_viewer.select_range(35,45)
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'reads.gge');tab.core.save(p);other=w.new_tab();other.core.load_file(p)
            self.assertEqual(other.seq_viewer._read_alignment.result,result)
            self.assertEqual(tuple(other.seq_viewer.get_selected_range()),(35,45))
            state=capture_tab(other);self.assertEqual(state['read_alignment'],result)
            other.core.do(InsertCommand(50,'A'));self.assertIsNone(other.seq_viewer._read_alignment.result)
            other.core.undo();self.assertEqual(other.seq_viewer._read_alignment.result,result)
            bad=copy.deepcopy(state);bad['reference_sha256']='bad'
            with self.assertRaises(ValueError):validate_workspace(bad,reference)
    def test_clean_alignment_recovery_retains_workspace_and_construct_history(self):
        from smart_tools.coverage import review_reads
        w=self.window();reference=dna(44,140);w.core.set_sequence(Sequence(name='clean',seq=reference,topology='linear'))
        tab=w.current_tab();tab.seq_viewer.set_read_alignment(review_reads(reference,['read'],[reference[10:60]]))
        with tempfile.TemporaryDirectory() as folder:
            manager=w.enable_recovery(folder,review=False);self.assertTrue(manager.write_document(tab));manager.store.close()
            from core.recovery import RecoveryStore
            other=RecoveryStore(folder)
            try:
                entry=other.discover()[0];record,data=other.read(entry)
                self.assertIn('read_alignment',record.workspace);self.assertIn('construct_history',data)
            finally:other.close(clean=True)
    def test_unsaved_buffer_navigation_and_stale_guard(self):
        w=self.window();w.core.new_sequence('unsaved','CCCATGAAA','linear')
        with tempfile.TemporaryDirectory() as folder:
            hits=search_index(folder,'ATG',overlays=w._search_buffers())['hits']
            self.assertTrue(w._open_project_hit(hits[0]));self.assertEqual(w.current_viewer().get_selected_range(),(3,6))
            w.core.do(InsertCommand(0,'A'));self.assertFalse(w._open_project_hit(hits[0]))
    def test_rna_edit_conversion_saved_state_and_figures(self):
        w=self.window();r=w._show_rna(RNARecord(name='RNA',sequence='AUGAAA'))
        got=[];r.dna_requested.disconnect();r.dna_requested.connect(got.append);r.make_dna();self.assertEqual(got[0].seq,'ATGAAA')
        r.completed(fold_rna('AUGAAA'));self.assertTrue(r.document.dirty)
        with tempfile.TemporaryDirectory() as folder:
            from unittest.mock import patch
            p=str(Path(folder)/'RNA.ggrna')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(p,'')):self.assertTrue(r.save())
            self.assertFalse(r.document.dirty);r.text.setPlainText('AUGAAG');self.assertFalse(r.canvas.analysis);self.assertTrue(r.document.dirty)
    def test_rna_structure_click_selects_individual_base(self):
        from PySide6.QtTest import QTest
        from PySide6.QtCore import Qt,QPoint
        w=self.window();analysis=fold_rna('GGGAAACCC',temperature=25,salt_m=.15)
        r=w._show_rna(RNARecord(sequence='GGGAAACCC',analysis=analysis))
        self.assertEqual(r.temperature.value(),25);self.assertEqual(r.salt.value(),.15)
        r.show();self.app.processEvents();canvas=r.canvas
        QTest.mouseClick(canvas,Qt.LeftButton,pos=QPoint(20,canvas.height()-35))
        self.assertEqual(r.text.textCursor().selectedText(),'G');self.assertEqual(canvas.selected,0)
    def test_large_document_restores_context_after_deferred_layout(self):
        from core.workspace_state import reference_hash
        from PySide6.QtTest import QTest
        seq=Sequence(name='Large context',seq='ACGT'*6000,topology='linear')
        seq.workspace=dict(reference_sha256=reference_hash(seq.seq),caret=21000,ranges=[[21000,21004]],nav=1)
        w=self.window();tab=w.new_tab(sequence=seq,import_primers=False);QTest.qWait(80)
        self.assertEqual(tuple(tab.seq_viewer.get_selected_range()),(21000,21004))
    def test_calibrated_canvas_and_saved_scene_roundtrip(self):
        from ui.gel_workbench import GelWorkbench
        from unittest.mock import patch
        w=GelWorkbench([('lane',[100,1000])]);self.addCleanup(w.close);w.canvas.calibration=calibration();w.update_scene()
        self.assertEqual(w.canvas._y(1000,0,800),400)
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'gel.ggegel')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(p,'')):w.save()
            w.lanes.clear()
            with patch('PySide6.QtWidgets.QFileDialog.getOpenFileName',return_value=(p,'')):w.load()
            self.assertEqual(w.configuration()['lanes'],[['lane',[100,1000]]]);self.assertEqual(w.canvas.calibration,calibration())
    def test_vector_png_and_complete_multi_page_sequence_pdf(self):
        import fitz
        from ui.map_widget import MapCanvas
        from ui.publication_export import export_widget,export_sequence_pdf
        from PySide6.QtGui import QImage
        seq=Sequence(name='Synthetic publication',seq=dna(1,6000),topology='linear',features=[Feature(name='Reviewed feature',start=10,end=100)])
        canvas=MapCanvas();canvas.resize(1000,700);canvas.set_sequence(seq);self.addCleanup(canvas.close)
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);export_widget(canvas,str(root/'map.svg'));self.assertIn('<svg',(root/'map.svg').read_text())
            export_widget(canvas,str(root/'map.png'),1600,1000,300);image=QImage(str(root/'map.png'))
            self.assertEqual((image.width(),image.height()),(1600,1000));self.assertAlmostEqual(image.dotsPerMeterX(),11811,delta=1)
            result=export_sequence_pdf(seq,str(root/'sequence.pdf'),translations=False)
            pdf=fitz.open(root/'sequence.pdf');self.assertGreater(result['pages'],1);self.assertEqual(len(pdf),result['pages'])
            text=''.join(page.get_text() for page in pdf);self.assertIn('Reviewed feature',text);self.assertIn('5941',text);pdf.close()
            (root/'existing.pdf').write_bytes(b'original')
            with self.assertRaises(ValueError):export_sequence_pdf(seq,str(root/'existing.pdf'),bases_per_line=120,font_size=14)
            self.assertEqual((root/'existing.pdf').read_bytes(),b'original')


if __name__=='__main__':unittest.main()
