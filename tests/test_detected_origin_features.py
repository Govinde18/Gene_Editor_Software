"""Source-verified detected coding features across origins and cloning transforms."""
import os,copy,unittest,tempfile
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from Bio.Seq import Seq
from core.sequence import Sequence,COMPLEMENT
from core.common_features import default_library,published_library
from core.feature_library import FeatureLibrary,template_from_feature
from core.cloning_annotations import transfer_segments
from core.cloning_regions import region_dna,region_mapping
from core.primers import reverse_complement
from checks.curate_additional_common_features import curated_templates
from smart_tools.translation_exceptions import translated_codons
from cloning.homology import plan_homology

def coding(s,f):
    records=translated_codons(s,f);text=''.join(s.seq[p] for aa,positions in records for p in positions)
    return text.translate(COMPLEMENT) if f.strand<0 else text

def generated(template,strand=-1):
    dna='T'*20+template['sequence']+'T'*20
    if strand<0:dna=reverse_complement(dna)
    cut=29;s=Sequence(name='Generated detected donor',seq=dna[cut:]+dna[:cut],topology='circular')
    f=next(f for f in FeatureLibrary([template]).detect(s) if f.strand==strand);s.features=[f];return s,f

class DetectedOriginFeatureTests(unittest.TestCase):
    def test_public_sources_boundaries_and_translation_match_all_four_additions(self):
        expected=curated_templates();library=default_library();self.assertEqual(len(library.templates),102);self.assertEqual(len(published_library().templates),98)
        for t in expected:
            found=next(x for x in library.templates if x['name']==t['name']);self.assertEqual(found,t)
            self.assertEqual(len(found['qualifiers']['source_sha256']),64);self.assertIn('source_region_1based',found['qualifiers'])
    def test_each_detected_coding_base_and_protein_follow_the_reference_on_both_strands(self):
        for template in curated_templates():
            for strand in (1,-1):
                s,f=generated(template,strand);n=len(s);length=len(template['sequence']);start=n-9
                expected=tuple((start+i if strand>0 else start+length-1-i)%n for i in range(length))
                self.assertEqual(tuple(p for aa,positions in translated_codons(s,f) for p in positions),expected)
                self.assertEqual(coding(s,f),template['sequence']);self.assertEqual(template_from_feature(s,f)['sequence'],template['sequence'])
                table=int(template['qualifiers'].get('transl_table',['1'])[0]);self.assertEqual(''.join(aa for aa,pos in translated_codons(s,f)),str(Seq(template['sequence']).translate(table=table)))
    def test_partial_local_matches_keep_coding_order_without_inheriting_translation(self):
        template=next(t for t in curated_templates() if t['name']=='Thrombin cleavage site (pET)');motif=template['sequence'][3:]
        for strand in (1,-1):
            text=list('A'*60);fragment=motif if strand>0 else reverse_complement(motif)
            for i,base in enumerate(fragment):text[(53+i)%60]=base
            s=Sequence(seq=''.join(text),topology='circular');hits=FeatureLibrary([template]).detect(s,similarity=True,min_identity=1,min_coverage=.8)
            f=next(f for f in hits if f.strand==strand);self.assertEqual(f.type,'misc_feature');self.assertNotIn('translation',f.qualifiers);self.assertIn('Putative',f.notes)
            expected=tuple((53+i if strand>0 else 53+len(motif)-1-i)%60 for i in range(len(motif)))
            self.assertEqual(tuple(p for aa,positions in translated_codons(s,f.copy(type='CDS',qualifiers={})) for p in positions),expected)
    def test_crop_reverse_and_all_three_homology_methods_preserve_detected_coding_dna(self):
        vector=Sequence(name='Generated backbone',seq='ACGTTGCAAGTCCTGA'*25,topology='circular')
        for template in curated_templates():
            for strand in (1,-1):
                source,feature=generated(template,strand);before=copy.deepcopy(source.to_dict());n=len(source);start=n-24;end=(n-9+len(template['sequence'])+14)%n
                for reverse in (False,True):
                    prepared=Sequence(seq=region_dna(source.seq,start+1,end+1,True,reverse),topology='linear')
                    counts=transfer_segments(source,prepared,region_mapping(n,start+1,end+1,True,reverse));self.assertEqual(counts['features'],1);self.assertEqual(coding(prepared,prepared.features[0]),template['sequence'])
                    for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
                        plan=plan_homology(vector,[('Prepared donor',prepared.seq)],100,100,method=method)
                        counts=transfer_segments(prepared,plan.product,[(0,len(prepared),100,1)])
                        mapped=next(f for f in plan.product.features if f.name==feature.name);self.assertEqual(counts['features'],1);self.assertEqual(coding(plan.product,mapped),template['sequence'])
                self.assertEqual(source.to_dict(),before)
    def test_exact_repeated_detection_does_not_duplicate_or_reorder_existing_annotations(self):
        template=curated_templates()[0];s,f=generated(template);before=copy.deepcopy(s.to_dict());self.assertEqual(FeatureLibrary([template]).detect(s),[]);self.assertEqual(s.to_dict(),before)
    def test_native_dna_genbank_reopening_retains_detected_coding_order(self):
        from core.engine import CoreEngine
        for template in (curated_templates()[0],curated_templates()[2]):
            for strand in (1,-1):
                s,f=generated(template,strand)
                with tempfile.TemporaryDirectory() as directory:
                    for ext in ('.gge','.dna','.gb'):
                        core=CoreEngine();core.set_sequence(s.clone());path=str(Path(directory)/('detected'+ext));core.save(path);loaded=CoreEngine();loaded.load_file(path);feature=next(f for f in loaded.sequence.features if f.name==template['name'])
                        self.assertEqual(coding(loaded.sequence,feature),template['sequence']);self.assertEqual(feature.qualifiers['source_accession'],template['qualifiers']['source_accession']);self.assertEqual(feature.qualifiers['source_sha256'],template['qualifiers']['source_sha256'])
    def test_multiline_genbank_and_embl_qualifiers_reopen_without_changing_source_text(self):
        from core.features import Feature
        from core.file_io.genbank_writer import write_genbank,write_additional
        from Bio import SeqIO
        notes='First paragraph with "quoted text".\n\nSecond paragraph\r\ncontinued here.\tEnd.'
        f=Feature(name='Two\nline label',start=2,end=20,notes=notes,qualifiers={'custom_text':['alpha\n\nbeta','gamma\tdelta']})
        s=Sequence(name='Generated qualifier layout',seq='ACGT'*30,features=[f]);before=copy.deepcopy(s.to_dict())
        with tempfile.TemporaryDirectory() as directory:
            for fmt,ext in [('genbank','.gb'),('embl','.embl')]:
                path=str(Path(directory)/('layout'+ext))
                if fmt=='genbank':write_genbank(s,path)
                else:write_additional(s,path,fmt)
                r=SeqIO.read(path,fmt);q=r.features[0].qualifiers
                self.assertEqual(q['note'],[' '.join(notes.split())]);self.assertEqual(q['custom_text'],['alpha beta','gamma delta']);self.assertEqual(q['label'],['Two line label'])
        self.assertEqual(s.to_dict(),before)
    def test_checksum_layout_repair_does_not_rewrite_invalid_identifiers_or_notes(self):
        from Bio.SeqRecord import SeqRecord
        from Bio.SeqFeature import SeqFeature,SimpleLocation
        from core.file_io.genbank_parser import sequence_from_record
        values=['aa '*32,'not a hash','g'*64];notes='Keep  two spaces\n\nand paragraphs.'
        record=SeqRecord(Seq('ACGT'*10));record.features=[SeqFeature(SimpleLocation(0,18,strand=1),type='misc_feature',qualifiers={'source_sha256':values.copy(),'note':[notes]})]
        source=sequence_from_record(record);self.assertEqual(source.features[0].qualifiers['source_sha256'],['aa'*32,'not a hash','g'*64]);self.assertEqual(source.features[0].notes,notes);self.assertEqual(record.features[0].qualifiers['source_sha256'],values)

class DetectedOriginFeatureUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_detect_apply_updates_gibson_map_and_complete_translation_and_undo(self):
        from unittest.mock import patch
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        from ui.feature_library_dialog import FeatureLibraryDialog
        template=curated_templates()[0];s,f=generated(template);s.features=[];before=copy.deepcopy(s.to_dict());core=CoreEngine();core.set_sequence(s);panel=CloningPanel(core);panel.resize(1180,850);panel.show();self.addCleanup(self.cleanup,panel);self.app.processEvents();preview=panel._gibson._workflow.previews[0];preview.views.setCurrentIndex(1)
        def apply(d):
            self.assertEqual(len(d.library.templates),102)
            with patch.object(d.job,'start'):d.detect()
            d.completed({'features':[f.to_dict() for f in d.library.detect(d.core.sequence)]});self.assertEqual(len(d.results),1);d.apply();return 0
        with patch.object(FeatureLibraryDialog,'exec',new=apply):preview.detect_button.click()
        self.app.processEvents();self.assertEqual(preview.features.rowCount(),1);model=preview.viewer.sequence;self.assertEqual(coding(model,model.features[0]),template['sequence']);self.assertEqual(len(preview.viewer.canvas()._protein_records(('cds',id(model.features[0])))[0]),6)
        preview.views.setCurrentIndex(0);self.app.processEvents();self.assertFalse(preview.map.grab().isNull());self.assertEqual(len(preview.map.sequence.features),1);core.undo();self.app.processEvents();self.assertEqual(core.sequence.to_dict(),before);self.assertEqual(preview.features.rowCount(),0)

if __name__=='__main__':unittest.main()
