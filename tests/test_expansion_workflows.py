"""Synthetic assembled products, public imports and rejected engine corruption."""
import unittest
from io import StringIO
from pathlib import Path
from unittest.mock import patch
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation
from core.sequence import Sequence
from core.features import Feature


class MultiSiteTests(unittest.TestCase):
    def sources(self):
        cores={1:'ACTGTAG',2:'CGATGCA',3:'GATCTAC',4:'TACGCAT'}
        def document(name,labels,payload):
            seq='CGT';features=[]
            for i,label in enumerate(labels):
                number=int(label[4:]);site=('AAA' if 'L' in label else 'CCC')+cores[number]+('TTT' if 'L' in label else 'GGG')
                features.append(Feature(name=label,start=len(seq),end=len(seq)+len(site),qualifiers={'gateway_core':cores[number]}));seq+=site
                if i==0:
                    features.append(Feature(name=name+'_payload',type='CDS',start=len(seq),end=len(seq)+len(payload)));seq+=payload
            return Sequence(name=name,seq=seq+'ACG',topology='circular',features=features)
        vector=document('destination',('attR4','attR3'),'CCCCCC')
        entries=[document('entry1',('attL4','attR1'),'ATGAAA'),document('entry2',('attL1','attL2'),'GGCACC'),document('entry3',('attR2','attL3'),'TTCTAA')]
        return vector,entries
    def test_three_entry_lr_product_retains_order_and_source_features(self):
        from cloning.multisite import plan_multisite
        vector,entries=self.sources();before=[s.to_dict() for s in [vector]+entries]
        product,report=plan_multisite(vector,entries,('attR4','attR3'),[('attL4','attR1'),('attL1','attL2'),('attR2','attL3')])
        self.assertTrue(product.is_circular)
        self.assertEqual([f.name for f in product.features if f.type=='CDS'],['entry1_payload','entry2_payload','entry3_payload'])
        self.assertEqual([f.name for f in product.features if f.type=='misc_recomb'],['attB4','attB1','attB2','attB3'])
        self.assertNotIn('destination_payload',[f.name for f in product.features])
        self.assertEqual([s.to_dict() for s in [vector]+entries],before)
        self.assertIn('does not predict reaction yield',report)
    def test_disagreeing_crossover_qualifiers_are_rejected(self):
        from cloning.multisite import plan_multisite
        vector,entries=self.sources();entries[0].features[0].qualifiers['gateway_core']='GGGGGGG'
        with self.assertRaisesRegex(ValueError,'disagree'):plan_multisite(vector,entries,('attR4','attR3'),[('attL4','attR1'),('attL1','attL2'),('attR2','attL3')])
    def test_multicodon_silent_edit_preserves_protein(self):
        from cloning.pcr_workflows import silent_site_candidates
        document=Sequence(seq='ATGGAGTTTTAA',features=[Feature(name='CDS',type='CDS',start=0,end=12)])
        # Single-codon search cannot introduce this EcoRI site; two synonyms can.
        single=silent_site_candidates(document,document.features[0],'EcoRI',max_codons=1)
        multiple=silent_site_candidates(document,document.features[0],'EcoRI',max_codons=2)
        self.assertEqual(single,[])
        self.assertTrue(multiple)


class ExternalAlignmentTests(unittest.TestCase):
    def test_corrupted_engine_output_is_rejected(self):
        from smart_tools.advanced_msa import align_engine
        def corrupt(args,*_,**kwargs):
            output=Path(args[args.index('-output')+1]);output.write_text('>r0\nACTT\n>r1\nACGT\n')
        with patch('core.process_runner.run_local',side_effect=corrupt):
            with self.assertRaisesRegex(ValueError,'changed an input sequence'):align_engine(['one','two'],['ACGT','ACGT'])
    def test_engine_row_reordering_keeps_original_names_and_sequences(self):
        from smart_tools.advanced_msa import align_engine
        def output(args,*_,**kwargs):Path(args[args.index('-output')+1]).write_text('>r1\nAC-T\n>r0\nACGT\n')
        with patch('core.process_runner.run_local',side_effect=output):
            result=align_engine(['long name α','two'],['ACGT','ACT'])
            self.assertEqual(result['names'],['long name α','two']);self.assertEqual(result['rows'],['ACGT','AC-T'])


class ProteinAndImportTests(unittest.TestCase):
    def test_genpept_domains_preserve_qualifiers(self):
        from core.protein import protein_from_record,export_protein_genpept,read_protein
        from tempfile import TemporaryDirectory
        record=SeqRecord(Seq('MKKLLAVVA'),id='TEST.1',name='TEST',description='synthetic protein')
        record.annotations['molecule_type']='protein';record.features=[SeqFeature(SimpleLocation(2,7),type='Region',qualifiers={'region_name':['domain'],'note':['synthetic evidence']})]
        protein=protein_from_record(record)
        with TemporaryDirectory() as folder:
            path=Path(folder)/'protein.gp';export_protein_genpept(protein,path);restored=read_protein(path)
            self.assertEqual(restored.sequence,protein.sequence)
            for key in ('name','start','end','type','notes'):self.assertEqual(restored.features[0][key],protein.features[0][key])
            for key,value in protein.features[0]['qualifiers'].items():self.assertEqual(restored.features[0]['qualifiers'][key],value)
    def test_ncbi_response_is_parsed_and_reviewed_without_network(self):
        from core.ncbi_import import records_from_genbank
        record=SeqRecord(Seq('ACGT'*20),id='TEST.1',name='TEST',description='synthetic')
        record.annotations['molecule_type']='DNA';out=StringIO();SeqIO.write(record,out,'genbank')
        result=records_from_genbank(out.getvalue())
        self.assertEqual(len(result),1)
    def test_public_templates_have_versioned_provenance(self):
        from core.common_features import published_library
        templates=published_library().templates;self.assertGreaterEqual(len(templates),4)
        for template in templates:self.assertIn('INSDC:',template['qualifiers']['inference'])


if __name__=='__main__':unittest.main()
