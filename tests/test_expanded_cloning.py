"""Synthetic sequence and published-site checks; no reaction yield claims."""
import copy
import json
import random
import tempfile
import unittest
from pathlib import Path
from Bio.Seq import Seq
from core.sequence import Sequence
from core.features import Feature
from cloning.homology import plan_homology
from cloning.restriction_plan import digest_choices,compatible_pairs,selected_product,reverse_fragment
from cloning.golden_gate_design import prepare_golden_gate,load_ligation_data,assess_ligation,fidelity_report
from cloning.golden_gate import GoldenGateAssembly,TYPE_IIS_ENZYMES
from cloning.gateway import plan_gateway
from cloning.topo import plan_topo


def dna(seed,n):
    rng=random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(n))


def gateway_sources():
    # Canonical arm/core sequences from Thermo Fisher 12535029 FAQs.
    b1='ACAAGTTTGTACAAAAAAGCAGGCT'
    b2='ACCCAGCTTTCTTGTACAAAGTGGT'
    p1left='AATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAACAAATTGATGAGCAATGCTTTTTTATAATGCCAACTTT'
    p1=p1left+'GTACAAAAAAGCTGAACGAGAAACGTAAAATGATATAAATATCAATATATTAAATTAGATTTTGCATAAAAAACAGACTACATAATACTGTAAAACACAACATATCCAGTCACTATGAATCAACTACTTAGATGGTATTAGTGACCTGTA'
    p2='ACAGGTCACTAATACCATCTAAGTAGTTGATTCATAGTGACTGGATATGTTGTGTTTTACAGTATTATGTAGTCTGTTTTTTATGCAAAATCTAATTTAATATATTGATATTTATATCATTTTACGTTTCTCGTTCAGCTTTCTTGTACAAAGTTGGCATTATAAGAAAGCATTGCTTATAATTTGTTGCAACGAACAGGTCACTATCAGTCAAAATAAAATCATTATT'
    payload='ATG'+dna(72,60)+'TAA'
    def doc(name,a,b,middle,family,circular):
        prefix,suffix=dna(35,90),dna(36,90)
        seq=prefix+a+middle+b+suffix
        first=len(prefix);second=first+len(a)+len(middle)
        return Sequence(name=name,seq=seq,topology='circular' if circular else 'linear',features=[
            Feature(name='att'+family+'1',start=first,end=first+len(a),strand=1),
            Feature(name='att'+family+'2',start=second,end=second+len(b),strand=-1),
            Feature(name='cargo',start=first+len(a),end=second)])
    return doc('donor vector',p1,p2,dna(8,80),'P',True),doc('attB insert',b1,b2,payload,'B',False),payload,b1,b2,p1left


class HomologyTests(unittest.TestCase):
    def test_methods_allocations_and_exact_pcr_reconstruction(self):
        vector=Sequence(name='vector',seq=dna(1,420),topology='circular')
        inserts=[('a',dna(2,90)),('b',dna(3,100))]
        snapshot=vector.to_dict()
        for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
            for prep,allocation in [('Opened vector','Downstream tails'),('PCR amplify vector','Downstream tails'),('PCR amplify vector','Split across primers')]:
                with self.subTest(method=method,prep=prep,allocation=allocation):
                    p=plan_homology(vector,inserts,80,110,method=method,preparation=prep,allocation=allocation,junction_lengths=[15,19,21])
                    expected=vector.seq[:80]+inserts[0][1]+inserts[1][1]+vector.seq[110:]
                    self.assertEqual(p.product.seq,expected)
                    self.assertEqual([len(s) for _,_,s in p.junctions],[15,19,21])
                    self.assertEqual(len(p.primers),4 if prep=='Opened vector' else 6)
                    # Independent assembly of actual primer-generated PCR fragments.
                    templates=[vector.seq[110:]+vector.seq[:80]]+[s for _,s in inserts]
                    prepared=[];offset=0
                    for i,t in enumerate(templates):
                        if i==0 and prep=='Opened vector':prepared.append(t);continue
                        f,r=p.primers[offset:offset+2];offset+=2
                        self.assertTrue(t.startswith(f.annealing_region))
                        self.assertTrue(t.endswith(str(Seq(r.annealing_region).reverse_complement())))
                        prepared.append(f.overlap_region+t+str(Seq(r.overlap_region).reverse_complement()))
                    joined=prepared[0]
                    for n,s in zip([15,19],prepared[1:]):
                        self.assertEqual(joined[-n:],s[:n]);joined+=s[n:]
                    self.assertEqual(joined[-21:],joined[:21]);joined=joined[:-21]
                    self.assertEqual(len(joined),len(expected));self.assertIn(joined,expected+expected)
        self.assertEqual(vector.to_dict(),snapshot)

    def test_linear_prepared_vector_and_method_warnings(self):
        v=Sequence(seq=dna(1,200),topology='linear')
        p=plan_homology(v,[('i',dna(2,80))],len(v),method='NEBuilder HiFi',overlap=35)
        self.assertEqual(p.product.seq,v.seq+dna(2,80));self.assertFalse(v.is_circular)
        self.assertTrue(any('30 bp' in w for w in p.warnings))
        q=plan_homology(Sequence(seq=v.seq,topology='circular'),[('i',dna(2,80))],30,overlap=30,method='In-Fusion')
        self.assertTrue(any('21 bp' in w for w in q.warnings))

    def test_invalid_designs_fail_before_product(self):
        v=Sequence(seq=dna(1,200),topology='circular');ins=[('i',dna(2,80))]
        for kwargs in [dict(allocation='Split across primers'),dict(junction_lengths=[15]),dict(junction_lengths=[14,20]),dict(target_tm=float('nan')),dict(method='Unknown')]:
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):plan_homology(v,ins,30,**kwargs)


class GoldenGateDesignTests(unittest.TestCase):
    def test_all_enzymes_primer_products_and_circular_length(self):
        for enzyme,info in TYPE_IIS_ENZYMES.items():
            width=info['overhang'];a,b=('AAT','GCT') if width==3 else ('AATG','GCTT')
            one,two=dna(11,70),dna(12,85)
            prepared,primers,warnings=prepare_golden_gate([('one',one,a,b),('two',two,b,a)],enzyme)
            result=GoldenGateAssembly(enzyme).simulate(prepared)
            self.assertTrue(result.success,result.issues)
            self.assertEqual(result.assembled_sequence,a+one+b+two)
            for (name,amplicon),template,f,r in zip(prepared,[one,two],primers[::2],primers[1::2]):
                self.assertEqual(amplicon,f.overlap_region+template+str(Seq(r.overlap_region).reverse_complement()))
                self.assertTrue(template.startswith(f.annealing_region))
                self.assertTrue(template.endswith(str(Seq(r.annealing_region).reverse_complement())))
            self.assertTrue(any('added' in w for w in warnings))

    def test_reused_ends_and_unordered_linear_assembly(self):
        a,b,c='AATG','GCTT','CGCT'
        one,two=a+dna(8,70)+b,b+dna(9,75)+c
        prepared,_,_=prepare_golden_gate([('one',one,a,b),('two',two,b,c)],terminal_overhangs=True)
        result=GoldenGateAssembly().simulate(prepared[::-1],circular=False)
        self.assertTrue(result.success,result.issues);self.assertEqual(result.assembled_sequence,one+two[4:])

    def test_internal_site_and_mismatched_terminal_bases_are_rejected(self):
        for seq,terminal in [('A'*30+'GGTCTC'+'A'*30,False),(dna(4,80),True)]:
            with self.assertRaises(ValueError):prepare_golden_gate([('bad',seq,'AATG','GCTT')],terminal_overhangs=terminal)

    def test_measured_matrix_fidelity_and_missing_data(self):
        # Artificial counts test the equation only; not an empirical dataset.
        ends=['AATG','CATT','GCTT','AAGC']
        data=dict(schema='gge-ligation-counts-v1',source='SYNTHETIC TEST ONLY',conditions='none',counts={a:{b:0 for b in ends} for a in ends})
        for a in ends:data['counts'][a][str(Seq(a).reverse_complement())]=90
        data['counts']['AATG']['GCTT']=10
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'counts.json';path.write_text(json.dumps(data))
            loaded=load_ligation_data(path)
        rows,total=assess_ligation(['AATG','GCTT'],loaded)
        self.assertAlmostEqual(total,.9);self.assertEqual(rows,[('AATG',.9),('GCTT',1)])
        self.assertIn('unavailable',fidelity_report(['AATG'],None))
        del loaded['counts']['AATG']['GCTT']
        with self.assertRaisesRegex(ValueError,'incomplete'):assess_ligation(['AATG','GCTT'],loaded)
        with self.assertRaises(ValueError):assess_ligation(['AATG','CATT'],data)


class RestrictionSelectionTests(unittest.TestCase):
    def test_public_api_requires_explicit_fragments(self):
        from cloning.restriction_cloning import RestrictionCloning
        v='GAATTC'+dna(1,80)+'GAATTC'+dna(2,140)
        i='TTTTGAATTC'+dna(3,65)+'GAATTCTTTT'
        api=RestrictionCloning()
        self.assertFalse(api.simulate(v,i,['EcoRI']).success)
        result=api.simulate(v,i,['EcoRI'],backbone_index=0,insert_index=0)
        self.assertTrue(result.success,result.issues)
        self.assertEqual(result.product_length,len(api.fragment_choices(v,True,['EcoRI'])[0].sequence)+len(api.fragment_choices(i,False,['EcoRI'])[0].sequence))

    def test_nonlargest_choice_and_both_orientations(self):
        v=Sequence(name='v',seq='GAATTC'+dna(1,80)+'GAATTC'+dna(2,140),topology='circular')
        ins='TTTTGAATTC'+dna(3,65)+'GAATTCTTTT'
        vs=digest_choices(v.seq,True,['EcoRI']);ii=digest_choices(ins,False,['EcoRI'])
        pairs=compatible_pairs(vs,ii)
        self.assertEqual(len(pairs),4)
        smallest=min(range(len(vs)),key=lambda i:vs[i].size)
        p,report=selected_product(v,vs[smallest],ii[0])
        self.assertEqual(p.seq,vs[smallest].sequence+ii[0].sequence)
        self.assertLess(vs[smallest].size,max(f.size for f in vs))
        reverse,_=selected_product(v,vs[smallest],ii[0],'Reverse')
        # Equal sticky ends and equal lengths; reverse duplex includes shifted staggered ends.
        self.assertEqual(len(p),len(reverse))
        self.assertEqual(reverse_fragment(reverse_fragment(ii[0])).sequence,ii[0].sequence)

    def test_five_and_three_prime_reverse_strands_match_redigest(self):
        from restriction.digest import RestrictionDigestEngine
        for enzyme,site in [('EcoRI','GAATTC'),('PstI','CTGCAG'),('SmaI','CCCGGG')]:
            seq='AAAA'+site+dna(5,60)+site+'TTTT'
            forward=digest_choices(seq,False,[enzyme])[0]
            reverse=digest_choices(str(Seq(seq).reverse_complement()),False,[enzyme])[0]
            observed=reverse_fragment(forward)
            self.assertEqual(observed.sequence,reverse.sequence)
            self.assertEqual((observed.left_overhang,observed.right_overhang),(reverse.left_overhang,reverse.right_overhang))

    def test_incompatible_selected_pair_rejected(self):
        v=Sequence(seq='GAATTC'+dna(1,90),topology='circular')
        a=digest_choices(v.seq,True,['EcoRI'])[0]
        b=digest_choices('GGGGGGATCC'+dna(2,80)+'GGATCCAAAA',False,['BamHI'])[0]
        self.assertEqual(compatible_pairs([a],[b]),[])
        with self.assertRaises(ValueError):selected_product(v,a,b)


class GatewayTests(unittest.TestCase):
    def test_published_bp_hybrid_sites_and_lr_roundtrip(self):
        vector,donor,payload,b1,b2,p1left=gateway_sources()
        before=(vector.to_dict(),donor.to_dict())
        entry,report,junctions=plan_gateway(vector,donor,'BP')
        l1=next(f for f in entry.features if f.name=='attL1')
        self.assertEqual(entry.seq[l1.start:l1.end],p1left+'GTACAAAAAAGCAGGCT')
        self.assertIn(payload,entry.seq);self.assertEqual(len(junctions),2)
        self.assertEqual((vector.to_dict(),donor.to_dict()),before)
        # Build an annotated destination with the complementary hybrid arms.
        r1=b1[:b1.index('GTACAAA')]+'GTACAAA'+vector.seq[vector.features[0].start:vector.features[0].end].split('GTACAAA',1)[1]
        p2=vector.seq[vector.features[1].start:vector.features[1].end]
        r2=p2[:p2.index('CTTGTAC')]+b2[b2.index('CTTGTAC'):]
        prefix,suffix=dna(44,80),dna(45,90)
        dest=Sequence(name='destination',seq=prefix+r1+dna(6,60)+r2+suffix,topology='circular',features=[
            Feature(name='attR1',start=len(prefix),end=len(prefix)+len(r1)),
            Feature(name='attR2',start=len(prefix)+len(r1)+60,end=len(prefix)+len(r1)+60+len(r2),strand=-1)])
        output,_,_=plan_gateway(dest,entry,'LR')
        self.assertEqual(output.seq,prefix+b1+payload+b2+suffix)
        self.assertEqual([f.name for f in output.features if f.name.startswith('att')],['attB1','attB2'])

    def test_missing_or_misoriented_sites_and_core_fail(self):
        v,d,*_=gateway_sources()
        for change in ('missing','strand','core'):
            bad=d.clone()
            if change=='missing':bad.features.pop(0)
            elif change=='strand':bad.features[1].strand=1
            else:bad.seq=bad.seq.replace('GTACAAA','CCCCCCC')
            with self.subTest(change=change),self.assertRaises(ValueError):plan_gateway(v,bad,'BP')


class TOPOTests(unittest.TestCase):
    def test_prepared_end_products_and_source_preservation(self):
        v=Sequence(name='prepared',seq=dna(1,200),topology='linear');i=dna(2,70)
        for mode,end,insert,expected in [('Blunt','Blunt',i,v.seq+i),('TA','3′ A',i,v.seq+'T'+i+'A'),('Directional','Blunt','CACC'+i,v.seq+'CACC'+i)]:
            p,report,j=plan_topo(v,insert,mode,activated=True,insert_end=end)
            self.assertEqual(p.seq,expected);self.assertTrue(p.is_circular);self.assertEqual(len(j),2)
        self.assertEqual(v.seq,dna(1,200));self.assertFalse(v.is_circular)
        reverse,_,_=plan_topo(v,i,activated=True,orientation='Reverse')
        self.assertEqual(reverse.seq,v.seq+str(Seq(i).reverse_complement()))

    def test_chemical_and_directional_requirements(self):
        v=Sequence(seq=dna(1,200),topology='linear');i=dna(2,70)
        for kwargs in [dict(activated=False),dict(activated=True,phosphorylated=True),dict(activated=True,labelled=True),dict(activated=True,mode='TA'),dict(activated=True,mode='Directional'),dict(activated=True,mode='Directional',orientation='Reverse')]:
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):plan_topo(v,i,**kwargs)


class ExpandedCloningUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def panel(self,vector=None):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        core=CoreEngine();core.set_sequence(vector or Sequence(seq=dna(1,300),topology='circular'))
        p=CloningPanel(core);p.refresh();self.addCleanup(p.close)
        return core,p

    def test_all_tools_preview_and_source_invalidation(self):
        core,p=self.panel()
        for tool in (p._gibson,p._in_fusion,p._nebuilder):
            tool._insert.text.setPlainText(dna(2,90));tool._preparation.setCurrentIndex(1);tool._allocation.setCurrentIndex(1)
            tool._workflow.preview()
            self.assertTrue(tool._workflow.assemble_button.isEnabled(),tool._result.toPlainText())
            self.assertEqual(tool._primers.rowCount(),4)
            tool._junction_lengths.setText('19,21')
            self.assertFalse(tool._workflow.assemble_button.isEnabled())
        self.assertEqual(p._tabs.count(),8)

    def test_golden_gate_design_export_and_changes_invalidate(self):
        from PySide6.QtWidgets import QTableWidgetItem
        _,p=self.panel();g=p._gg
        g._input_mode.setCurrentIndex(1)
        for n in (30,31):
            g._add_row();r=g._table.rowCount()-1;g._table.setItem(r,1,QTableWidgetItem(dna(n,80)))
        g._fill_overhangs();g._workflow.preview()
        self.assertTrue(g._workflow.assemble_button.isEnabled(),g._result.toPlainText())
        self.assertEqual(g._primers.rowCount(),4)
        self.assertTrue(g._primer_export.isEnabled())
        with tempfile.TemporaryDirectory() as folder:
            from unittest.mock import patch
            path=str(Path(folder)/'primers.fasta')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(path,'')):g._export_primers()
            self.assertEqual(Path(path).read_text().count('>'),4)
        g._table.item(0,2).setText('NNNN')
        self.assertFalse(g._primer_export.isEnabled());self.assertFalse(g._workflow.assemble_button.isEnabled())

    def test_golden_gate_flip_changes_both_fusion_ends(self):
        from PySide6.QtWidgets import QTableWidgetItem
        _,p=self.panel();g=p._gg;g._add_row()
        for c,value in enumerate(('template',dna(7,80),'AATG','GCTT')):g._table.setItem(0,c,QTableWidgetItem(value))
        g._table.setCurrentCell(0,0);g._flip()
        self.assertEqual(g._table.item(0,1).text(),str(Seq(dna(7,80)).reverse_complement()))
        self.assertEqual((g._table.item(0,2).text(),g._table.item(0,3).text()),('AAGC','CATT'))

    def test_restriction_requires_explicit_choice_and_updates(self):
        v=Sequence(seq='GAATTC'+dna(1,80)+'GAATTC'+dna(2,140),topology='circular')
        _,p=self.panel(v);r=p._re
        r._v2.setCurrentIndex(0)
        r._insert.text.setPlainText('TTTTGAATTC'+dna(3,65)+'GAATTCTTTT')
        r._workflow.preview();self.assertFalse(r._workflow.assemble_button.isEnabled())
        self.assertGreater(r._pairs.count(),1)
        r._pairs.setCurrentIndex(1);r._workflow.preview()
        self.assertTrue(r._workflow.assemble_button.isEnabled(),r._result.toPlainText())
        r._pairs.setCurrentIndex(2);self.assertFalse(r._workflow.assemble_button.isEnabled())

    def test_gateway_and_topo_review_and_guards(self):
        v,d,*_=gateway_sources();core,p=self.panel(v);g=p._gateway
        g._reaction.setCurrentText('BP');g._insert.text.setPlainText(d.seq);g._insert._source_sequence=d
        g._workflow.preview();self.assertTrue(g._workflow.assemble_button.isEnabled(),g._result.toPlainText())
        g._reaction.setCurrentText('LR');self.assertFalse(g._workflow.assemble_button.isEnabled())
        core.set_sequence(Sequence(seq=dna(1,300),topology='linear'))
        t=p._topo;t._insert.text.setPlainText(dna(2,80));t._workflow.preview()
        self.assertFalse(t._workflow.assemble_button.isEnabled())
        t._activated.setChecked(True);t._workflow.preview()
        self.assertTrue(t._workflow.assemble_button.isEnabled(),t._result.toPlainText())
        t._phosphate.setChecked(True);t._workflow.preview();self.assertFalse(t._workflow.assemble_button.isEnabled())


if __name__=='__main__':unittest.main()
