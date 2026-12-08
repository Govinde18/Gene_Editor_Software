import unittest,copy,random
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.gel_simulation import (DEFAULT_CONDITIONS,estimated_migration_mm,empty_lane,
    source_snapshot,simulate_gel,validate_scene,validate_conditions)


def fixture():
    rng=random.Random(215);dna=''.join(rng.choice('ACGT') for _ in range(2200))
    dna=dna.replace('GAATTC','GACTTC').replace('GGATCC','GGCTCC')
    dna=dna[:100]+'GAATTC'+dna[106:1100]+'GGATCC'+dna[1106:]
    return Sequence(name='Generated gel test',seq=dna,topology='circular',
        features=[Feature(name='Generated insert',type='CDS',start=300,end=902)],
        primers=[Primer(name='Generated F',sequence='GGCC'+dna[300:322],start=300,end=322,strand=1),
                 Primer(name='Generated R',sequence='TTAA'+reverse_complement(dna[880:902]),start=880,end=902,strand=-1)])


class MigrationTests(unittest.TestCase):
    def test_units_and_published_crossover(self):
        # Independently evaluate Eq. 3.1 at N=m: exp(-N/m)=1/e.
        import math
        c=dict(DEFAULT_CONDITIONS);mu_l=1.99e-4*math.exp(-1.59);mu_s=2.98e-4
        expected=10*5*3600/(1/mu_l+(1/mu_s-1/mu_l)/math.e)
        self.assertAlmostEqual(estimated_migration_mm(10270,c),expected)

    def test_size_monotonicity(self):
        for concentration in (.5,.7,1,1.3,2,4):
            values=[estimated_migration_mm(size,dict(DEFAULT_CONDITIONS,agarose_percent=concentration)) for size in (100,500,1000,3000,10000,48000)]
            self.assertTrue(all(a>b for a,b in zip(values,values[1:])))

    def test_agarose_changes_actual_migration(self):
        values=[estimated_migration_mm(1000,dict(DEFAULT_CONDITIONS,agarose_percent=c)) for c in (.5,1,2,4)]
        self.assertTrue(all(a>b for a,b in zip(values,values[1:])))

    def test_time_and_field_units(self):
        base=estimated_migration_mm(3000,DEFAULT_CONDITIONS)
        self.assertAlmostEqual(estimated_migration_mm(3000,dict(DEFAULT_CONDITIONS,run_minutes=120)),2*base)
        self.assertAlmostEqual(estimated_migration_mm(3000,dict(DEFAULT_CONDITIONS,field_v_cm=2.5)),base/2)

    def test_buffer_has_no_fabricated_multiplier(self):
        self.assertEqual(estimated_migration_mm(1000,dict(DEFAULT_CONDITIONS,buffer='TAE')),estimated_migration_mm(1000,dict(DEFAULT_CONDITIONS,buffer='TBE')))

    def test_invalid_conditions_and_sizes(self):
        for key,value in [('agarose_percent',float('nan')),('run_minutes',0),('buffer','unknown'),('field_v_cm',True)]:
            with self.assertRaises(ValueError):validate_conditions(dict(DEFAULT_CONDITIONS,**{key:value}))
        for value in (True,-1,1.1,float('inf')):
            with self.assertRaises(ValueError):estimated_migration_mm(value,DEFAULT_CONDITIONS)


class PreparationTests(unittest.TestCase):
    def setUp(self):self.sequence=fixture();self.source=source_snapshot(self.sequence)

    def run_lane(self,**kwargs):return simulate_gel([self.source],[dict(empty_lane(),source=0,**kwargs)])[0]

    def test_digest_conserves_length_and_regions(self):
        result=self.run_lane(mode='digest',enzymes=['EcoRI','BamHI'])
        self.assertEqual(sum(b['size'] for b in result['bands']),2200)
        self.assertEqual(sum(b-a for band in result['bands'] for a,b in band['ranges']),2200)
        self.assertTrue(any(len(b['ranges'])==2 for b in result['bands']))
        self.assertEqual(len(result['sites']),2)

    def test_duplicate_enzymes_do_not_duplicate_fragments(self):
        self.assertEqual(self.run_lane(enzymes=['EcoRI'])['bands'],self.run_lane(enzymes=['EcoRI','EcoRI'])['bands'])

    def test_pcr_tails_are_included_once(self):
        result=self.run_lane(mode='pcr',primers=[p.sequence for p in self.sequence.primers])
        self.assertEqual([b['size'] for b in result['bands']],[610])
        self.assertEqual(result['bands'][0]['ranges'],[[300,902]])
        self.assertEqual(result['bands'][0]['tails'],[4,4])

    def test_missing_or_unmatched_primers_clear_bands(self):
        self.assertEqual(self.run_lane(mode='pcr',primers=['',''])['bands'],[])
        self.assertEqual(self.run_lane(mode='pcr',primers=['A'*20,'T'*20])['bands'],[])

    def test_ambiguous_primer_not_silently_stripped(self):
        result=self.run_lane(mode='pcr',primers=['N'*20,'T'*20])
        self.assertTrue(result['error']);self.assertFalse(result['bands'])

    def test_uncut_circular_is_not_plotted_as_linear(self):
        result=self.run_lane(mode='uncut');self.assertEqual(result['bands'][0]['conformation'],'supercoiled')
        self.assertEqual(result['bands'][0]['size'],2200);self.assertTrue(result['bands'][0]['illustrative'])

    def test_no_cut_digest_stays_circular(self):
        result=self.run_lane(mode='digest',enzymes=[]);self.assertEqual(result['bands'][0]['conformation'],'supercoiled');self.assertFalse(result['sites'])

    def test_uncut_linear_size(self):
        self.source['topology']='linear';self.assertEqual(self.run_lane(mode='uncut')['bands'][0]['size'],2200)

    def test_declared_methylation_is_passed_to_digest(self):
        self.source['chemistry']={'dam':'yes'}
        self.assertFalse(self.run_lane(enzymes=['MboI'])['sites']);self.assertEqual(self.run_lane(enzymes=['MboI'])['bands'][0]['conformation'],'supercoiled')
        self.source['chemistry']={'dam':'no'}
        self.assertTrue(self.run_lane(enzymes=['MboI'])['bands'])

    def test_isolation_keeps_true_monomer_lengths(self):
        bands=self.run_lane(mode='isolation')['bands']
        self.assertEqual({b['conformation'] for b in bands},{'supercoiled','linear','open_circle'})
        self.assertEqual([b['size'] for b in bands],[2200]*3)
        self.assertTrue(all(b['illustrative'] for b in bands))

    def test_default_isolation_typical_order(self):
        bands={b['conformation']:b for b in self.run_lane(mode='isolation')['bands']}
        self.assertGreater(bands['supercoiled']['mobility_factor'],bands['linear']['mobility_factor'])
        self.assertGreater(bands['linear']['mobility_factor'],bands['open_circle']['mobility_factor'])

    def test_dimer_has_two_monomers_and_source_region(self):
        from core.gel_simulation import DEFAULT_PLASMID_FORMS
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS);settings['dimer']['enabled']=True
        band=next(b for b in self.run_lane(mode='isolation',plasmid_forms=settings)['bands'] if b['conformation']=='dimer')
        self.assertEqual(band['size'],4400);self.assertEqual(band['ranges'],[[0,2200]])

    def test_custom_ratios_and_weights_are_retained_without_yield_claim(self):
        from core.gel_simulation import DEFAULT_PLASMID_FORMS
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS);settings['supercoiled'].update(mobility=1.7,weight=40)
        result=self.run_lane(mode='isolation',plasmid_forms=settings)
        self.assertEqual(result['bands'][0]['mobility_factor'],1.7);self.assertIn('not predicted',result['note'])

    def test_linear_source_cannot_be_isolated_as_plasmid(self):
        self.source['topology']='linear';result=self.run_lane(mode='isolation')
        self.assertTrue(result['error']);self.assertFalse(result['bands'])

    def test_no_selected_forms_or_nan_ratio_is_rejected(self):
        from core.gel_simulation import DEFAULT_PLASMID_FORMS,plasmid_forms
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS)
        for item in settings.values():item['enabled']=False
        with self.assertRaises(ValueError):plasmid_forms(dict(plasmid_forms=settings))
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS);settings['supercoiled']['mobility']=float('nan')
        with self.assertRaises(ValueError):plasmid_forms(dict(plasmid_forms=settings))

    def test_disabling_forms_does_not_remove_uncut_default_band(self):
        from core.gel_simulation import DEFAULT_PLASMID_FORMS
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS);settings['supercoiled']['enabled']=False
        self.assertEqual(len(self.run_lane(mode='isolation',plasmid_forms=settings)['bands']),2)
        self.assertEqual(self.run_lane(mode='uncut',plasmid_forms=settings)['bands'][0]['conformation'],'supercoiled')

    def test_empty_and_error_lanes_do_not_remove_valid_results(self):
        lanes=[empty_lane(),dict(empty_lane(),source=0,mode='pcr',primers=['N'*20,'A'*20]),dict(empty_lane(),source=0,enzymes=['EcoRI'])]
        result=simulate_gel([self.source],lanes)
        self.assertEqual(len(result),3);self.assertTrue(result[1]['error']);self.assertEqual(result[2]['bands'][0]['size'],2200)

    def test_snapshots_and_duplicate_lanes_are_independent(self):
        before=copy.deepcopy(self.sequence.to_dict());lane=dict(empty_lane(),source=0,enzymes=['EcoRI'])
        results=simulate_gel([self.source],[lane,copy.deepcopy(lane)]);results[0]['bands'].clear()
        self.assertTrue(results[1]['bands']);self.assertEqual(before,self.sequence.to_dict())
        self.source['features'][0]['name']='changed';self.assertEqual(self.sequence.features[0].name,'Generated insert')

    def test_archive_is_not_copied_into_gel(self):
        self.sequence.file_metadata={'original_bytes':'private archive'}
        self.assertNotIn('original_bytes',source_snapshot(self.sequence)['file_metadata'])

    def test_scene_round_trip_and_invalid_source_reference(self):
        data=dict(format='gge-gel',version=2,sources=[self.source],lane_settings=[dict(empty_lane(),source=0)],conditions=dict(DEFAULT_CONDITIONS),ladder=[10000,1000,100])
        self.assertEqual(validate_scene(data),data)
        data['lane_settings'][0]['source']=1
        with self.assertRaises(ValueError):validate_scene(data)

    def test_manual_equal_size_fragments_are_retained(self):
        result=simulate_gel([],[dict(empty_lane(),mode='manual',name='same sizes',sizes=[1000,1000,500])])[0]
        self.assertEqual([b['size'] for b in result['bands']],[1000,1000,500])

    def test_invalid_manual_input_cannot_save_old_sizes(self):
        from core.gel_simulation import validate_lane
        with self.assertRaises(ValueError):validate_lane(dict(empty_lane(),mode='manual',sizes=[1000],invalid_manual=True,manual_text='1000, typo'),0)

    def test_bounds(self):
        with self.assertRaises(ValueError):simulate_gel([], [empty_lane()]*27)
        from core.gel_simulation import validate_source
        bad=copy.deepcopy(self.source);bad['features'][0]['end']=2201
        with self.assertRaises(ValueError):validate_source(bad)


if __name__=='__main__':unittest.main()
