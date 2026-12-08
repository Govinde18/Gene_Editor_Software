"""Generated-DNA gel workflow checks shared by source and packaged desktop runs."""
import random,copy,json
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from PySide6.QtCore import Qt
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from ui.gel_workspace import GelWorkspace


def run(parent=None,capture=None):
    rng=random.Random(215);dna=''.join(rng.choice('ACGT') for _ in range(2200)).replace('GAATTC','GACTTC').replace('GGATCC','GGCTCC')
    dna=dna[:100]+'GAATTC'+dna[106:1100]+'GGATCC'+dna[1106:]
    source=Sequence(name='Generated vector',seq=dna,topology='circular',features=[
        Feature(name='Generated promoter',type='promoter',start=200,end=290,color='#a3d4ee'),
        Feature(name='Generated insert',type='CDS',start=300,end=902,color='#7bc57b'),
        Feature(name='Generated marker',type='CDS',start=1250,end=1900,strand=-1,color='#e6ab75')],primers=[
        Primer(name='Insert.FOR',sequence='GGCC'+dna[300:322],start=300,end=322),
        Primer(name='Insert.REV',sequence='TTAA'+reverse_complement(dna[880:902]),start=880,end=902,strand=-1)])
    before=copy.deepcopy(source.to_dict());core=CoreEngine();core.set_sequence(source)
    w=GelWorkspace(core,parent);w.setWindowFlag(Qt.Window,True);w.resize(1180,760);w.show();QApplication.processEvents();checks=[]
    def wait():
        w.calculate()
        for _ in range(1000):
            QTest.qWait(20)
            if w.job.process is None:break
        assert w.results,w.status.text()
    try:
        wait();assert w.results[0]['bands'][0]['conformation']=='supercoiled'
        w.canvas.grab();assert any(lane==0 for rect,lane,index,band in w.canvas._hits)
        checks.append('selecting an uncut circular DNA source shows an illustrative supercoiled band with true length')
        if capture:capture(w,'gel-uncut-plasmid')
        w.mode.setCurrentIndex(w.mode.findData('isolation'));wait();w.canvas.grab()
        assert len(w.results[0]['bands'])==3 and len({round(w.canvas.band_y(b['size'],b['mobility_factor']),2) for b in w.results[0]['bands']})==3
        hits=[(rect,index) for rect,lane,index,band in w.canvas._hits if lane==0 and band.get('conformation')=='open_circle'];assert hits
        rect,index=hits[0];QTest.mouseClick(w.canvas,Qt.LeftButton,Qt.NoModifier,rect.center().toPoint());assert w.canvas.selected_record==index and 'Nicked' in w.status.text()
        checks.append('plasmid isolation separates same-length conformations and selects the clicked form rather than the first matching size')
        if capture:capture(w,'gel-plasmid-isolation')
        from core.gel_simulation import DEFAULT_PLASMID_FORMS
        settings=copy.deepcopy(DEFAULT_PLASMID_FORMS);settings['dimer']['enabled']=True;settings['supercoiled']['mobility']=1.45
        w.lane_settings[0]['plasmid_forms']=settings;wait();saved_forms=w.configuration();w.restore(json.loads(json.dumps(saved_forms)));wait()
        assert w.lane_settings[0]['plasmid_forms']==settings and any(b['size']==4400 for b in w.results[0]['bands'])
        checks.append('optional plasmid dimer uses twice the true DNA length and custom illustrative form settings survive saved workspace round-trip')
        w.mode.setCurrentIndex(w.mode.findData('digest'))
        w.lane_settings[0]['enzymes']=['EcoRI','BamHI'];w.select_lane(0);wait()
        assert sorted(b['size'] for b in w.results[0]['bands'])==[1000,1200]
        checks.append('gel background digest preserves all 2,200 source bases and circular wrap regions')
        w.duplicate();wait();assert w.selected==1 and w.lane_settings[0]==w.lane_settings[1]
        w.clear();wait();assert w.lane_settings[1]['source'] is None
        w.source.setCurrentIndex(1);w.mode.setCurrentIndex(w.mode.findData('pcr'))
        w.primer_combos[0].setCurrentIndex(1);w.primer_combos[1].setCurrentIndex(2);wait()
        assert [b['size'] for b in w.results[1]['bands']]==[610]
        assert w.primer_edits[0].text()==source.primers[0].sequence
        checks.append('gel saved-primer PCR includes both 5-prime tails once and leaves template DNA untouched')
        w.canvas.grab();w.select_band(1,610);assert w.preview._map_parts()==[(300,902)]
        checks.append('gel band selection highlights the matching annotated template region')
        if capture:capture(w,'gel-pcr')
        y=w.canvas.band_y(1000);w.agarose.setValue(1.5);assert w.canvas.band_y(1000)<y
        y=w.canvas.band_y(1000);w.run_slider.setValue(120);assert w.canvas.band_y(1000)>y
        checks.append('gel agarose percentage and run-time controls change distances without ladder renormalization')
        w.run_slider.setValue(60);w.agarose.setValue(1)
        w.preview.map.grab();hits=w.preview.map._primer_label_hits;assert hits
        w.primer_edits[0].clear();w.stop();w.preview.map.grab()
        rect,primer=next((rect,primer) for rect,primer in w.preview.map._primer_label_hits if primer.strand==1)
        QTest.mouseClick(w.preview.map,Qt.LeftButton,Qt.NoModifier,rect.center().toPoint());assert w.primer_edits[0].text()==source.primers[0].sequence
        checks.append('gel map primer labels populate ordered oligos directly')
        wait();saved=json.loads(json.dumps(w.configuration()));w.restore(saved);wait()
        w.select_lane(1);assert w.results[1]['bands'][0]['size']==610 and len(w.preview.map.sequence.features)==3
        checks.append('gel workspace JSON round-trip restores source features, primers, lane preparation and conditions')
        # Force a late result to be rejected after a lane edit.
        stale=copy.deepcopy(w.results);w.lane_settings[1]['primers']=['',''];w.schedule();w._completed(stale);assert not w.results
        checks.append('gel editing clears stale bands immediately and rejects obsolete worker completion')
        w.stop();w.restore(dict(format='gge-gel',version=1,lanes=[['Legacy',[100,1000,10000]]],ladder=[10000,1000,100],calibration=None));wait()
        assert w.lane_settings[0]['mode']=='manual' and len(w.results[0]['bands'])==3
        curve=dict(format='gge-gel-calibration',version=1,source='Generated test standards, not experimental data',conditions=dict(buffer='synthetic',agarose_percent=1,field_v_cm=5,run_minutes=40,gel_length_mm=100),points=[[100,80],[1000,50],[10000,20]])
        w.canvas.calibration=curve;w._refresh_migration();assert w.canvas.distance(1000)==50 and w.canvas.distance(50) is None
        assert not w.agarose.isEnabled() and not w.run_slider.isEnabled()
        checks.append('gel legacy files remain readable and measured standards lock conditions with no extrapolation')
        if capture:capture(w,'gel-measured')
        text=w.fragment_text();assert '10,000' not in text and '\t10000\t' in text
        w.canvas.inverted=True;assert not w.canvas.grab().isNull()
        checks.append('gel inverted rendering and tabular fragment export retain numeric sizes')
        assert source.to_dict()==before and not core.dirty
        checks.append('gel inspection, preparation and save/restore never mutate source DNA or annotations')
        return checks
    finally:w.stop();w.close();w.deleteLater();QApplication.processEvents()
