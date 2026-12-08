"""Portable interoperability checks built from generated reference data only."""
def run(window):
    import tempfile,struct
    from pathlib import Path
    from xml.etree.ElementTree import Element,SubElement,tostring
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from core.feature_sources import read_feature_reference,available_library
    from core.feature_library import FeatureLibrary
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from ui.feature_library_dialog import FeatureLibraryDialog
    checks=[]
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'generated-reference.ftrs';entries=[('Generated Kozak','misc_feature','GCCACCATGG'),('Generated IUPAC','misc_feature','ACGTRYSWKMBDHVNACGT'),('Generated coding feature','CDS','ATG'+'GCC'*35+'TAA')]
        root=Element('Features');dna=''
        for name,kind,text in entries:
            feature=SubElement(root,'Feature',name=name,type=kind,directionality='1');SubElement(feature,'Segment',range=f'{len(dna)+1}-{len(dna)+len(text)}');dna+=text
        def packet(kind,data):return bytes([kind])+struct.pack('>I',len(data))+data
        raw=packet(9,b'SnapGene'+struct.pack('>HHH',1,15,20))+packet(0,b'\x02'+dna.encode())+packet(10,tostring(root));path.write_bytes(raw)
        lib,report=read_feature_reference(path)
        assert report['source_features']==report['loaded_templates']==3 and not report['skipped'] and path.read_bytes()==raw
        saved=Path(folder)/'generated.ggefeatures';lib.save(saved);assert FeatureLibrary.load(saved).templates==lib.templates
        checks.append('generated annotated reference libraries import all supported entries and roundtrip short/IUPAC flags without changing the source')
        merged,report=available_library(path);assert len(merged.templates)>102 and report['source_features']==3
        checks.append('optional reference merging retains the independent catalogue and reads local reference contents in memory')
        codes=dict(zip('RYSWKMBDHVN',['A','C','C','A','G','A','C','A','A','A','A']))
        target=''.join(codes.get(c,c) for c in dna);core=CoreEngine();core.set_sequence(Sequence(seq=target,topology='linear'))
        dialog=FeatureLibraryDialog(core,lib,window);dialog.show();dialog.detect()
        try:
            for _ in range(500):
                QTest.qWait(30)
                if dialog.job.process is None:break
            names={f.name for f in dialog.results};assert {name for name,kind,text in entries}<=names,dialog.status.text()
            rows=[i for i,f in enumerate(dialog.results) if f.name in ('Generated Kozak','Generated IUPAC')]
            assert all(dialog.matches.item(i,0).checkState()==Qt.Unchecked for i in rows)
            dialog.set_visible_checks(True);assert all(dialog.matches.item(i,0).checkState()==Qt.Unchecked for i in rows)
            checks.append('packaged background detection reports short Kozak and concrete IUPAC-compatible matches with individual-review defaults')
            for i in rows:dialog.matches.item(i,0).setCheckState(Qt.Checked)
            dialog.apply();assert core.seq_str==target and core.sequence.features;core.undo();assert core.seq_str==target and not core.sequence.features
            checks.append('explicit short/reference feature addition is one undo step and leaves nucleotide DNA unchanged')
        finally:dialog.cleanup();dialog.reject();dialog.deleteLater()
    return checks
