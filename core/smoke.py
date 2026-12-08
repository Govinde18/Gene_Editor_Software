"""A deterministic packaged-runtime verification path."""
import os
import json
import tempfile
from .engine import CoreEngine
from .commands import InsertCommand
from .sequence import Sequence
from .features import Feature
from .file_io.project import read_project
from smart_tools.alignment import align_dna

def run_packaged_check(window, output):
    from PySide6.QtWidgets import QApplication
    checks = []
    window._open_example()
    assert window.core.seq_len > 1000
    checks.append("bundled example")
    core = CoreEngine()
    core.set_sequence(Sequence(name="check", seq="AACCGTTA", topology="linear",
                              features=[Feature(name="test", start=1, end=5)]))
    core.do(InsertCommand(0, "A"))
    core.undo()
    assert core.seq_str == "AACCGTTA"
    checks.append("edit and undo")
    with tempfile.TemporaryDirectory() as folder:
        for ext in ["gge", "gb", "dna", "fasta"]:
            path = os.path.join(folder, "check." + ext)
            core.save(path)
            other = CoreEngine(); other.load_file(path)
            assert other.seq_str == core.seq_str
            checks.append(ext + " roundtrip")
    assert align_dna("AACCGTTA", "TAACGGTT").identity == 100
    checks.append("Biopython reverse-complement alignment")
    from restriction.digest import RestrictionDigestEngine
    result = RestrictionDigestEngine(core).digest(["EcoRI"])
    assert sum(result.fragment_sizes) == core.seq_len
    checks.append("restriction digest")
    from smart_tools.msa import align_multiple
    msa = align_multiple(["reference", "sample1", "sample2"], ["ACGTCAGT", "ACGTTCAGT", "ACGTCGT"])
    assert [row.replace("-", "") for row in msa.rows] == ["ACGTCAGT", "ACGTTCAGT", "ACGTCGT"]
    checks.append("multiple sequence alignment")
    from primer_design.tm_calculator import tm_nearest_neighbor
    assert tm_nearest_neighbor("CGTTCCAAAGATGTGGGCATGAGCTTAC", primer_conc=50e-9, mg_conc=0, dntp_conc=0) == 59.8
    checks.append("reference thermodynamic Tm")
    from pathlib import Path
    import sys
    from core.chromatogram import load_chromatogram
    from ui.chromatogram_dialog import ChromatogramDialog
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent.parent))
    fixture = base / "reference" / "310.ab1" if getattr(sys, "frozen", False) else base / "tests" / "fixtures" / "310.ab1"
    trace = load_chromatogram(str(fixture))
    assert len(trace.sequence) == 868
    dialog = ChromatogramDialog()
    dialog.set_trace(trace)
    dialog.show()
    QApplication.processEvents()
    assert not dialog.canvas.viewport().grab().isNull()
    dialog.close()
    checks.append("real ABI trace import and rendering")
    from smart_tools.sequence_tracks import six_frame_cells,find_orfs_top_coordinates
    assert list(six_frame_cells("ATGAAATAA",0,9,1)) == [(1,"M"),(4,"K"),(7,"*")]
    assert any(orf.start==12 and orf.end==21 for orf in find_orfs_top_coordinates("AAATAACCCCCCATG",True,9))
    checks.append("standard-code translations and circular ORF coordinates")
    assert list(six_frame_cells("ATATGAAGA",0,9,1,2))==[(1,"M"),(4,"W"),(7,"*")]
    checks.append("alternative genetic-code translation")
    from core.feature_library import FeatureLibrary,template_from_feature
    template_dna="ACGATTCAGGCTAACGTGCA"
    library=FeatureLibrary([dict(name="synthetic library feature",sequence=template_dna)])
    assert library.detect(Sequence(seq="AAA"+template_dna,topology="linear"))[0].start==3
    checks.append("custom exact-match feature detection")
    menus=[action.text().replace("&","") for action in window.menuBar().actions()]
    assert menus==["File","Edit","View","Enzymes","Features","Primers","Actions","Tools","Window","Help"]
    checks.append("familiar menu order")
    from ui.map_widget import MapCanvas
    from PySide6.QtCore import QEventLoop, QTimer
    zoom_canvas=MapCanvas();zoom_canvas.show();QApplication.processEvents()
    zoom_loop=QEventLoop();zoom_timeout=QTimer();zoom_timeout.setSingleShot(True);zoom_timeout.timeout.connect(zoom_loop.quit)
    zoom_canvas._zoom_animation.finished.connect(zoom_loop.quit)
    zoom_canvas.zoom(1.12);zoom_canvas.zoom(1.12)
    assert abs(zoom_canvas._zoom_target-1.12**2)<1e-8
    zoom_timeout.start(1_000);zoom_loop.exec();zoom_timeout.stop()
    assert abs(zoom_canvas._zoom-zoom_canvas._zoom_target)<0.01
    zoom_canvas.close()
    checks.append("eased map zoom animation")
    from ui.main_window import NAV_SEQ
    tab=window.current_tab();tab.set_nav(NAV_SEQ)
    tab.seq_viewer._frame_actions[1].setChecked(True)
    tab.seq_viewer._act_orfs.setChecked(True)
    tab.seq_viewer._act_colors.setChecked(True)
    checks.append("sequence display controls")
    # Click actual painted annotation and residue cells, as in the desktop UI.
    from PySide6.QtCore import Qt,QPoint
    from PySide6.QtTest import QTest
    tab.core.set_sequence(Sequence(name="synthetic selection",seq="ATGAAATAA",
        topology="linear",features=[Feature(type="CDS",name="test CDS",start=0,end=9)]))
    QApplication.processEvents()
    canvas=tab.seq_viewer.canvas()
    _,rect=next(canvas._feature_geometry(0,9))
    QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,rect.center().toPoint())
    assert tab.seq_viewer.get_selected_ranges()==[(0,9)]
    assert tab.nav_index()==NAV_SEQ and tab.map.canvas._selection==(0,9)
    checks.append("feature click selects linked DNA")
    cell=next(canvas._translation_geometry(0,9))
    QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,cell[-1].center().toPoint())
    assert canvas.selected_protein()=="M" and canvas.selected_coding_dna()=="ATG"
    assert tab.seq_viewer.get_selected_ranges()==[(0,3)]
    canvas.select_translation()
    assert canvas.selected_protein()=="MK*" and not tab.core.dirty
    checks.append("selectable amino acids and codons")
    tab.seq_viewer._frame_actions[1].setChecked(False)
    tab.core.set_sequence(Sequence(name="synthetic translation coverage",seq="CCCATGAAATAACCC",
        topology="linear",features=[Feature(type="CDS",name="short CDS",start=3,end=12)]))
    assert canvas._visible_frames=={1}
    frame_cells=[cell for cell in canvas._translation_geometry(0,15) if cell[0]==("frame",1)]
    assert [cell[2] for cell in frame_cells]==list("PMK*P")
    checks.append("whole-sequence translation outside annotated CDS")
    tab.seq_viewer._set_translation_frames((1,2,3,-1,-2,-3))
    assert len(canvas._visible_frames)==6
    canvas._choose_protein(("frame",-2),1)
    assert sum(b-a for a,b in canvas.selected_ranges())==3 and not tab.core.dirty
    checks.append("six-frame presets and reverse codon selection")
    from cloning.gibson_plan import plan_gibson
    vector=Sequence(name="synthetic Gibson",seq="ACGTCAGT"*50,topology="circular")
    plan=plan_gibson(vector,[("one","GCTAGCAT"*10),("two","TACGATCG"*10)],100)
    assert plan.product.seq==vector.seq[:100]+"GCTAGCAT"*10+"TACGATCG"*10+vector.seq[100:]
    assert len(plan.primers)==4 and len(plan.junctions)==3
    checks.append("ordered Gibson PCR-tail plan")
    from cloning.in_fusion import plan_in_fusion
    fusion=plan_in_fusion(vector,[("synthetic insert","GCTAGCAT"*10)],100)
    assert fusion.product.seq==vector.seq[:100]+"GCTAGCAT"*10+vector.seq[100:]
    assert len(fusion.primers)==2 and fusion.overlap==15 and "In-Fusion" in fusion.report()
    checks.append("In-Fusion homology plan")
    tab.core.set_sequence(vector)
    gibson=tab.cloning_panel._gibson
    gibson._insert.text.setPlainText("GCTAGCAT"*10)
    gibson._workflow.preview()
    assert gibson._workflow.assemble_button.isEnabled()
    assert gibson._workflow.tabs.tabText(gibson._workflow.tabs.currentIndex())=="Product"
    assert len(gibson._workflow._product)==480
    checks.append("staged cloning product preview")
    in_fusion=tab.cloning_panel._in_fusion
    in_fusion._insert.text.setPlainText("GCTAGCAT"*10)
    in_fusion._lin_mode.setCurrentIndex(0);in_fusion._lin_pos.setValue(101)
    in_fusion._workflow.preview()
    assert in_fusion._workflow.assemble_button.isEnabled()
    assert "In-Fusion" in in_fusion._workflow._report
    checks.append("staged In-Fusion product preview")
    nebuilder=tab.cloning_panel._nebuilder
    nebuilder._insert.text.setPlainText("GCTAGCAT"*10)
    nebuilder._preparation.setCurrentIndex(1);nebuilder._allocation.setCurrentIndex(1)
    nebuilder._workflow.preview()
    assert nebuilder._workflow.assemble_button.isEnabled() and len(nebuilder._designed)==4
    assert "NEBuilder HiFi" in nebuilder._workflow._report
    checks.append("NEBuilder HiFi split-overlap vector PCR preview")
    from PySide6.QtWidgets import QTableWidgetItem
    gg=tab.cloning_panel._gg;gg._input_mode.setCurrentIndex(1)
    for i in range(2):
        gg._add_row();gg._table.setItem(i,1,QTableWidgetItem("GCTAGCAT"*10))
    gg._fill_overhangs();gg._workflow.preview()
    assert gg._workflow.assemble_button.isEnabled() and gg._primers.rowCount()==4
    assert len(gg._workflow._product)==168
    assert "unavailable" in gg._workflow._report
    checks.append("Golden Gate PCR primer preparation and product preview")
    tab.core.set_sequence(Sequence(name="Synthetic RE vector",seq="GAATTC"+"ACGT"*20+"GAATTC"+"GCTA"*35,topology="circular"))
    retool=tab.cloning_panel._re;retool._v1.setCurrentText("EcoRI");retool._v2.setCurrentIndex(0)
    retool._insert.text.setPlainText("TTTTGAATTC"+"AGCT"*16+"GAATTCTTTT")
    retool._workflow.preview();assert not retool._workflow.assemble_button.isEnabled()
    retool._pairs.setCurrentIndex(1);retool._workflow.preview()
    assert retool._workflow.assemble_button.isEnabled()
    checks.append("explicit restriction fragment selection and ligation preview")
    left,right="CCGTACAAAGG","AACTTGTACGG"
    def gateway_doc(name,family,cargo,circular):
        seq="AAAA"+left+cargo+right+"CCCC"
        return Sequence(name=name,seq=seq,topology="circular" if circular else "linear",features=[
            Feature(name=f"att{family}1",start=4,end=4+len(left),strand=1),
            Feature(name=f"att{family}2",start=4+len(left)+len(cargo),end=len(seq)-4,strand=-1)])
    tab.core.set_sequence(gateway_doc("Synthetic annotated vector","P","TTTT",True))
    donor=gateway_doc("Synthetic annotated donor","B","ATGAAATAA",False)
    gateway=tab.cloning_panel._gateway;gateway._reaction.setCurrentText("BP")
    gateway._insert.text.setPlainText(donor.seq);gateway._insert._source_sequence=donor
    gateway._workflow.preview()
    assert gateway._workflow.assemble_button.isEnabled()
    assert {f.name for f in gateway._workflow._product.features}=={"attL1","attL2"}
    checks.append("Gateway annotated BP hybrid-site preview")
    tab.core.set_sequence(Sequence(name="Synthetic prepared TOPO core",seq="ACGT"*40,topology="linear"))
    topo=tab.cloning_panel._topo;topo._insert.text.setPlainText("GCTAGCAT"*10)
    topo._activated.setChecked(True);topo._workflow.preview()
    assert topo._workflow.assemble_button.isEnabled() and len(topo._workflow._product)==240
    topo._phosphate.setChecked(True);topo._workflow.preview()
    assert not topo._workflow.assemble_button.isEnabled()
    checks.append("TOPO prepared-end preview and phosphate rejection")
    from cloning.tail_cloning import plan_tail_cloning
    gc,report=plan_tail_cloning(vector,"GCTAGCAT"*10,100,method="GC",vector_phosphate="yes",insert_phosphate="yes")
    assert gc.seq==vector.seq[:100]+"C"+"GCTAGCAT"*10+"G"+vector.seq[100:]
    checks.append("GC tail-cloning exact product")
    from core.chemistry import validate_chemistry
    prepared=Sequence(name="Synthetic chemistry",seq="ACGATCAAGATC",topology="linear",chemistry=validate_chemistry({"dam":"yes"}))
    tab.core.set_sequence(prepared)
    assert RestrictionDigestEngine(tab.core).digest(["MboI"]).n_cuts==0
    from ui.molecular_tools import ChemistryDialog,MolecularToolsDialog
    chemistry=ChemistryDialog(tab.core,window);chemistry.show();QApplication.processEvents()
    assert not chemistry.grab().isNull();chemistry.close()
    checks.append("declared methylation digest filtering and preparation dialog")
    exception=Feature(name="Synthetic Sec",type="CDS",start=0,end=9,qualifiers={"transl_except":"(pos:4..6,aa:Sec)","gge_translation_number_start":"101"})
    tab.core.set_sequence(Sequence(seq="ATGTGATAA",features=[exception],topology="linear"))
    from smart_tools.translation_exceptions import translated_codons
    assert ''.join(a for a,_ in translated_codons(tab.core.sequence,exception))=="MU*"
    assert any(cell[0]=="U" for feature,cells in tab.seq_viewer.canvas()._coding_tracks for cell in cells.values())
    checks.append("explicit translation exception and selectable residue track")
    from core.common_features import starter_library
    motifs=starter_library()
    assert len(motifs.templates)==6
    assert motifs.detect(Sequence(seq="AAA"+motifs.templates[0]["sequence"]+"CCC",topology="linear"))
    checks.append("bundled reviewed common-feature starter motifs")
    from cloning.pcr_workflows import silent_site_candidates
    silent=Sequence(seq="ATGGAATTTGCTGCTTAA",topology="linear",features=[Feature(type="CDS",start=0,end=18)])
    assert silent_site_candidates(silent,silent.features[0],"EcoRI")
    tab.core.set_sequence(silent)
    molecular=MolecularToolsDialog(tab.core,window,3);molecular.show();QApplication.processEvents()
    assert not molecular.grab().isNull();molecular.close()
    checks.append("silent site proposal and molecular tools render")
    tab.core.set_sequence(vector)
    # Exercise the same child-process path used by the actual windowed build.
    from ui.analysis_job import AnalysisJob
    from PySide6.QtCore import QEventLoop, QTimer
    import random
    rng = random.Random(812)
    reference = "".join(rng.choice("ACGT") for _ in range(350))
    project_folder=tempfile.TemporaryDirectory(prefix="govinde-search-check-")
    from core.file_io.project import write_project
    write_project(Sequence(name="Synthetic project search",seq="ATGAAA",topology="linear"),os.path.join(project_folder.name,"search.gge"),[])
    for kind, args in [
        ("coverage", dict(reference=reference, names=["synthetic"], sequences=[reference[20:150]])),
        ("msa", dict(names=["a", "b"], sequences=["ACGTACGT", "ACGTTCGT"])),
        ("pairwise", dict(reference="AACCGTTA", query="TAACGGTT")),
        ("protein_pairwise",dict(reference="MAEGHKKWYYFCL",query="MAEGHKKWYYFCL")),
        ("project_search",dict(folder=project_folder.name,query="ATG",mode="dna")),
        ("indexed_project_search",dict(folder=project_folder.name,query="ATG",mode="dna",index_path=os.path.join(project_folder.name,'index.sqlite'),overlays=[])),
        ("rna_fold",dict(sequence='GGGAAACCC',temperature=37.0,salt_m=1.021,ensemble=True)),
        ("molecular_tools",dict(action="primer_analysis",parameters=dict(sequence="GCGCGCAAAAAGCGCGC"))),
        ('primer_library',dict(sequence=Sequence(seq=reference,topology='circular').to_dict(),entries=[dict(name='synthetic primer',sequence=reference[20:40])])),
        ("features",dict(sequence=Sequence(seq="AAA"+template_dna,topology="linear").to_dict(),templates=library.templates))]:
        loop = QEventLoop()
        job = AnalysisJob(window)
        received, errors = [], []
        job.succeeded.connect(lambda value: (received.append(value), loop.quit()))
        job.failed.connect(lambda value: (errors.append(value), loop.quit()))
        timeout = QTimer(); timeout.setSingleShot(True); timeout.timeout.connect(loop.quit)
        timeout.start(15_000)
        job.start(kind, **args)
        loop.exec(); timeout.stop(); job.cancel()
        from core.distribution_profile import public_build,rna_folding_available
        if kind=='rna_fold' and not rna_folding_available():
            assert errors and not received and 'unavailable in this distribution' in errors[0],errors
            from core.rna import rna_hash
            rna_prediction=dict(reference_sha256=rna_hash('GGGAAACCC'),structure='(((...)))',mfe_kcal_mol=0,
                temperature_c=37,salt_m=1.021,engine='Generated saved-structure fixture',model='Read/write fixture only; no RNA folding calculation')
            checks.append('public distribution refuses unavailable RNA folding without fabricating a prediction')
            continue
        assert received and not errors, (kind, errors)
        if kind == "coverage":
            assert received[0]["covered"] == 130
            tab.core.new_sequence("synthetic alignment display",reference,"linear")
            tab.seq_viewer.set_read_alignment(received[0])
            QApplication.processEvents()
            panel=tab.seq_viewer._read_alignment
            assert len(panel.reads)==1 and panel.reads[0]["cells"][20]==reference[20]
            tab.seq_viewer.goto(42)
            assert panel.canvas.position==42
            assert not panel.canvas.viewport().grab().isNull()
            checks.append("linked inline read alignment")
        elif kind in ("pairwise","protein_pairwise"): assert received[0]["identity"] == 100
        elif kind=="msa": assert len(received[0]["rows"]) == 2
        elif kind=='primer_library':assert len(received[0]['sites'])==1 and received[0]['sites'][0]['primer']['start']==20
        elif kind=="molecular_tools":assert "Primer3 thermodynamic" in received[0]["report"] and "kcal/mol" in received[0]["report"]
        elif kind=='rna_fold':
            assert received[0]['structure']=='(((...)))' and received[0]['pair_probabilities']
            rna_prediction=received[0]
        elif kind=='indexed_project_search':assert received[0]['complete'] and len(received[0]['hits'])==1
        elif kind=="project_search":
            result=received[0]
            assert result["complete"] and len(result["hits"])==1
            assert window._open_project_hit(result["hits"][0])
            assert window.current_viewer().get_selected_range()==(0,3)
            window._close_tab(window._tabs.currentIndex())
            from ui.project_search_dialog import ProjectSearchDialog
            search=ProjectSearchDialog(project_folder.name,window);search.completed(result);search.show();QApplication.processEvents()
            assert search.table.rowCount()==1 and not search.grab().isNull()
            search.close();checks.append("project search result navigation and render")
        else: assert len(received[0]["features"])==1
        checks.append("packaged background " + kind)
    project_folder.cleanup()
    from ui.sequence_display_controls import orfs_only,apply_dna_color,set_color_mode,populate_enzyme_menu
    tab.core.set_sequence(Sequence(name="synthetic sidebar checks",seq="ATG"+"AAA"*30+"TAA",topology="linear"))
    tab.set_nav(NAV_SEQ)
    assert set(tab.seq_viewer._sidebar_arrows)=={"enzymes","features","primers","translations","colors"}
    orfs_only(tab.seq_viewer)
    assert tab.seq_viewer.canvas()._coding_tracks and not tab.seq_viewer.canvas()._visible_frames
    checks.append("sidebar arrows and ORFs-only translation")
    from ui.sequence_display_dialogs import TranslationOptionsDialog,ORFSummaryDialog
    options=TranslationOptionsDialog(tab.seq_viewer);options.show();QApplication.processEvents()
    assert not options.grab().isNull();options.close()
    summary=ORFSummaryDialog(tab.seq_viewer.canvas()._orfs,tab.seq_viewer);summary.show();QApplication.processEvents()
    assert summary.table.rowCount()>0 and not summary.grab().isNull();summary.close()
    checks.append("translation options and ORF summary dialogs")
    apply_dna_color(tab.seq_viewer,[(3,12)],"#e04467",1)
    assert tab.map.canvas._color_regions()==tab.core.sequence.dna_colors
    tab.core.do(InsertCommand(5,"GC"));set_color_mode(tab.seq_viewer,"History Colors")
    assert tab.core.sequence.history_colors
    tab.core.undo()
    assert not tab.core.sequence.history_colors
    checks.append("custom and local history DNA colours with undo")
    populate_enzyme_menu(tab.seq_viewer,tab.seq_viewer._sidebar_menus["enzymes"])
    tab.restriction_panel.select_set("Nonredundant Commercial")
    assert tab.restriction_panel._table.rowCount()>0
    checks.append("commercial and nonredundant enzyme dropdown")
    from core.primers import Primer
    from ui.hybridization_dialog import HybridizationDialog
    tab.core.sequence.primers=[Primer(name="synthetic primer",sequence="ACGTCAGATCGTACCTGACG")]
    tab.core.set_sequence(Sequence(name="synthetic hybridization",seq="GGGACGTCAGATCGTACCTGACGCCC",topology="linear",primers=tab.core.sequence.primers))
    hybrid=HybridizationDialog(tab.core,window);hybrid.tm.setValue(-50);hybrid.apply()
    assert tab.core.sequence.hybridization["enabled"] and tab.core.sequence.primers[0].is_bound
    assert tab.seq_viewer.canvas()._display_primers
    hybrid.close();checks.append("primer hybridization preview apply and display")
    from core.protein import ProteinRecord,read_protein,translate_dna
    protein=window._show_protein(ProteinRecord(name="Synthetic protein",sequence="MAEGHKKWYYFCL*"))
    QApplication.processEvents()
    protein.find.setText("KKW");protein.find_next()
    assert protein.sequence_view.textCursor().selectedText()=="KKW"
    assert protein.properties.rowCount()>2 and not protein.grab().isNull()
    with tempfile.TemporaryDirectory() as folder:
        path=os.path.join(folder,"protein.ggp")
        assert protein._save_to(path)
        assert read_protein(path).sequence=="MAEGHKKWYYFCL*"
    protein.close();checks.append("protein workspace native save search and render")
    assert translate_dna("TTATTTCAT",-1)[0]=="MK*"
    assert translate_dna("ATGTGA",1,2)[0]=="MW"
    checks.append("signed-frame protein creation with genetic code")
    from core.recovery import RecoveryStore
    import uuid
    with tempfile.TemporaryDirectory() as folder:
        previous=RecoveryStore(folder)
        old=previous.write(uuid.uuid4().hex,"dna",Sequence(name="Synthetic recovered DNA",seq="ACGTACGT",topology="linear").to_dict())
        previous.close()
        manager=window.enable_recovery(folder,review=False)
        QTimer.singleShot(50,lambda:QApplication.activeModalWidget().accept())
        manager.review()
        restored=window.current_tab()
        assert restored.core.sequence.name=="Synthetic recovered DNA" and restored.core.dirty
        assert restored.core.file_path is None and not old.exists()
        assert list(manager.store.folder.glob("*.json"))
        manager.finish();restored.core._set_dirty(False)
        window._close_tab(window._tabs.currentIndex())
    checks.append("reviewed recovery into independent unsaved DNA")
    annotation=Feature(name="Synthetic delete check",start=3,end=12)
    tab.core.set_sequence(Sequence(name="Synthetic annotation safety",seq="ACGT"*20,features=[annotation],topology="linear"))
    tab.seq_viewer.select_feature(annotation)
    assert tab.seq_viewer.canvas().delete_annotation_selection()
    assert tab.core.seq_str=="ACGT"*20 and not tab.core.sequence.features
    tab.core.undo();assert tab.core.sequence.features
    checks.append("annotation deletion preserves DNA with undo")
    from dataclasses import replace
    with tempfile.TemporaryDirectory() as folder:
        tab.core.set_sequence(Sequence(name="Synthetic batch save",seq="ACGT",topology="linear"),os.path.join(folder,"dna.gge"))
        tab.core.do(InsertCommand(0,"AAA"))
        protein=window._show_protein(ProteinRecord(name="Synthetic batch protein",sequence="MKK"),os.path.join(folder,"protein.ggp"))
        protein.document.update(replace(protein.document.record,notes="batch save check"));protein.refresh()
        assert window._save_documents([tab,protein])
        assert not tab.core.dirty and not protein.document.dirty
        assert os.path.isfile(tab.core.file_path) and os.path.isfile(protein.document.path)
        protein.close()
    checks.append("save modified DNA and protein documents together")
    from core.release import VERSION,support_information
    assert support_information()["version"]==VERSION
    checks.append("versioned preview support information")
    from ui.sequence_orientation_dialog import SequenceOrientationDialog
    feature=Feature(name="Synthetic orientation CDS",type="CDS",start=3,end=15)
    tab.core.set_sequence(Sequence(name="Synthetic orientation preview",seq="CCCATGAAACCCTAAAGGG",features=[feature],topology="circular"))
    before=tab.core.sequence.to_dict()
    orientation=SequenceOrientationDialog(tab.core.sequence,"rotate_origin",7,window)
    orientation.show();QApplication.processEvents()
    assert orientation.result is not None and not orientation.grab().isNull()
    orientation.close()
    assert tab.core.orient_sequence("rotate_origin",7)
    tab.core.undo();assert tab.core.sequence.to_dict()==before
    assert tab.core.orient_sequence("reverse_complement")
    tab.core.undo();assert tab.core.sequence.to_dict()==before
    checks.append("whole-document orientation preview and exact undo")
    from core.rna import RNARecord,save_rna,load_rna
    from core.alignment_io import write_alignment,read_alignment
    from core.collection_project import save_collection,load_collection
    from core.experiment_history import unpack_snapshot
    from core.gel_calibration import migration_mm
    from ui.gel_workbench import GelWorkbench
    from ui.publication_export import export_sequence_pdf,export_widget
    from core.workspace_state import capture_tab
    from copy import deepcopy
    with tempfile.TemporaryDirectory() as folder:
        curve=dict(format='gge-gel-calibration',version=1,source='Synthetic verification, not measured experimental data',
          conditions=dict(buffer='synthetic',agarose_percent=1,field_v_cm=5,run_minutes=40,gel_length_mm=100),points=[[100,80],[1000,50],[10000,20]])
        assert migration_mm(1000,curve)==50 and migration_mm(10,curve) is None
        gel=GelWorkbench([('Synthetic lane',[100,1000,10000])],window);gel.canvas.calibration=curve;gel.update_scene();gel.show();QApplication.processEvents()
        assert not gel.grab().isNull();export_widget(gel.canvas,os.path.join(folder,'gel.svg'));gel.close()
        checks.append('measured interpolation boundaries and vector gel output')
        tab.core.new_sequence('Synthetic linked history','ACGT'*100,'linear');tab.core.do(InsertCommand(2,'A'))
        graph=tab.core.experiment_history;assert unpack_snapshot(graph['nodes'][0]['snapshot']).seq=='ACGT'*100
        tab.seq_viewer.goto(40);tab.seq_viewer.canvas()._select_parts([(40,45)])
        tab.core.save(os.path.join(folder,'context.gge'));other=CoreEngine();other.load_file(os.path.join(folder,'context.gge'))
        assert other.sequence.workspace['ranges']==[[40,45]] and len(other.experiment_history['nodes'])>=2
        checks.append('native linked history and editor-context persistence')
        rna=RNARecord(name='Synthetic RNA',sequence='GGGAAACCC',analysis=rna_prediction)
        path=os.path.join(folder,'rna.ggrna');save_rna(rna,path);assert load_rna(path)==rna
        workspace=window._show_rna(rna,path);workspace.select_base(2);assert workspace.text.textCursor().selectedText()=='G'
        workspace._close_approved=True;workspace.close()
        checks.append('saved RNA structure, native document and linked selection' if not rna_folding_available() else 'bundled RNA prediction, native document and linked selection')
        alignment=dict(format='gge-alignment',version=1,names=['a','b'],rows=['AC-GT','ACCGT'],molecule='DNA')
        for ext in ('.ggealign','.aln','.sto','.phy','.nex','.afa'):
            path=os.path.join(folder,'alignment'+ext);write_alignment(alignment,path);assert read_alignment(path)['rows']==alignment['rows']
        checks.append('six alignment interchange formats')
        managed=window._show_alignment(alignment);managed.start.setValue(2);managed.end.setValue(4);managed.select_range()
        assert managed.text.textCursor().selectedText()=='C-G'
        managed.copy_columns();assert '>a\nC-G' in QApplication.clipboard().text()
        managed.trim();assert managed.data['rows']==['C-G','CCG'];managed.step(False);assert managed.data['rows']==alignment['rows']
        checks.append('managed alignment selection, copy, trim and undo')
        managed.document.path=os.path.join(folder,'managed.ggealign');assert window._save_documents([managed])
        assert not managed.document.dirty
        reopened=window._show_alignment(read_alignment(managed.document.path),managed.document.path)
        assert (reopened.start.value(),reopened.end.value())==(2,4) and not reopened.document.dirty
        checks.append('alignment Save All and native selection restoration')
        from core.recovery import RecoveryStore
        store=RecoveryStore(os.path.join(folder,'alignment-recovery'));store.write('a'*32,'alignment',managed.snapshot());store.close()
        review=RecoveryStore(os.path.join(folder,'alignment-recovery'))
        try:
            records=review.discover();recovered,_=review.read(records[0]);assert recovered['workspace']['start']==1
        finally:review.close(clean=True)
        checks.append('alignment recovery payload and editor context')
        from ui.msa_dialog import MSADialog
        from dataclasses import asdict
        dialog=MSADialog(window);dialog.alignment_requested.connect(window._show_alignment)
        dialog.completed(asdict(align_multiple(['r','s'],['ACGTAC','ACGAC'])));dialog.open_document()
        msa_workspace=window._alignment_windows[-1];assert msa_workspace.document.dirty and msa_workspace.data['rows']==dialog.result.rows
        for item in (managed,reopened,msa_workspace):item._close_approved=True;item.close()
        dialog.deleteLater();checks.append('calculated MSA to independent managed document')
        entries=[dict(kind='dna',record=tab.core.sequence.to_dict(),construct_history=deepcopy(graph)),dict(kind='rna',record=rna.to_dict()),dict(kind='alignment',record=alignment)]
        path=os.path.join(folder,'mixed.ggecollection');save_collection(path,entries);assert len(load_collection(path)['entries'])==3
        checks.append('portable mixed-document collection')
        layout=export_sequence_pdf(Sequence(name='Synthetic multipage',seq='ACGT'*1500),os.path.join(folder,'sequence.pdf'),translations=False)
        assert layout['pages']>1 and os.path.getsize(os.path.join(folder,'sequence.pdf'))>2000
        checks.append('complete multipage vector sequence PDF')
        from ui.view_state import capture_display
        from smart_tools.coverage import review_reads
        rng=random.Random(171);pref_dna=''.join(rng.choice('ACGT') for _ in range(180))
        tab.core.new_sequence('Synthetic view restoration',pref_dna,'linear');v=tab.seq_viewer
        v.set_read_alignment(review_reads(pref_dna,['first','second'],[pref_dna[10:60],pref_dna[90:150]]))
        v._read_alignment.selector.setCurrentIndex(2);v._read_alignment.matches.setChecked(True);v._read_alignment.highlight.setChecked(False)
        v._set_translation_frames((-1,-2,-3));v._act_three.setChecked(True);v._act_align.setChecked(False)
        v._canvas.set_line_width(70);v._genetic_code=2;v._orf_minimum=30;v._act_orfs.setChecked(True);v._act_minimap.setChecked(False);v._apply_options()
        tab.restriction_panel.restore_display_choice(dict(set='Common cloning enzymes',checked=['EcoRI','BamHI']))
        expected=capture_display(tab);path=os.path.join(folder,'preferences.gge');tab.core.save(path)
        opened=window.new_tab();opened.core.load_file(path)
        assert capture_display(opened)==expected and not opened.core.dirty
        assert opened.seq_viewer._canvas._visible_frames=={-1,-2,-3} and opened.seq_viewer._width_group.checkedAction().data()==70
        checks.append('native translation, ORF, enzyme and layout preferences')
        assert opened.seq_viewer._read_alignment.selector.currentIndex()==2 and opened.seq_viewer._read_alignment.isHidden()
        assert opened.seq_viewer._read_alignment.matches.isChecked() and not opened.seq_viewer._read_alignment.highlight.isChecked()
        checks.append('hidden read-review preferences and selected read restoration')
        opened.seq_viewer._act_comp.setChecked(False);assert not opened.core.dirty
        assert capture_display(opened)!=opened._saved_display_state
        checks.append('display-only preferences independent of sequence dirty state')
        legacy=json.load(open(path,encoding='utf-8'));legacy['sequence']['workspace'].pop('display')
        legacy_path=os.path.join(folder,'legacy-context.gge')
        with open(legacy_path,'w',encoding='utf-8') as stream:json.dump(legacy,stream)
        older=window.new_tab();older.core.load_file(legacy_path);assert older.core.seq_str==pref_dna
        older.core._set_dirty(False);checks.append('legacy native context without display preferences')
    from core.expansion_smoke import run as run_expansion
    checks.extend(run_expansion(window))
    from core.domain_primer_smoke import run as run_domain_primer
    checks.extend(run_domain_primer(window))
    from core.alignment_evidence_smoke import run as run_alignment_evidence
    checks.extend(run_alignment_evidence(window))
    from core.pcr_review_smoke import run as run_pcr_review
    checks.extend(run_pcr_review(window))
    from core.library_review_smoke import run as run_library_review
    checks.extend(run_library_review(window))
    from core.saved_review_smoke import run as run_saved_review
    checks.extend(run_saved_review(window))
    from core.pcr_products_smoke import run as run_pcr_products
    checks.extend(run_pcr_products(window))
    from core.cloning_interface_smoke import run as run_cloning_interface
    checks.extend(run_cloning_interface(window))
    from core.feature_gibson_smoke import run as run_feature_gibson
    checks.extend(run_feature_gibson(window))
    from core.local_feature_smoke import run as run_local_feature_references
    checks.extend(run_local_feature_references(window))
    from core.daily_review_smoke import run as run_daily_review
    checks.extend(run_daily_review(window))
    from core.cloning_design_smoke import run as run_cloning_design
    checks.extend(run_cloning_design(window))
    from core.lazy_cloning_smoke import run as run_lazy_cloning
    checks.extend(run_lazy_cloning(window))
    from core.primer_browser_smoke import run as run_primer_browser
    checks.extend(run_primer_browser(window))
    from core.golden_gate_annotation_smoke import run as run_golden_gate_annotations
    checks.extend(run_golden_gate_annotations(window))
    from core.golden_gate_workspace_smoke import run as run_golden_gate_workspace
    checks.extend(run_golden_gate_workspace(window))
    from core.homology_annotation_smoke import run as run_homology_annotations
    checks.extend(run_homology_annotations(window))
    from core.homology_method_smoke import run as run_homology_methods
    checks.extend(run_homology_methods(window))
    from core.golden_gate_mixed_smoke import run as run_mixed_golden_gate
    checks.extend(run_mixed_golden_gate(window))
    from core.compact_sequence_smoke import run as run_compact_sequence
    checks.extend(run_compact_sequence(window))
    from core.circular_cloning_smoke import run as run_circular_cloning
    checks.extend(run_circular_cloning(window))
    from core.primer_reveal_smoke import run as run_primer_reveal
    checks.extend(run_primer_reveal(window))
    from core.translation_remap_smoke import run as run_translation_remap
    checks.extend(run_translation_remap(window))
    from core.orientation_translation_smoke import run as run_orientation_translation
    checks.extend(run_orientation_translation(window))
    from core.repeated_translation_smoke import run as run_repeated_translation
    checks.extend(run_repeated_translation(window))
    from core.primer_binding_smoke import run as run_primer_binding
    checks.extend(run_primer_binding(window))
    from core.detected_origin_smoke import run as run_detected_origin
    checks.extend(run_detected_origin(window))
    from core.origin_map_smoke import run as run_origin_map
    checks.extend(run_origin_map(window))
    from core.detected_repair_smoke import run as run_detected_repair
    checks.extend(run_detected_repair(window))
    from core.designed_binding_smoke import run as run_designed_binding
    checks.extend(run_designed_binding(window))
    from core.cloning_copy_smoke import run as run_cloning_copy
    checks.extend(run_cloning_copy(window))
    from core.primer_duplex_smoke import run as run_primer_duplex
    checks.extend(run_primer_duplex(window))
    from core.keyboard_shortcuts_smoke import run as run_keyboard_shortcuts
    checks.extend(run_keyboard_shortcuts(window))
    from core.presentation_smoke import run as run_presentation
    checks.extend(run_presentation(window))
    from core.junction_review_smoke import run as run_junction_review
    checks.extend(run_junction_review(window))
    from core.map_label_smoke import run as run_map_labels
    checks.extend(run_map_labels(window))
    from core.sequence_enzyme_smoke import run as run_sequence_enzymes
    checks.extend(run_sequence_enzymes(window))
    from core.navigation_display_smoke import run as run_navigation_display
    checks.extend(run_navigation_display(window))
    from core.gibson_vector_pcr_smoke import run as run_vector_pcr
    checks.extend(run_vector_pcr(window))
    from core.gibson_fragment_smoke import run as run_fragment_primers
    checks.extend(run_fragment_primers(window))
    from core.gibson_inline_vector_smoke import run as run_inline_vector
    checks.extend(run_inline_vector(window))
    from core.sequence_workbench_smoke import run as run_sequence_workbench
    checks.extend(run_sequence_workbench(window))
    from core.daily_workbench_smoke import run as run_daily_workbench
    checks.extend(run_daily_workbench(window))
    from core.gel_workspace_smoke import run as run_gel_workspace
    checks.extend(run_gel_workspace(window))
    window.show()
    QApplication.processEvents()
    image_path = os.path.splitext(output)[0] + ".png"
    assert window.grab().save(image_path)
    checks.append("Qt render")
    tab.core._set_dirty(False)
    with open(output, "w", encoding="utf-8") as stream:
        json.dump({"passed": True, "version":VERSION,"checks": checks}, stream, indent=2)
    window.close()
