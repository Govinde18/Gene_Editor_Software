"""GUI integration tests.  Run:  QT_QPA_PLATFORM=offscreen timeout 120 python tests/test_ui.py"""
import sys, os, random, time, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.environ["QT_QPA_PLATFORM"] = "offscreen"
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt, QPoint, QEvent
from PySide6.QtGui import QKeyEvent
from PySide6.QtTest import QTest
app = QApplication(sys.argv); app.setStyle("Fusion")
import ui.theme as theme; theme.apply()
from ui.main_window import MainWindow, NAV_ENZ, NAV_FEAT, NAV_PRIM, NAV_GEL, NAV_CLONE, NAV_SMART, NAV_HIST, NAV_SEQ
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.file_io.snapgene_writer import write_snapgene

ok=0; errs=[]
def T(name, fn):
    global ok
    try: fn(); print(f"  OK  {name}"); ok+=1
    except Exception as e:
        import traceback; traceback.print_exc(); print(f"  ERR {name}: {e}"); errs.append(name)

random.seed(2)
base = "".join(random.choice("ACGT") for _ in range(4000))
for pat in ["GAATTC","GGATCC","AAGCTT","CTCGAG"]:
    while pat in base:
        i=base.find(pat); base=base[:i]+("A" if base[i]!="A" else "C")+base[i+1:]
seq = base[:500]+"GAATTC"+base[506:1500]+"GGATCC"+base[1506:2500]+"AAGCTT"+base[2506:]
s = Sequence(name="pDemo", seq=seq, topology="circular")
s.features = [Feature("lacZ","CDS",100,700,1), Feature("ori","rep_origin",1000,1600,-1), Feature("AmpR","CDS",2000,2800,1), Feature("tiny","misc_feature",3000,3012,1)]
from core.primers import reverse_complement
s.primers = [Primer("F1", seq[100:122]), Primer("R1", reverse_complement(seq[650:672]))]
for p in s.primers: p.locate(seq, True)
SC=tempfile.mkdtemp(prefix="gge_")
dna = SC+"/pDemo.dna"; write_snapgene(s, dna)
for f in (dna+".primers.json",):
    if os.path.exists(f): os.remove(f)

win = MainWindow(); win.resize(1500, 900); win.show(); app.processEvents()

def t_open():
    win.open_path(dna); app.processEvents()
    tab = win.current_tab()
    assert tab.core.seq_len == len(seq)
    assert len(tab.core.sequence.primers) == 2
    assert "pDemo" in win.windowTitle()
T("open .dna", t_open)

def t_nav():
    tab = win.current_tab()
    for i in range(9):
        tab.set_nav(i); app.processEvents()
    tab.set_nav(NAV_SEQ); app.processEvents()
T("nav all panels", t_nav)

def t_enzymes():
    tab = win.current_tab()
    rp = tab.restriction_panel
    assert rp.current_set() == "Unique 6+ cutters"
    names = rp.checked_enzymes()
    assert "EcoRI" in names and "BamHI" in names and "HindIII" in names, names
    sites = rp.current_sites(); assert len(sites) >= 3
    assert tab.map.canvas._enzyme_sites, "map got sites"
    rp.select_set("All enzymes"); app.processEvents()
    assert "All enzymes" in win._enzyme_btn.text()
    win._choose_enzyme_set("Unique 6+ cutters"); app.processEvents()
    assert rp.current_set() == "Unique 6+ cutters"
T("enzyme sets + status button", t_enzymes)

def t_edit():
    tab = win.current_tab(); v = tab.seq_viewer; c = v.canvas()
    tab.set_nav(NAV_SEQ); app.processEvents()
    v.toggle_edit_mode(); assert v.is_edit_mode()
    c.set_caret(10); n = tab.core.seq_len
    c.setFocus(); app.processEvents()
    QTest.keyClicks(c, "ATGC"); app.processEvents()
    assert tab.core.seq_len == n+4, tab.core.seq_len
    assert tab.core.sequence.features[0].start == 104
    assert tab.core.sequence.primers[0].start == 104
    QTest.keyClick(c, Qt.Key_Backspace); app.processEvents()
    assert tab.core.seq_len == n+3
    assert len([h for h in tab.core.history if h.command]) == 1, "keystrokes coalesced"
    tab.core.undo(); app.processEvents()
    assert tab.core.seq_len == n and tab.core.sequence.seq == seq
    tab.core.redo(); assert tab.core.seq_len == n+3
    tab.core.undo()
    # selection + delete
    c.select_range(0, 4); QTest.keyClick(c, Qt.Key_Delete); app.processEvents()
    assert tab.core.seq_len == n-4
    tab.core.undo(); assert tab.core.sequence.seq == seq
    v.toggle_edit_mode()
    # render a frame
    c.viewport().repaint(); app.processEvents()
T("edit mode typing/undo/redo", t_edit)

def t_mouse_select():
    tab = win.current_tab(); c = tab.seq_viewer.canvas()
    c.set_caret(0)
    p1 = c._x_for_index(3), c.line_geometry(0).top_offset + c.line_view_y(0) + 5
    QTest.mousePress(c.viewport(), Qt.LeftButton, Qt.NoModifier, QPoint(*p1)); app.processEvents()
    p2 = c._x_for_index(14), c.line_geometry(0).top_offset + c.line_view_y(0) + 5
    QTest.mouseMove(c.viewport(), QPoint(*p2)); app.processEvents()
    QTest.mouseRelease(c.viewport(), Qt.LeftButton, Qt.NoModifier, QPoint(*p2)); app.processEvents()
    sel = c.selection(); assert sel == (3, 14), sel
    assert tab.map.canvas._selection == (3, 14)
T("mouse selection maps to bp", t_mouse_select)

def t_features():
    tab = win.current_tab()
    tab.set_nav(NAV_FEAT); app.processEvents()
    fp = tab.feature_panel
    assert fp._table.rowCount() == 4
    feat = tab.core.sequence.features[0]
    tab.map.canvas.feature_clicked.emit(feat); app.processEvents()
    assert fp._table.currentRow() == 0 and fp._table.topLevelItem(0).isExpanded()
    tab.core.add_feature(Feature("new","promoter",10,60,1)); app.processEvents()
    assert fp._table.rowCount() == 5
    tab.core.remove_feature(tab.core.sequence.features[-1]); app.processEvents()
    assert fp._table.rowCount() == 4
T("features panel + map click highlight", t_features)

def t_primers():
    tab = win.current_tab(); tab.set_nav(NAV_PRIM); app.processEvents()
    mp = tab.primer_panel.my_primers
    assert mp._table.rowCount() == 2
    tab.core.add_primer(Primer("F2", tab.core.seq_str[300:322])); app.processEvents()
    assert mp._table.rowCount() == 3 and tab.core.sequence.primers[-1].start == 300
    assert not os.path.exists(dna + ".primers.json"), "Unsaved primers must stay in memory"
    tab.core.save(dna)
    assert os.path.exists(dna + ".primers.json")
    mp._set_all(False); app.processEvents(); assert not any(p.visible for p in tab.core.sequence.primers)
    mp._set_all(True)
    # design
    d = tab.primer_panel.design
    d._start.setValue(1200); d._end.setValue(1400); d._on_design(); app.processEvents()
    assert d._table.rowCount() > 0
T("primers panel + persistence + design", t_primers)

def t_pcr():
    from ui.pcr_window import PCRWindow
    tab = win.current_tab()
    fwd = tab.core.sequence.primers[0]; rev = tab.core.sequence.primers[1]
    w = PCRWindow(tab.core, fwd, rev); w.show(); app.processEvents()
    from PySide6.QtTest import QTest
    import time
    started=time.monotonic()
    while w._job.process is not None and time.monotonic()-started<25:QTest.qWait(30)
    assert w._job.process is None,w._status.text()
    assert w.result is not None, w._status.text()
    assert w.result.size == rev.end - fwd.start, (w.result.size, rev.end, fwd.start)
    assert "Amplicon" in w._valid.toPlainText()
    w._diagram.repaint(); w._curves.repaint(); app.processEvents()
    fasta = SC+"/amp.fasta"
    s2 = w._amplicon_sequence(); assert len(s2.seq) == w.result.size and len(s2.primers) == 2
    w.close()
T("PCR simulation", t_pcr)

def t_gel():
    tab = win.current_tab(); tab.set_nav(NAV_GEL); app.processEvents()
    g = tab.gel_panel
    g.select_enzymes(["EcoRI","BamHI"]); app.processEvents()
    assert len(g._gel.lanes) == 3, [l[0] for l in g._gel.lanes]
    combined = g._gel.lanes[-1][1]; assert sum(combined) == tab.core.seq_len and len(combined) == 2
    g._gel.repaint(); app.processEvents()
    pm = g._gel.render_pixmap(); pm.save(SC+"/gel.png")
T("gel simulation", t_gel)

def t_cloning():
    tab = win.current_tab(); tab.set_nav(NAV_CLONE); app.processEvents()
    cp = tab.cloning_panel
    ins = "".join(random.choice("ACGT") for _ in range(300))
    # Restriction: build insert flanked by EcoRI ... BamHI
    insert = "TTTGAATTC" + ins + "GGATCCTTT"
    rt = cp._re; rt._insert.text.setPlainText(insert); rt._v1.setCurrentText("EcoRI"); rt._v2.setCurrentText("BamHI")
    got = {}
    rt.product_ready.disconnect(); rt.product_ready.connect(lambda p, r: got.update(p=p, r=r))
    rt._workflow.preview(); app.processEvents()
    assert not got and not rt._workflow.assemble_button.isEnabled()
    chosen=next(i for i in range(1,rt._pairs.count()) if rt._pairs.itemData(i)[2]=="Forward")
    rt._pairs.setCurrentIndex(chosen)
    rt._workflow.preview();rt._workflow.assemble();app.processEvents()
    assert "p" in got, rt._result.toPlainText()
    prod = got["p"]
    # product should contain the insert core between EcoRI and BamHI cut sites
    assert ins in prod.seq
    from restriction.digest import find_sites
    assert len(find_sites(prod.seq,"EcoRI",True))==1 and len(find_sites(prod.seq,"BamHI",True))==1
    assert "Both junctions have compatible modeled ends" in got["r"]
    # Gibson
    gt = cp._gibson; gt._insert.text.setPlainText(ins); gt._lin_mode.setCurrentIndex(2); gt._enz1.setCurrentText("EcoRI")
    got2 = {}
    gt.product_ready.disconnect(); gt.product_ready.connect(lambda p, r: got2.update(p=p))
    gt._simulate(); app.processEvents()
    assert ins in got2["p"].seq and len(got2["p"].seq) == tab.core.seq_len + len(ins)
    assert gt._primers.rowCount() == 2
    # In-Fusion: same vector/fragment workflow, explicitly labeled 15 bp default.
    it = cp._in_fusion
    assert cp._tabs.tabText(1) == "In-Fusion" and it._overlap.value() == 15
    it._insert.text.setPlainText(ins); it._lin_mode.setCurrentIndex(2); it._enz1.setCurrentText("EcoRI")
    got_inf = {}
    it.product_ready.disconnect(); it.product_ready.connect(lambda p, r: got_inf.update(p=p, r=r))
    it._simulate(); app.processEvents()
    assert "p" in got_inf and ins in got_inf["p"].seq
    assert len(got_inf["p"].seq) == tab.core.seq_len + len(ins)
    assert it._primers.rowCount() == 2 and "In-Fusion" in got_inf["r"]
    # TA
    ta = cp._ta; ta._insert.text.setPlainText(ins); ta._pos.setValue(100)
    got3 = {}
    ta.product_ready.disconnect(); ta.product_ready.connect(lambda p, r: got3.update(p=p))
    ta._simulate(); app.processEvents()
    cur = tab.core.seq_str; assert got3["p"].seq == cur[:99] + "T" + ins + "A" + cur[99:]
    ta._viz.repaint()
T("cloning (RE / Gibson / In-Fusion / TA)", t_cloning)

def t_smart():
    tab = win.current_tab(); tab.set_nav(NAV_SMART); app.processEvents()
    sp = tab.smart_panel
    sp.orf._min_len.setValue(60); sp.orf._find(); app.processEvents()
    assert sp.orf._table.rowCount() >= 0
    sp.gc._calc(); app.processEvents(); assert sp.gc._plot._data
    sp.gc._plot.repaint()
T("smart tools", t_smart)

def t_history():
    tab = win.current_tab(); tab.set_nav(NAV_HIST); app.processEvents()
    hp = tab.history_panel
    assert hp._table.rowCount() == len(tab.core.history)
    from core.commands import InsertCommand
    n = tab.core.seq_len
    tab.core.do(InsertCommand(5, "GGG")); app.processEvents()
    entry = tab.core.history[-1]
    hp._undo_to(entry); app.processEvents()
    assert tab.core.seq_len == n and entry.undone
T("history panel undo-to", t_history)

def t_tabs_theme_save():
    win.new_tab(); app.processEvents(); assert win._tabs.count() == 2
    win._close_tab(1); app.processEvents(); assert win._tabs.count() == 1
    theme.toggle(); app.processEvents(); theme.toggle(); app.processEvents()
    tab = win.current_tab()
    out = SC+"/saved.dna"
    tab.core.save(out)
    from core.file_io.snapgene_parser import parse_snapgene
    r = parse_snapgene(out); assert r.seq == tab.core.seq_str and len(r.primers) == 3
    tab.core.save(SC+"/saved.gb")
T("tabs, theme toggle, save", t_tabs_theme_save)

def t_large():
    big = "".join(random.choice("ACGT") for _ in range(200_000))
    t = win.new_tab(); t.core.new_sequence("big", big, "circular"); app.processEvents()
    t0=time.time(); t.set_nav(NAV_SEQ); app.processEvents(); QTest.qWait(80)
    c = t.seq_viewer.canvas(); c.scroll_to(90000); c.viewport().repaint(); app.processEvents()
    dt=time.time()-t0; print(f"     200 kb: nav+scroll+paint {dt:.2f}s, cache {len(c._cache)} lines")
    assert dt < 5
    from core.commands import InsertCommand
    t0=time.time(); t.core.do(InsertCommand(90000, "A")); app.processEvents(); print(f"     edit+refresh {time.time()-t0:.2f}s")
    t.core._dirty=False
    win._close_tab(win._tabs.indexOf(t))
T("200 kb performance", t_large)

# screenshot
from PySide6.QtCore import QCoreApplication
# Match the normal event loop: processEvents alone retains deleteLater widgets.
QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
tab = win.current_tab(); tab.set_nav(NAV_ENZ); app.processEvents()
win.grab().save(SC+"/shot_dark.png")
theme.toggle(); app.processEvents(); win.grab().save(SC+"/shot_light.png"); theme.toggle()
tab.set_nav(NAV_SEQ); app.processEvents(); win.grab().save(SC+"/shot_seq.png")
tab.set_nav(NAV_GEL); app.processEvents(); win.grab().save(SC+"/shot_gel.png")
print(f"{ok} ok, errors: {errs}")
sys.exit(1 if errs else 0)
