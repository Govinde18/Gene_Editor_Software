"""Packaged separate primer eyes and custom-color integrity."""
def run(window):
    import copy
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication
    from PySide6.QtGui import QColor
    from PySide6.QtTest import QTest
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.primers import Primer
    from ui.primer_panel import PrimerPanel
    from ui.primer_colors import primer_color
    from ui.map_widget import MapCanvas
    from ui.sequence_viewer import SequenceViewer
    a=Primer(name='Generated primer',sequence='ACGT'*5,start=20,end=40);b=copy.deepcopy(a)
    core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*50,topology='circular',primers=[a,b]));before=copy.deepcopy(core.sequence.to_dict())
    panel=PrimerPanel(core,parent=window);created=[]
    try:
        panel.resize(1100,650);panel.refresh();panel.show();QApplication.processEvents();browser=panel.my_primers;tree=browser._table
        tree.item(1,0).setCheckState(Qt.Checked);item=tree.topLevelItem(1)
        assert item.data(8,Qt.CheckStateRole) is None and not item.icon(8).isNull()
        rect=tree.visualRect(tree.model().index(1,8));QTest.mouseClick(tree.viewport(),Qt.LeftButton,pos=rect.center())
        assert a.visible and not b.visible and browser._checked()==[b]
        QApplication.processEvents();tree.setCurrentCell(1,8);QTest.keyClick(tree,Qt.Key_Space)
        assert b.visible and browser._checked()==[b];core.undo();core.undo()
        assert core.sequence.to_dict()==before
        checks=['primer eye mouse/keyboard visibility remains independent of PCR/action checks and is fully undoable']
        a,b=core.sequence.primers;history=len(core.history);assert core.set_primer_color([b,b,copy.deepcopy(a)],'#9C27B0')==1
        assert a.color is None and b.color=='#9c27b0' and len(core.history)==history+1
        assert primer_color(b)=='#9c27b0' and core.set_primer_color([b],'#9c27b0')==0
        core.undo();assert core.sequence.to_dict()==before
        checks.append('primer colors target exact duplicate identities, reject stale copies and preserve DNA, binding coordinates and other primer data through Undo')
        core.set_primer_color(core.sequence.primers,'#9c27b0');colored=copy.deepcopy(core.sequence.to_dict())
        target=QColor('#9c27b0').rgb()
        def painted(widget):
            image=widget.grab().toImage()
            return any(image.pixel(x,y)==target for y in range(image.height()) for x in range(image.width()))
        canvas=MapCanvas(window);created.append(canvas);canvas.set_sequence(core.sequence);canvas.resize(650,500);canvas.show()
        for mode in ('circular','linear'):
            canvas._view_mode=mode;canvas.update();QApplication.processEvents();assert painted(canvas)
        canvas.hide();viewer=SequenceViewer(window);created.append(viewer);viewer.resize(950,650);viewer.set_sequence(core.sequence);viewer.show();QApplication.processEvents()
        assert painted(viewer) and core.sequence.to_dict()==colored
        checks.append('stored custom primer colors are actually painted in circular/linear maps and sequence tracks without changing construct data')
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'primer-display.dna');core.save(path);loaded=CoreEngine();loaded.load_file(path)
            assert len(loaded.sequence.primers)==2 and loaded.seq_str==core.seq_str
            assert [(p.color,p.visible,p.start,p.end) for p in loaded.sequence.primers]==[(p.color,p.visible,p.start,p.end) for p in core.sequence.primers]
        checks.append('saving and reopening a DNA file restores exact duplicate primer display settings from its matching fingerprinted sidecar without changing sites or adding records')
        return checks
    finally:
        panel.close();panel.deleteLater()
        for widget in created:widget.close();widget.deleteLater()
