"""Frozen navigation, display preferences and palette continuity on generated DNA."""
def run(window):
    import copy,math
    from PySide6.QtWidgets import QApplication,QMenu
    from PySide6.QtCore import Qt,QEvent,QCoreApplication
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.main_window import _FileTab
    from ui.view_state import capture_display,restore_display
    from ui.sequence_font_controls import fill_menu
    from ui.map_details import map_records,MapDetailsDialog
    from ui import theme,motion
    original_theme=theme.is_dark();original_motion=motion.reduced();checks=[]
    source=Sequence(name='Generated frozen navigation check',seq='ACGT'*4000,topology='circular',features=[
        Feature(name='Generated joined region',start=100,end=1900,parts=[[100,200],[1800,1900]]),
        Feature(name='Generated coding region',type='CDS',start=200,end=2000)],primers=[
        Primer(name='Generated bound primer',sequence='ACGT'*5,start=300,end=320,strand=1)])
    tab=_FileTab();tab.core.set_sequence(source);tab.core._set_dirty(False);tab.resize(1280,820);tab.show();QApplication.processEvents()
    before=copy.deepcopy(source.to_dict());v=tab.seq_viewer;c=v.canvas()
    try:
        motion.set_reduced(True);tab.set_nav(1);v.select_range(100,180);selected=v.get_selected_ranges();caret=v.caret()
        for mode in ('top-bottom','side-by-side'):tab._split_layout.set_mode(mode)
        assert v.get_selected_ranges()==selected and v.caret()==caret
        checks.append('linked top-bottom and side-by-side document views preserve selected DNA and caret')
        c.set_line_width(73);c.set_font_size(18);v._act_minimap_preview.setChecked(False)
        state=capture_display(tab);c.set_font_size(8);c.set_line_width(None);tab._split_layout.set_mode('top-bottom')
        restore_display(tab,state)
        assert c._font.pointSize()==18 and c._fixed_width==73 and tab._split_layout.mode=='side-by-side'
        assert not v._minimap._preview_enabled and v._line_controls.custom.isChecked()
        checks.append('native/recovery display state retains split arrangement, custom line width, font size and hover-preview choice')
        tab.set_split_view(False);tab.set_nav(1);c.setFocus();tab.activateWindow();QApplication.processEvents()
        assert QTest.qWaitForWindowActive(tab,1000)
        QTest.keyClick(c,Qt.Key_0,Qt.ControlModifier);assert c._font.pointSize()==12
        QTest.keyClick(c,Qt.Key_Plus,Qt.ControlModifier);assert c._font.pointSize()==14
        QTest.keyClick(c,Qt.Key_Minus,Qt.ControlModifier);assert c._font.pointSize()==12
        assert v.get_selected_ranges()==selected and v.caret()==caret
        checks.append('real sequence font Increase, Decrease and Normal shortcuts retain exact DNA selection')
        old=c.verticalScrollBar().value();v._minimap.viewport_requested.emit(7000)
        assert c.verticalScrollBar().value()>old and v.get_selected_ranges()==selected and v.caret()==caret
        assert 'Base 106' in v._minimap._preview_text(105)
        checks.append('annotated minimap browsing and exact-base hover preview leave selection and DNA intact')
        c.set_font_size(24);v._set_translation_frames((1,2,3,-1,-2,-3))
        cells=list(c._translation_geometry(0,c._bases_per_line));assert {cell[0][1] for cell in cells if cell[0][0]=='frame'}=={1,2,3,-1,-2,-3}
        assert c._protein_step>=c._protein_height and c._protein_font.pointSize()==18
        checks.append('large nucleotide lettering scales protein symbols and nonoverlapping six-frame selection geometry')
        from ui.sequence_viewer import MAX_LINE_IMAGE_BYTES,MAX_SEQUENCE_CACHE_BYTES
        c.set_line_width(1000);assert not c.viewport().grab().isNull()
        assert all(image.width()*image.height()*4<=MAX_LINE_IMAGE_BYTES for image in c._cache.values())
        assert sum(image.width()*image.height()*4 for image in c._cache.values())<=MAX_SEQUENCE_CACHE_BYTES
        checks.append('large six-frame fixed-width sequence painting respects per-line and total image-cache memory budgets')
        canvas=tab.map.canvas;canvas.resize(700,600);x,y,r=canvas._geometry();point=canvas._polar(x,y,r,canvas._bp_to_angle(600,len(source)))
        canvas.zoom(1.15,point);x,y,r=canvas._geometry();after=canvas._polar(x,y,r,canvas._bp_to_angle(600,len(source)))
        assert math.hypot(point.x()-after.x(),point.y()-after.y())<.001
        checks.append('pointer-anchored map zoom keeps the same DNA point under the pointer')
        rows=map_records(canvas);joined=next(row for row in rows if row.name=='Generated joined region')
        assert joined.ranges==((100,200),(1800,1900))
        valid=[True];dialog=MapDetailsDialog(rows,source.name,len(source),lambda:valid[0],tab)
        try:
            dialog.search.setText('joined region');assert dialog.proxy.rowCount()==1
            dialog.table.selectRow(0);valid[0]=False;dialog.go.click();assert not dialog.go.isEnabled()
        finally:dialog.close();dialog.deleteLater()
        checks.append('searchable map details preserve joined locations and block stale-source navigation')
        tab.feature_panel.select_feature(source.features[0]);tree=tab.feature_panel._table;item=tree.topLevelItem(0)
        for dark in (False,True):
            theme.set_dark(dark);QApplication.processEvents()
            assert tree.topLevelItem(0) is item and item.isExpanded()
        assert source.to_dict()==before and not tab.core.dirty
        checks.append('light/dark changes retain live expanded annotation records without changing source DNA or dirty state')
        from ui.cloning_preview import CloningPreview
        preview=CloningPreview();preview.resize(1000,700);inspection_source=source.clone();preview.map.set_sequence(inspection_source)
        try:
            preview.views.setCurrentIndex(1);preview.show();QApplication.processEvents()
            inspected=preview.viewer.canvas();preview.viewer.select_range(200,260);inspected.scroll_overview_to(10000)
            line=inspected.first_visible_line();reading=(line*inspected._bases_per_line,inspected.verticalScrollBar().value()-inspected._line_offsets[line])
            caret=inspected.caret();parts=inspected.selected_ranges()
            inspection_source.dna_colors.append(dict(start=10,end=20,strand=0,color='#663399'));preview.sync_source()
            line=inspected.first_visible_line();after=(line*inspected._bases_per_line,inspected.verticalScrollBar().value()-inspected._line_offsets[line])
            assert after==reading and inspected.caret()==caret and inspected.selected_ranges()==parts
            assert inspection_source.seq==source.seq and source.to_dict()==before
        finally:preview.close();preview.deleteLater()
        checks.append('display-only cloning preview refresh retains the DNA reading position, caret and exact selection')
        from PySide6.QtGui import QIcon,QColor
        image=tab._split_button.icon().pixmap(32,32,QIcon.Normal,QIcon.On).toImage();accent=QColor(theme.c('accent'))
        colors=[image.pixelColor(x,y) for x in range(image.width()) for y in range(image.height()) if image.pixelColor(x,y).alpha()>150]
        assert colors and all(max(abs(color.red()-accent.red()),abs(color.green()-accent.green()),abs(color.blue()-accent.blue()))<=3 for color in colors)
        checks.append('checked split navigation artwork uses readable accent ink on a neutral light/dark strip')
        return checks
    finally:
        theme.set_dark(original_theme);motion.set_reduced(original_motion);tab.core._set_dirty(False);tab.close();tab.deleteLater()
        QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
        if window is not None:window.activateWindow()
