"""Packaged one-arc rendering and original compound annotation hit checks."""
def run(window):
    import copy
    from PySide6.QtCore import Qt,QPointF,QEvent
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from ui.map_widget import MapCanvas
    from ui.map_feature_geometry import map_features
    canvas=MapCanvas(window);canvas.setWindowFlag(Qt.Window,True);canvas.resize(950,700)
    try:
        for strand in (1,-1):
            f=Feature(name='Origin <feature>',type='CDS',start=0,end=100,strand=strand,parts=[[90,100],[0,15]] if strand>0 else [[0,15],[90,100]],notes='Plain <notes> & detail')
            source=Sequence(seq='ACGT'*25,features=[f],topology='circular');before=copy.deepcopy(source.to_dict());canvas.set_sequence(source);canvas.show();QTest.qWait(20)
            original=canvas._draw_feature_arc;drawn=[]
            def draw(p,feature,*args):drawn.append((feature.start,feature.end));return original(p,feature,*args)
            canvas._draw_feature_arc=draw
            try:canvas.grab()
            finally:canvas._draw_feature_arc=original
            assert drawn==[(90,15)] and len(map_features(source,False))==2
            cx,cy,r=canvas._geometry();width=max(10,16*canvas._zoom);radius=r+4+width/2 if strand>0 else r-4-width/2
            for bp in (95,5):
                point=canvas._polar(cx,cy,radius,canvas._bp_to_angle(bp,100)).toPoint();assert canvas._feature_at(point) is f
                event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(canvas.mapToGlobal(point)),Qt.NoButton,Qt.NoButton,Qt.NoModifier);QApplication.sendEvent(canvas,event);assert canvas._hovered_feature is f
                QTest.mouseClick(canvas,Qt.LeftButton,pos=point);assert canvas._selected_feature is f
            canvas.select_feature(None);plain=canvas.grab().toImage();canvas.select_feature(f);assert canvas.grab().toImage()!=plain
            canvas.set_view_mode('linear');canvas.select_feature(None);plain=canvas.grab().toImage();canvas.select_feature(f);assert canvas.grab().toImage()!=plain;canvas.set_view_mode('circular')
            assert 'Origin &lt;feature&gt;' in canvas._feature_tooltip(f) and 'Plain &lt;notes&gt; &amp; detail' in canvas._feature_tooltip(f)
            assert source.to_dict()==before
        checks=['an intact origin-spanning feature renders as one circular arc on each strand while linear display retains its two reference parts','clicks and hover on both sides of the origin retain the exact original annotation; selection outlines change circular and linear rendering without source edits']
        replacement=f.copy();source.features=[replacement];canvas.refresh();assert canvas._selected_feature is None and canvas._hovered_feature is None;canvas.select_feature(f);assert canvas._selected_feature is None;canvas.select_feature(replacement);assert canvas._selected_feature is replacement
        checks.append('an equal replacement annotation clears stale hover/selection instead of silently reusing the removed record; tooltip markup is escaped')
        for parts,q in [([[80,90],[0,10]],{}),([[90,100],[0,15],[0,15]],{}),([[90,100],[0,15]],{'ribosomal_slippage':''})]:
            replacement.parts=parts;replacement.strand=1;replacement.qualifiers=q;assert len(map_features(source,True))==len(parts)
        checks.append('real gaps, repeated coding parts and explicit slippage retain separate map segments')
        return checks
    finally:canvas.close();canvas.deleteLater()
