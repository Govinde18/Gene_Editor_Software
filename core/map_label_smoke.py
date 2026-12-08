"""Packaged dense map checks on generated labels and DNA."""
def run(window):
    from PySide6.QtCore import QRectF
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from restriction.digest import CutSite
    from ui.map_widget import MapCanvas
    c=MapCanvas();c.resize(720,500);c.set_sequence(Sequence(name='Generated dense map',seq='ACGT'*250,topology='circular'))
    c.set_enzyme_sites([CutSite('Synthetic enzyme '+str(i),i*8,i*8,i*8+4,1) for i in range(120)])
    c.show();QApplication.processEvents();assert not c.grab().isNull()
    cx,cy,r=c._geometry();radius=r+4*c._zoom+max(10,16*c._zoom)+6;ring=QRectF(cx-radius,cy-radius,2*radius,2*radius)
    for i,rect in enumerate(c._placed_label_rects):
        assert not rect.intersects(ring) and QRectF(c.rect()).contains(rect)
        assert not any(rect.intersects(other) for other in c._placed_label_rects[i+1:])
    assert c._hidden_label_count>0 and len(c._enzyme_marker_hits)==120
    checks=['dense circular enzyme labels stay outside DNA tracks while all cut markers remain present']
    visible={pos for _,pos,_ in c._enzyme_label_hits};dot,pos,text=next(item for item in c._enzyme_marker_hits if item[1] not in visible)
    assert c._enzyme_at(dot)==(pos,text)
    c.set_view_mode('linear');QApplication.processEvents();c.grab();rect,pos,text=c._enzyme_label_hits[0]
    assert c._enzyme_at(rect.center())==(pos,text)
    c.set_sequence(None);assert c._enzyme_at(rect.center()) is None
    c.close();c.deleteLater()
    checks.append('visible enzyme labels and omitted-label markers retain full details and exact cut positions')
    return checks
