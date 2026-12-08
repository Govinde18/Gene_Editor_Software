"""Packaged inline-feature evidence and display integrity checks."""
def run(window):
    import copy
    from pathlib import Path
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QIcon
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from ui.feature_panel import FeaturePanel
    features=[Feature(name='Joined',type='CDS',start=0,end=15,parts=[[0,3],[12,15]]),Feature(name='<Literal>',type='gene',start=90,end=10,notes='<b>Literal notes</b>')]
    core=CoreEngine();core.set_sequence(Sequence(seq='ATG'+'C'*9+'TAA'+'C'*85,topology='circular',features=features))
    before=copy.deepcopy(core.sequence.to_dict());panel=FeaturePanel(core,parent=window)
    try:
        panel.refresh();panel.select_feature(features[0]);tree=panel._table;item=tree.topLevelItem(0)
        body=tree.itemWidget(item.child(0),0)
        assert item.isExpanded() and item.text(2)=='6 bp' and body.isReadOnly()
        assert 'ATGTAA' in body.toPlainText() and '1 amino-acid symbol' in body.toPlainText()
        assert core.sequence.to_dict()==before and not core.dirty
        checks=['inline feature disclosure uses true joined DNA, length and translation evidence without modifying the document']
        panel.select_feature(features[1]);item=tree.topLevelItem(1);body=tree.itemWidget(item.child(0),0)
        assert item.text(2)=='20 bp' and item.text(0)=='<Literal>' and '<b>Literal notes</b>' in body.toPlainText()
        panel._toggle_visibility(1)
        assert panel._selected_feature() is features[1] and tree.topLevelItem(1).isExpanded()
        core.undo();assert core.sequence.to_dict()==before
        base=Path(__file__).resolve().parents[1]/'assets/ui'
        for palette in ('dark','light'):
            for state in ('open','closed'):
                assert not QIcon(str(base/f'feature-chevron-{state}-{palette}.svg')).pixmap(10,10).isNull()
        checks.append('wrapped feature sizes, literal metadata, exact visibility/Undo and packaged disclosure artwork remain valid in the inline list')
        return checks
    finally:panel.close();panel.deleteLater()
