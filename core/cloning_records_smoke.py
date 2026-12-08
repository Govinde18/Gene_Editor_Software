"""Packaged inline cloning feature/primer records retain exact source evidence."""
def run(window):
    import copy
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.cloning_preview import CloningPreview
    source=Sequence(seq='ATG'+'C'*9+'TAA'+'ACGT'*75,topology='circular',features=[Feature(name='Joined reporter',type='CDS',start=0,end=15,parts=[[0,3],[12,15]]),Feature(name='Origin feature',type='gene',start=300,end=10)],primers=[Primer(name='Shared primer',sequence='TTGG'+'ACGT'*4,start=30,end=46,tm=99),Primer(name='Shared primer',sequence='CCCC'+'ACGT'*25,start=80,end=180,strand=-1)])
    before=copy.deepcopy(source.to_dict());preview=CloningPreview(window,coordinate_input=False);preview.resize(1100,700);preview.map.set_sequence(source);preview.sync_source();preview.show();QApplication.processEvents()
    try:
        item=preview.features.topLevelItem(0);item.setExpanded(True);body=preview.features.itemWidget(item.child(0),0)
        assert item.text(2)=='6 bp' and body.isReadOnly() and 'ATGTAA' in body.toPlainText() and 'M*' in body.toPlainText()
        assert preview.features.item(1,2).text()=='25 bp' and source.to_dict()==before
        checks=['cloning feature records expand into joined/origin-aware read-only DNA and translation details using the same summary semantics as the main editor']
        tree=preview.primers;tree.sortItems(2,Qt.AscendingOrder);assert [int(tree.item(i,2).text()) for i in range(2)]==[20,104]
        row=next(i for i in range(2) if preview._primer_record(i) is source.primers[1]);parent=tree.topLevelItem(row);parent.setExpanded(True)
        tree.clearSelection();tree.setCurrentItem(parent.child(0));parent.child(0).setSelected(True)
        assert preview._primer_record(tree.selected_record_row()) is source.primers[1]
        assert source.primers[1].sequence in parent.child(0).text(0).replace('\n','') and tree.item(row,1).text()==source.primers[1].sequence
        checks.append('expanded cloning primer details preserve literal 5′ tails and exact parent identity across numeric sorting and duplicate names')
        preview.feature_filter.setText('Joined');preview._map_feature(source.features[1])
        assert preview.feature_filter.text()=='' and preview._feature_record(preview.features.selected_record_row()) is source.features[1]
        assert all(preview.features.topLevelItem(i).data(0,Qt.CheckStateRole) is None for i in range(preview.features.rowCount()))
        assert all(tree.topLevelItem(i).data(0,Qt.CheckStateRole) is None for i in range(tree.rowCount()))
        assert source.to_dict()==before
        checks.append('cloning map selections reveal the exact filtered feature while annotation review stays read-only and leaves source DNA, primers and saved temperatures unchanged')
        return checks
    finally:preview.close();preview.deleteLater()
