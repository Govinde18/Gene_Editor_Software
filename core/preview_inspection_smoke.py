"""Keyboard annotation review and stale-source checks in frozen previews."""
def run(window):
    import copy
    from unittest.mock import patch
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.cloning_preview import CloningPreview
    source=Sequence(seq='ACGT'*100,topology='circular',features=[Feature(name='Shared feature',type='promoter',start=10,end=30),Feature(name='Shared feature',type='CDS',start=80,end=140)],primers=[Primer(name='Shared primer',sequence='GGGG'+'ACGT'*4,start=20,end=36),Primer(name='Shared primer',sequence='CCCC'+'ACGT'*4,start=80,end=96,strand=-1)])
    before=copy.deepcopy(source.to_dict());preview=CloningPreview(window,coordinate_input=False);preview.setWindowFlag(Qt.Window,True);preview.resize(1000,650);preview.map.set_sequence(source);preview.sync_source();preview.show();preview.activateWindow()
    try:
        assert QTest.qWaitForWindowActive(preview)
        preview.views.setCurrentIndex(2);preview.features.selectRow(0);preview.feature_filter.setText('CDS');preview.features.setFocus();QTest.keyClick(preview.features,Qt.Key_Down)
        assert preview.feature_count.text()=='1 of 2' and preview.map._selected_feature is source.features[1]
        with patch.object(preview,'inspect_feature') as inspect:QTest.keyClick(preview.features,Qt.Key_Return)
        inspect.assert_called_once_with(source.features[1],source)
        checks=['filtered feature keyboard navigation updates the map and Enter inspects the exact visible record without editing source data']
        preview.views.setCurrentIndex(3);preview.primers.sortItems(2,Qt.DescendingOrder);preview.primer_filter.setText('CCCC');preview.primers.setFocus();QTest.keyClick(preview.primers,Qt.Key_Down)
        with patch.object(preview,'inspect_primer') as inspect:QTest.keyClick(preview.primers,Qt.Key_Return)
        inspect.assert_called_once_with(source.primers[1],source)
        assert source.to_dict()==before
        checks.append('primer Enter inspection respects sorting, filtering and duplicate names while preserving the exact reverse ordered oligo record')
        source.features[1]=source.features[1].copy()
        with patch.object(preview,'inspect_feature') as inspect:preview._inspect_feature_row(1)
        inspect.assert_not_called();assert not preview.inspect_feature_button.isEnabled() and 'Source changed' in preview.notice.text()
        checks.append('equal-valued feature replacement invalidates old table selections and requires reselection before inspection')
        return checks
    finally:preview.close();preview.deleteLater()
