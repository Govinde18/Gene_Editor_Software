"""Interaction, recovery and complete evidence output for the new workflows."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import unittest,tempfile
from pathlib import Path
from unittest.mock import patch
from core.sequence import Sequence


from expansion_ui_support import ExpansionUIFixture

class ExpansionUITests(ExpansionUIFixture):
    def test_primer_library_escape_closes_database_and_closed_protein_does_not_reprompt(self):
        import sqlite3
        from ui.primer_database_dialog import PrimerDatabaseDialog
        from core.protein import ProteinRecord
        w=self.window()
        with tempfile.TemporaryDirectory() as folder:
            dialog=PrimerDatabaseDialog(w,Path(folder)/'library.sqlite');dialog.show();dialog.reject()
            with self.assertRaises(sqlite3.ProgrammingError):dialog.database.search()
        protein=w._show_protein(ProteinRecord(sequence='MKK'));protein._close_approved=True;protein.close()
        with patch('PySide6.QtWidgets.QMessageBox.question') as question:self.assertTrue(protein.maybe_save());question.assert_not_called()

    def test_multisite_product_map_and_flank_change_invalidates_preview(self):
        from test_expansion_workflows import MultiSiteTests
        from ui.multisite_dialog import MultiSiteDialog
        vector,entries=MultiSiteTests().sources();w=self.window()
        for source in [vector]+entries:w.new_tab(sequence=source)
        dialog=MultiSiteDialog(w);self.addCleanup(dialog.close)
        for row,index in enumerate((1,2,3)):dialog.table.cellWidget(row,0).setCurrentIndex(index)
        dialog.preview();self.assertIsNotNone(dialog.product,dialog.report.toPlainText());self.assertFalse(dialog.product_map.isHidden());self.assertTrue(dialog.open.isEnabled())
        dialog.right.setCurrentIndex(0);self.assertIsNone(dialog.product);self.assertFalse(dialog.open.isEnabled());self.assertTrue(dialog.product_map.isHidden())

    def test_bulk_annotation_has_review_stale_guard_and_document_undo(self):
        from PySide6.QtCore import Qt
        from ui.document_overview import DocumentOverview
        from core.common_features import starter_library
        from core.bulk_annotation import detect_documents
        from core.compatibility import content_fingerprint
        w=self.window();sequence=Sequence(name='fixture',seq='CCC'+starter_library().templates[0]['sequence']+'CCC');tab=w.new_tab(sequence=sequence)
        dialog=DocumentOverview(w);self.addCleanup(dialog.close)
        dialog.selected=[tab];dialog.fingerprints=[content_fingerprint(tab.core.sequence)]
        result=detect_documents([sequence.to_dict()],starter_library().templates);dialog.completed(result)
        self.assertEqual(dialog.matches.item(0,0).checkState(),Qt.Unchecked);dialog.matches.item(0,0).setCheckState(Qt.Checked);dialog.apply()
        self.assertEqual(len(tab.core.sequence.features),1);tab.core.undo();self.assertEqual(tab.core.sequence.features,[])
        dialog.selected=[tab];dialog.fingerprints=[content_fingerprint(tab.core.sequence)];dialog.completed(result);dialog.matches.item(0,0).setCheckState(Qt.Checked);tab.core.sequence.name='changed';dialog.apply()
        self.assertEqual(tab.core.sequence.features,[]);self.assertIn('changed',dialog.status.text())


if __name__=='__main__':unittest.main()
