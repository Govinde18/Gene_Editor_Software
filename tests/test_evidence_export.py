"""Verify complete figure contents in a separate font-rendering process."""
import os,tempfile,unittest
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')


class EvidenceExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def test_complete_alignment_pdf_includes_late_columns_and_protein_domains(self):
        from ui.evidence_export import export_evidence_pdf
        import fitz
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'alignment.pdf';result=export_evidence_pdf(path,['reference','sample'],['ACGT'*300,'ACGT'*299+'TTTT'],title='Synthetic alignment')
            with fitz.open(path) as document:
                text=''.join(page.get_text() for page in document);self.assertGreater(result['pages'],1);self.assertIn('1121',text);self.assertIn('TTTT',text)
            path=Path(folder)/'protein.pdf';export_evidence_pdf(path,['protein'],['MKKLLAVVA'],molecule='protein',features=[dict(name='Synthetic domain',start=2,end=7)])
            with fitz.open(path) as document:self.assertIn('Synthetic domain',document[0].get_text())
            joined=[dict(name='JoinedOnly',start=0,end=9,parts=[[0,3],[7,9]])]
            path=Path(folder)/'joined.pdf';export_evidence_pdf(path,['protein'],['MKKLLAVVA'],molecule='protein',features=joined)
            with fitz.open(path) as document:
                text=''.join(page.get_text() for page in document);self.assertIn('JoinedOnly',text);self.assertIn('join(',text)
            path=Path(folder)/'gap-only.pdf';export_evidence_pdf(path,['protein'],['MKKLLAVVA'],molecule='protein',start=3,end=7,features=joined)
            with fitz.open(path) as document:self.assertNotIn('JoinedOnly',''.join(page.get_text() for page in document))


if __name__=='__main__':unittest.main()
