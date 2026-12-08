"""Native print setup and page preview on generated DNA; no printer job is sent."""
import os,sys,json,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA,fitz
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QTimer,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from ui.sequence_viewer import SequenceViewer
from ui.publication_export import PublicationExportDialog,export_sequence_pdf
from ui import theme
app=QApplication([]);out=root/'validation/print-review-native';out.mkdir(exist_ok=True);captures=[];original=theme.is_dark();errors=[]
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light';source=Sequence(name='Generated publication review',seq='ACGTCAGATCGTACCTGACG'*150,topology='linear');before=copy.deepcopy(source.to_dict())
    viewer=SequenceViewer();viewer.resize(1000,650);viewer.set_sequence(source);viewer.select_range(100,500);viewer.show();dialog=PublicationExportDialog(viewer.canvas(),source);dialog.mode.setCurrentIndex(1);dialog.show();app.processEvents()
    def capture(widget,name):
        path=out/f'{name}-{label}.png';assert widget.grab().save(str(path));captures.append(str(path.relative_to(root)))
    try:
        capture(dialog,'print-setup')
        def inspect():
            preview=app.activeModalWidget()
            try:
                assert preview is not None and preview.windowTitle()=='Print Preview';capture(preview,'page-preview')
                image=preview.grab().toImage();w,h=image.width(),image.height()
                ink=sum(max(image.pixelColor(x,y).red(),image.pixelColor(x,y).green(),image.pixelColor(x,y).blue())<80 for y in range(int(h*.12),int(h*.35)) for x in range(int(w*.4),int(w*.6)))
                assert ink>20,'Print-preview ink must remain dark on the white page in both themes'
            except Exception as error:errors.append(str(error))
            finally:
                if preview is not None:preview.reject()
        QTimer.singleShot(250,inspect);dialog.preview_document();assert not errors,errors
        if not dark:
            pdf=out/'sample-sequence.pdf';export_sequence_pdf(dialog.sequence,pdf,**dialog.options())
            with fitz.open(pdf) as document:
                text=''.join(page.get_text() for page in document);assert 'Reference bases 101' in text and 'ACGTCAGATC' in text
                document[0].get_pixmap(matrix=fitz.Matrix(1.3,1.3)).save(out/'sample-page.png')
        assert source.to_dict()==before
    finally:dialog.reject();dialog.deleteLater();viewer.close();viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(original);(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,source_unchanged=True,printer_job_sent=False),indent=2));print('Print review: four native captures and searchable PDF; no printer job sent')
