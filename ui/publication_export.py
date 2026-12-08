"""Vector figure output and complete, paginated annotated sequence layouts."""
from pathlib import Path
import os,tempfile
from PySide6.QtCore import Qt,QSize,QRect,QPoint,QRectF
from PySide6.QtGui import QPainter,QImage,QFont,QColor,QPdfWriter,QPageSize,QPageLayout
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QHBoxLayout,QLabel,QSpinBox,QComboBox,
    QLineEdit,QCheckBox,QPushButton,QFileDialog,QWidget,QDialogButtonBox)


def _atomic_render(path,draw):
    path=Path(path);fd,temp=tempfile.mkstemp(prefix='.figure-',suffix=path.suffix,dir=path.parent);os.close(fd)
    try:
        result=draw(temp);os.replace(temp,path);return result
    finally:
        if os.path.exists(temp):os.unlink(temp)


def export_widget(widget,path,width=2400,height=1600,dpi=300):
    if not (200<=width<=12000 and 200<=height<=12000 and width*height<=48_000_000 and 72<=dpi<=1200):raise ValueError('Choose 200–12,000 pixels, ≤48 million pixels, and 72–1200 dpi')
    ext=Path(path).suffix.lower()
    def draw(temp):
        if ext=='.png':
            image=QImage(width,height,QImage.Format_ARGB32);image.fill(Qt.white)
            image.setDotsPerMeterX(round(dpi/0.0254));image.setDotsPerMeterY(round(dpi/0.0254));device=image
        elif ext=='.svg':
            from PySide6.QtSvg import QSvgGenerator
            device=QSvgGenerator();device.setFileName(temp);device.setSize(QSize(width,height));device.setViewBox(QRect(0,0,width,height));device.setResolution(dpi)
            device.setTitle('Govinde Gene Editor vector figure')
        elif ext=='.pdf':
            device=QPdfWriter(temp);device.setResolution(dpi);device.setPageSize(QPageSize(QPageSize.A4))
            device.setPageOrientation(QPageLayout.Landscape if width>height else QPageLayout.Portrait)
        else:raise ValueError('Choose PNG, SVG or PDF')
        widget.ensurePolished();p=QPainter(device)
        if not p.isActive():raise ValueError('Could not initialize figure output')
        w,h=(device.width(),device.height())
        scale=min(w/max(1,widget.width()),h/max(1,widget.height()))
        p.translate((w-widget.width()*scale)/2,(h-widget.height()*scale)/2);p.scale(scale,scale)
        QWidget.render(widget,p,QPoint());p.end()
        if ext=='.png' and not image.save(temp,'PNG'):raise ValueError('Could not save image')
    return _atomic_render(path,draw)


def render_sequence_pages(device,sequence,start=0,end=None,bases_per_line=60,font_size=9,title='',translations=True,annotation_table=True):
    end=len(sequence) if end is None else end
    if not 0<=start<end<=len(sequence) or end-start>300_000 or not 40<=bases_per_line<=120 or not 7<=font_size<=14:raise ValueError('Choose a nonempty region ≤300 kb, 40–120 bases/line and 7–14 pt type')
    from smart_tools.sequence_tracks import feature_translation_cells
    tracks=feature_translation_cells(sequence) if translations else []
    p=QPainter(device)
    if not p.isActive():raise ValueError('Could not initialize sequence output')
    factor=device.resolution()/72;p.scale(factor,factor);w,h=device.width()/factor,device.height()/factor
    font=QFont('Consolas');font.setPixelSize(font_size);p.setFont(font)
    from PySide6.QtGui import QFontMetricsF
    cw=QFontMetricsF(font).horizontalAdvance('A');line_height=font_size*1.7
    if 55+(bases_per_line+(bases_per_line-1)//10)*cw>w-20:p.end();raise ValueError('Bases per line and font do not fit this page; reduce either setting or use landscape')
    page=1;y=45;warnings=[]
    # Explicit non-default ink keeps page text dark during Qt preview replay.
    def heading():
        p.setPen(QColor('#111111'));p.drawText(10,18,(title or sequence.name)[:100]);p.drawText(10,32,f'Reference bases {start+1}–{end} · {sequence.topology} · page {page}')
    def line(text):
        nonlocal y,page
        if y+line_height>h-24:
            if page>=500:raise ValueError('Sequence layout exceeds 500 pages')
            device.newPage();page+=1;y=45;heading()
        p.setPen(QColor('#111111'));p.drawText(10,y,text);y+=line_height
    try:
        heading()
        for a in range(start,end,bases_per_line):
            b=min(a+bases_per_line,end);row=sequence.seq[a:b]
            grouped=' '.join(row[i:i+10] for i in range(0,len(row),10))
            block=[f'{a+1:>7}  {grouped}']
            active=[(f,cells) for f,cells in tracks if any(a<=pos<b for pos in cells)]
            for f,cells in active[:8]:
                chars=[' ']*len(row)
                for pos,aa in cells.items():
                    if a<=pos<b:chars[pos-a]=aa
                block.append('     AA  '+' '.join(''.join(chars)[i:i+10] for i in range(0,len(chars),10)))
            if len(active)>8:warnings.append('Some crowded translation rows omitted; use a narrower region for full detail.')
            overlapping=[f for f in sequence.features if f.overlaps(a,b)]
            if overlapping:
                text='Features: '+', '.join(f.label for f in overlapping)
                maxchars=max(20,int((w-25)/cw));block.extend(text[i:i+maxchars] for i in range(0,len(text),maxchars))
            if len(block)*line_height<h-75 and y+len(block)*line_height>h-24:
                if page>=500:raise ValueError('Sequence layout exceeds 500 pages')
                device.newPage();page+=1;y=45;heading()
            for text in block:line(text)
            y+=line_height*.4
        if annotation_table:
            line('ANNOTATIONS (1-based inclusive reference coordinates)')
            for f in sequence.features:
                if f.overlaps(start,end):
                    parts=', '.join(f'{a+1}..{b}' for a,b in f.parts or [(f.start,f.end)])
                    text=f'{f.label} [{f.type}] {parts} strand {f.strand:+}'
                    limit=max(20,int((w-25)/cw))
                    for i in range(0,len(text),limit):line(text[i:i+limit])
    finally:p.end()
    return dict(pages=page,warnings=list(dict.fromkeys(warnings)))


def export_sequence_pdf(sequence,path,**options):
    page_size=options.pop('page_size','A4');landscape=options.pop('landscape',False)
    def draw(temp):
        writer=QPdfWriter(temp);writer.setResolution(144);writer.setPageSize(QPageSize(QPageSize.Letter if page_size=='Letter' else QPageSize.A4))
        writer.setPageOrientation(QPageLayout.Landscape if landscape else QPageLayout.Portrait)
        return render_sequence_pages(writer,sequence,**options)
    return _atomic_render(path,draw)


class PublicationExportDialog(QDialog):
    def __init__(self,widget,sequence=None,parent=None):
        super().__init__(parent);self.widget=widget;self.sequence=sequence.clone() if sequence is not None else None;self.setWindowTitle('Publication Export and Printing');self.resize(650,620)
        layout=QVBoxLayout(self);info=QLabel('Figures retain the current view and theme. Choose an annotated sequence region for searchable bases and translations across pages. Sequence content is a snapshot taken when this window opens.')
        info.setWordWrap(True);layout.addWidget(info);form=QFormLayout();layout.addLayout(form)
        self.mode=QComboBox();self.mode.addItem('Figure / current view')
        if sequence:self.mode.addItem('Annotated sequence region')
        form.addRow('Content',self.mode);self.title=QLineEdit(sequence.name if sequence else 'Figure');form.addRow('Sequence title',self.title)
        def spin(label,lo,hi,value):
            s=QSpinBox();s.setRange(lo,hi);s.setValue(value);form.addRow(label,s);return s
        self._image_width=spin('PNG/SVG width',200,12000,2400);self._image_height=spin('PNG/SVG height',200,12000,1600);self._image_dpi=spin('Image dpi',72,1200,300)
        n=len(sequence) if sequence else 1;first,last=1,min(n,300_000)
        parts=widget.selected_ranges() if hasattr(widget,'selected_ranges') else []
        if not parts:parts=getattr(widget,'_selection_parts',[]) or ([widget._selection] if getattr(widget,'_selection',None) else [])
        parts=[(a,b) for a,b in parts if a is not None and b is not None and 0<=a<b<=n]
        if len(parts)==1:first,last=parts[0][0]+1,parts[0][1]
        self.start=spin('Sequence first base',1,max(1,n),first);self.end=spin('Sequence last base',1,max(1,n),max(1,last))
        self.bases=spin('Bases per line',40,120,60);self._font_size=spin('Sequence font (pt)',7,14,9)
        self.page=QComboBox();self.page.addItems(['A4 portrait','A4 landscape','Letter portrait','Letter landscape']);form.addRow('Paper',self.page)
        self.translations=QCheckBox('Include CDS translations (qualifier codes, default standard)');self.translations.setChecked(True);form.addRow(self.translations)
        self.annotations=QCheckBox('Include annotation coordinate table');self.annotations.setChecked(True);form.addRow(self.annotations)
        row=QHBoxLayout();preview=QPushButton('Preview…');preview.clicked.connect(self.preview_document);row.addWidget(preview);export=QPushButton('Export…');export.clicked.connect(self.export);row.addWidget(export);printing=QPushButton('Print…');printing.clicked.connect(self.print_document);row.addWidget(printing);layout.addLayout(row)
        self.status=QLabel('Review content, range and page settings before output. Sequence layouts support one contiguous region of up to 300,000 bases.');self.status.setWordWrap(True);layout.addWidget(self.status)
        if len(parts)>1:self.status.setText('The current selection has multiple regions. Choose one contiguous range below before exporting a sequence layout.')
        close=QDialogButtonBox(QDialogButtonBox.Close);close.rejected.connect(self.reject);layout.addWidget(close)
        self.mode.currentIndexChanged.connect(self.update_controls);self.update_controls()

    def update_controls(self,*_):
        sequence_mode=self.mode.currentIndex()==1
        for control in (self._image_width,self._image_height,self._image_dpi):control.setEnabled(not sequence_mode)
        for control in (self.title,self.start,self.end,self.bases,self._font_size,self.translations,self.annotations):control.setEnabled(sequence_mode)
    def options(self):return dict(start=self.start.value()-1,end=self.end.value(),bases_per_line=self.bases.value(),font_size=self._font_size.value(),title=self.title.text(),translations=self.translations.isChecked(),annotation_table=self.annotations.isChecked())
    def export(self):
        sequence_mode=self.mode.currentIndex()==1
        path,_=QFileDialog.getSaveFileName(self,'Export publication layout','sequence.pdf' if sequence_mode else 'figure.svg','PDF (*.pdf)' if sequence_mode else 'SVG (*.svg);;PDF (*.pdf);;PNG (*.png)')
        if not path:return
        try:
            if sequence_mode:
                result=export_sequence_pdf(self.sequence,path,**self.options(),page_size='Letter' if self.page.currentText().startswith('Letter') else 'A4',landscape='landscape' in self.page.currentText())
                self.status.setText(f"Exported {result['pages']} pages. "+' '.join(result['warnings']))
            else:export_widget(self.widget,path,self._image_width.value(),self._image_height.value(),self._image_dpi.value());self.status.setText('Exported figure.')
        except (ValueError,OSError) as exc:self.status.setText(str(exc))
    def print_document(self):
        from PySide6.QtPrintSupport import QPrinter,QPrintDialog
        printer=QPrinter(QPrinter.HighResolution)
        printer.setPageSize(QPageSize(QPageSize.Letter if self.page.currentText().startswith('Letter') else QPageSize.A4))
        printer.setPageOrientation(QPageLayout.Landscape if 'landscape' in self.page.currentText() else QPageLayout.Portrait)
        if QPrintDialog(printer,self).exec()!=QDialog.Accepted:return
        if self.render_print(printer):self.status.setText('Sent configured content to the selected printer.')

    def render_print(self,printer):
        try:
            if self.mode.currentIndex()==1:render_sequence_pages(printer,self.sequence,**self.options())
            else:
                p=QPainter(printer)
                if not p.isActive():raise ValueError('Could not initialize print output.')
                try:
                    scale=min(printer.width()/max(1,self.widget.width()),printer.height()/max(1,self.widget.height()));p.scale(scale,scale);QWidget.render(self.widget,p,QPoint())
                finally:p.end()
            return True
        except (ValueError,OSError,RuntimeError) as exc:self.status.setText(str(exc));return False

    def preview_document(self):
        from PySide6.QtPrintSupport import QPrinter,QPrintPreviewDialog
        printer=QPrinter(QPrinter.HighResolution);printer.setPageSize(QPageSize(QPageSize.Letter if self.page.currentText().startswith('Letter') else QPageSize.A4));printer.setPageOrientation(QPageLayout.Landscape if 'landscape' in self.page.currentText() else QPageLayout.Portrait)
        preview=QPrintPreviewDialog(printer,self);preview.setWindowTitle('Print Preview');preview.resize(1000,720)
        preview.paintRequested.connect(self.render_print)
        try:preview.exec()
        finally:preview.deleteLater()
