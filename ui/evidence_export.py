"""Complete paginated alignment/protein figures independent of the viewport/theme."""
from pathlib import Path
from PySide6.QtCore import Qt,QRectF
from PySide6.QtGui import QPdfWriter,QPageSize,QPageLayout,QPainter,QFont,QFontMetricsF,QColor
from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QSpinBox,QCheckBox,QPushButton,QLabel,QFileDialog,QMessageBox
from ui.publication_export import _atomic_render


def export_evidence_pdf(path,names,rows,title='Sequence evidence',molecule='DNA',start=0,end=None,columns=80,font_size=9,colors=True,features=None):
    if not rows or len(names)!=len(rows) or len({len(r) for r in rows})!=1:raise ValueError('Choose equal-length named evidence rows')
    end=len(rows[0]) if end is None else end
    if not 0<=start<end<=len(rows[0]) or not 40<=columns<=100 or not 7<=font_size<=12 or len(rows)*(end-start)>1_000_000:raise ValueError('Choose a region up to 1 million total symbols, 40–100 columns and 7–12 pt')
    def draw(temp):
        device=QPdfWriter(temp);device.setResolution(144);device.setPageSize(QPageSize(QPageSize.A4));device.setPageOrientation(QPageLayout.Landscape);device.setTitle(title);device.setCreator('Govinde Gene Editor')
        painter=QPainter(device)
        if not painter.isActive():raise ValueError('Cannot initialize evidence PDF')
        painter.scale(2,2);width,height=device.width()/2,device.height()/2
        # Headless Windows Qt can omit system font discovery; load the local font
        # explicitly when present. Nothing is downloaded or redistributed here.
        from PySide6.QtGui import QFontDatabase
        import os
        font_path=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts/consola.ttf'
        if 'Consolas' not in QFontDatabase.families() and font_path.is_file():QFontDatabase.addApplicationFont(str(font_path))
        font=QFont('Consolas');font.setPixelSize(font_size);painter.setFont(font);cw=QFontMetricsF(font).horizontalAdvance('A');lh=font_size*1.65;label_width=30*cw;prefix=label_width+9*cw
        if prefix+columns*cw+10>width:painter.end();raise ValueError('Columns and font do not fit; reduce the font or columns')
        state=dict(page=1,y=45)
        def header():
            painter.setPen(Qt.black);painter.drawText(10,18,title[:110]);painter.drawText(10,32,f'{molecule} · columns {start+1}–{end} · page {state["page"]}')
        def space(lines=1):
            if state['y']+lines*lh>height-20:
                if state['page']>=500:raise ValueError('Figure exceeds 500 pages; export a smaller range')
                device.newPage();state['page']+=1;state['y']=45;header()
        def line(text):
            space();painter.setPen(Qt.black);painter.drawText(10,state['y'],text);state['y']+=lh
        colors_by_base={'A':'#c7ead5','C':'#cce1fc','G':'#f8edba','T':'#f6cccc','U':'#f6cccc'} if molecule!='protein' else {c:v for group,v in [('AVILM','#c7ead5'),('DE','#f6cccc'),('KRH','#cce1fc'),('FWY','#e4d6f5'),('STNQ','#f8edba')] for c in group}
        try:
            header()
            positions=[sum(c not in '-.?' for c in row[:start])+1 for row in rows]
            for a in range(start,end,columns):
                b=min(a+columns,end);space(min(len(rows)+2,20));line(f'Columns {a+1}–{b}')
                for row_index,(name,row) in enumerate(zip(names,rows)):
                    space();y=state['y'];painter.setPen(Qt.black);painter.drawText(10,y,name[:28]);painter.drawText(10+label_width,y,f'{positions[row_index]:>7}')
                    for i,c in enumerate(row[a:b]):
                        x=10+prefix+i*cw
                        if colors and c in colors_by_base:painter.fillRect(QRectF(x,y-font_size,cw,lh),QColor(colors_by_base[c]))
                        painter.setPen(Qt.black);painter.drawText(x,y,c)
                    state['y']+=lh
                    positions[row_index]+=sum(c not in '-.?' for c in row[a:b])
                if len(rows)>1:
                    space();consensus=''.join('*' if len({row[i] for row in rows})==1 and rows[0][i] not in '-.?' else ' ' for i in range(a,b));painter.drawText(10+prefix,state['y'],consensus);state['y']+=lh
                state['y']+=lh*.6
            if features:
                from core.protein_locations import feature_parts,location_text
                line('PROTEIN ANNOTATIONS · 1-based inclusive residue coordinates')
                for f in features:
                    if any(a<end and b>start for a,b in feature_parts(f)):
                        text=f"{f['name']} [{f.get('type','region')}] {location_text(f,rows[0] if molecule=='protein' and len(rows)==1 else None)}"
                        size=max(40,int((width-25)/cw))
                        for offset in range(0,len(text),size):line(text[offset:offset+size])
        finally:painter.end()
        return dict(pages=state['page'])
    return _atomic_render(path,draw)


class EvidenceExportDialog(QDialog):
    def __init__(self,names,rows,title,molecule,parent=None,features=None):
        super().__init__(parent);self.names=names;self.rows=rows;self.title=title;self.molecule=molecule;self.features=features;self.setWindowTitle('Export Complete Evidence PDF');self.resize(500,350)
        layout=QVBoxLayout(self);note=QLabel('Export all rows and pages in the chosen region. Row numbers refer to ungapped residues; the range refers to alignment columns. Colours use a light print palette.');note.setWordWrap(True);layout.addWidget(note);form=QFormLayout()
        self.start=QSpinBox();self.end=QSpinBox()
        for spin in (self.start,self.end):spin.setRange(1,len(rows[0]))
        self.end.setValue(len(rows[0]));self.columns=QSpinBox();self.columns.setRange(40,100);self.columns.setValue(60);self.font_size=QSpinBox();self.font_size.setRange(7,12);self.font_size.setValue(9)
        for label,widget in [('First column',self.start),('Last column',self.end),('Columns per block',self.columns),('Font size (pt)',self.font_size)]:form.addRow(label,widget)
        layout.addLayout(form);self.colors=QCheckBox('Colour residues');self.colors.setChecked(True);layout.addWidget(self.colors);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status);save=QPushButton('Export PDF…');save.clicked.connect(self.export);layout.addWidget(save)
    def export(self):
        path,_=QFileDialog.getSaveFileName(self,'Export evidence PDF',self.title+'.pdf','PDF (*.pdf)')
        if not path:return
        if Path(path).suffix.lower()!='.pdf':path+='.pdf'
        try:
            result=export_evidence_pdf(path,self.names,self.rows,self.title,self.molecule,self.start.value()-1,self.end.value(),self.columns.value(),self.font_size.value(),self.colors.isChecked(),self.features)
            self.status.setText(f'Exported {result["pages"]} pages.')
        except (OSError,ValueError) as exc:QMessageBox.warning(self,'Cannot export evidence',str(exc))
