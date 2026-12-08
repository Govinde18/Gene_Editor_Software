"""Packaged complete-residue display, search/copy and pixel-scroll checks."""
def run(window):
    import copy
    from PySide6.QtWidgets import QApplication
    from PySide6.QtCore import Qt,QPointF
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import reverse_complement
    from ui.sequence_viewer import SequenceViewer
    viewer=SequenceViewer(parent=window);viewer.setWindowFlag(Qt.Window,True);viewer.resize(1250,650)
    try:
        for reverse in (False,True):
            text='ACGT'*30+'ATGAAAGGGTGGCCCTAA'+'ACGT'*40;parts=[[120,129],[126,138]]
            if reverse:text=reverse_complement(text);parts=[[len(text)-b,len(text)-a] for a,b in parts]
            source=Sequence(seq=text,topology='linear',features=[Feature(name='Declared codon repeat',type='CDS',start=min(a for a,b in parts),end=max(b for a,b in parts),strand=-1 if reverse else 1,parts=parts,qualifiers={'ribosomal_slippage':''})]);before=copy.deepcopy(source.to_dict())
            viewer.set_sequence(source);canvas=viewer.canvas();canvas.set_line_width(60);viewer.show();QTest.qWait(30);key=('cds',id(source.features[0]));records,_,_=canvas._protein_records(key)
            cells=sorted([cell for line in range(canvas.n_lines) for cell in canvas._translation_geometry(line*60,min(len(source),(line+1)*60)) if cell[0]==key],key=lambda x:x[1])
            assert len(records)==len(cells)==7 and ''.join(r[1] for r in records)=='MKGGWP*'
            assert not cells[2][-1].intersects(cells[3][-1])
            for cell in cells[2:4]:
                line=cell[3][1]//60;canvas.ensure_line_rect_visible(line,cell[-1]);QTest.qWait(10);point=QPointF(cell[-1].center().x()-canvas.horizontalScrollBar().value(),cell[-1].center().y()+canvas.line_view_y(line)).toPoint()
                assert canvas.viewport().rect().contains(point);QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point);assert canvas._protein_selection==(key,cell[1],cell[1])
            viewer._search_mode.setCurrentText('Protein');viewer._find.setText('GG');index=next(i for i,(kind,data,ranges) in enumerate(viewer._search_results) if kind=='Protein' and data[0]==key);viewer._search_index=(index-1)%len(viewer._search_results);viewer._navigate_find(1)
            assert canvas.selected_protein()=='GG' and canvas.selected_coding_dna()=='GGGGGG'
            canvas.select_translation();assert canvas.selected_protein()=='MKGGWP*' and canvas.selected_coding_dna()=='ATGAAAGGGGGGTGGCCCTAA'
            assert source.to_dict()==before
        checks=['all repeated-centre residues have separate visible cells and individual clicks on both strands','protein search, entire-translation selection and coding-DNA copy retain explicitly repeated codons without editing the reference']
        source.seq+='ACGT'*400;viewer.set_sequence(source);canvas.set_line_width(60);QTest.qWait(30);value=canvas._line_offsets[8]+13;canvas.verticalScrollBar().setValue(value);viewer.resize(viewer.width(),viewer.height()+60);QTest.qWait(30)
        assert canvas.verticalScrollBar().value()==value
        checks.append('a height-only viewport resize retains the pixel position inside the current DNA block')
        source=Sequence(seq='ACGT'*30+'ATGAAAGGGTGGCCCTAA'+'ACGT'*40,features=[Feature(name='Dense declared coding path',type='CDS',start=120,end=138,strand=1,parts=[[120,129]]+[[126,129]]*2498+[[126,138]],qualifiers={'ribosomal_slippage':''})])
        before=copy.deepcopy(source.to_dict());viewer.set_sequence(source);canvas.set_line_width(60)
        render=canvas._render_line
        def bounded(line,width):
            assert canvas.line_geometry(line).height<=4096,'oversized line must use visible-area painting'
            return render(line,width)
        canvas._render_line=bounded
        try:
            key=('cds',id(source.features[0]));records,_,_=canvas._protein_records(key)
            assert len(records)==2505
            cell=next(cell for cell in canvas._translation_geometry(120,180) if cell[1]==2501)
            canvas.ensure_line_rect_visible(2,cell[-1]);QTest.qWait(30);canvas.viewport().repaint()
            point=QPointF(cell[-1].center().x()-canvas.horizontalScrollBar().value(),cell[-1].center().y()+canvas.line_view_y(2)).toPoint()
            assert canvas.viewport().rect().contains(point)
            QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point);assert canvas._protein_selection==(key,2501,2501)
            assert 2 not in canvas._cache
            visible=list(canvas._translation_geometry(120,180,(-canvas.line_view_y(2),canvas.viewport().height()-canvas.line_view_y(2))))
            assert len(visible)<60 and 2501 in [cell[1] for cell in visible]
            canvas.select_translation();assert len(canvas.selected_protein())==2505 and len(canvas.selected_coding_dna())==7515
            assert source.to_dict()==before
        finally:canvas._render_line=render
        checks.append('a 2,505-residue generated dense block paints only visible rows without a tall cached image and retains last-row clicks and complete coding copy')
        return checks
    finally:viewer.close();viewer.deleteLater()
