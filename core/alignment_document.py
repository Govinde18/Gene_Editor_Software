"""Independent alignment edits with bounded undo and native editor context."""
from copy import deepcopy
import json
from core.alignment_io import validate_alignment,validate_context


def content(data):
    data=deepcopy(data);data.pop('workspace',None)
    return json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False)


class AlignmentDocument:
    def __init__(self,data,path=None):
        self.record=deepcopy(validate_alignment(data));self.path=path
        self.record.setdefault('name','Alignment');self.record.setdefault('molecule','DNA')
        self._saved=content(self.record) if path else None;self._undo=[];self._redo=[]
    @property
    def dirty(self):return content(self.record)!=self._saved
    def apply(self,data):
        data=deepcopy(validate_alignment(data))
        if content(data)==content(self.record):return False
        self._undo.append(deepcopy(self.record));self._redo.clear();self.record=data
        while len(self._undo)>30 or sum(len(content(v)) for v in self._undo)>16_000_000:self._undo.pop(0)
        return True
    def undo(self):
        if not self._undo:return False
        self._redo.append(self.record);self.record=self._undo.pop();return True
    def redo(self):
        if not self._redo:return False
        self._undo.append(self.record);self.record=self._redo.pop();return True
    def rename_row(self,index,name):
        if type(index) is not int or not 0<=index<len(self.record['rows']):raise ValueError('Select an alignment row')
        data=deepcopy(self.record);old=data['names'][index];new=name.strip();data['names'][index]=new
        if new!=old:
            if 'stockholm' in data:data['annotation_review']=True
            if 'row_descriptions' in data and data['row_descriptions'][index].startswith(old+' '):data['row_descriptions'][index]=new+data['row_descriptions'][index][len(old):]
        return self.apply(data)
    def keep_columns(self,start,end):
        if type(start) is not int or type(end) is not int or not 0<=start<end<=len(self.record['rows'][0]):raise ValueError('Choose a nonempty column range')
        from core.alignment_evidence import take_columns
        data=take_columns(self.record,list(range(start,end)))
        return self.apply(data)
    def remove_gap_columns(self):
        rows=self.record['rows'];keep=[i for i in range(len(rows[0])) if any(r[i] not in '-.' for r in rows)]
        if not keep:raise ValueError('Removing these columns would leave an empty alignment')
        from core.alignment_evidence import take_columns
        data=take_columns(self.record,keep)
        return self.apply(data)


