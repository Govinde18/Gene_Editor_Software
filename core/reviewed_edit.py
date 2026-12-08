"""Reviewed, atomic DNA edits with strict pasted-sequence parsing."""
from copy import deepcopy
from dataclasses import dataclass
import hashlib,json,re
from .sequence import Sequence,normalize_dna
from .commands import Command,DocumentCommand

MAX_INSERT_BASES=1_000_000


def edit_fingerprint(source):
    """A prepared edit also owns annotation colors, workspace and source metadata."""
    return hashlib.sha256(json.dumps(source.to_dict(),sort_keys=True,separators=(',',':')).encode()).hexdigest()


def pasted_sequence(text):
    if not isinstance(text,str) or len(text)>2_000_000:raise ValueError('Paste at most 2 million text characters per edit.')
    value=text.strip()
    if value.startswith('>'):
        from .file_io.fasta_parser import parse_fasta_text
        result=parse_fasta_text(value)
    elif value.startswith('LOCUS '):
        from .file_io.genbank_parser import parse_genbank_text
        if re.search(r'\baa\b',value.splitlines()[0],re.I):raise ValueError('This is a protein record. Insert a DNA sequence instead.')
        result=parse_genbank_text(value)
    else:result=Sequence(name='Inserted DNA',seq=normalize_dna(value),topology='linear')
    if len(result)>MAX_INSERT_BASES:raise ValueError('Insert at most 1 million bases in one reviewed edit.')
    return result


@dataclass
class ReviewedEdit:
    start:int
    end:int
    inserted:Sequence
    result:Sequence
    before:Sequence
    fingerprint:str
    notices:list

    @property
    def removed_length(self):return self.end-self.start


def prepare_edit(source,start,end,inserted,*,reverse=False,transfer=True):
    if source is None or any(type(x) is not int for x in (start,end)) or not 0<=start<=end<=len(source):raise ValueError('Select a current, contiguous DNA region or insertion point.')
    if not isinstance(inserted,Sequence) or len(inserted)>MAX_INSERT_BASES:raise ValueError('Invalid inserted sequence.')
    if not len(inserted) and start==end:raise ValueError('Enter bases to insert or select a region to delete.')
    donor=inserted.clone();notices=[]
    if reverse and len(donor):
        from .sequence_orientation import orient_sequence
        donor=orient_sequence(donor,'reverse_complement')
    result=source.clone()
    if start<end:result.delete_bases(start,end)
    if len(donor):result.insert_bases(start,donor.seq)
    if transfer and len(donor):
        from .cloning_annotations import transfer_segments
        transfer_segments(donor,result,[(0,len(donor),start,1)],issues=notices)
        for region in donor.dna_colors:
            color=deepcopy(region);color['start']+=start;color['end']+=start;result.dna_colors.append(color)
        unbound=sum(not p.is_bound for p in donor.primers)
        if unbound:notices.append(f'{unbound} unbound primer records have no source coordinates and were not transferred.')
    return ReviewedEdit(start,end,donor,result,source.clone(),edit_fingerprint(source),notices)


class ReviewedEditCommand(Command):
    def __init__(self,plan):
        super().__init__();self.plan=plan;self.position=plan.start;self._applied=False
        self.kind='replace' if plan.removed_length and len(plan.inserted) else 'delete' if plan.removed_length else 'insert'

    def apply(self,sequence):
        if not self._applied and edit_fingerprint(sequence)!=self.plan.fingerprint:raise ValueError('The source changed. Review the edit again before applying it.')
        DocumentCommand._restore(sequence,self.plan.result)
        self._applied=True

    def revert(self,sequence):DocumentCommand._restore(sequence,self.plan.before)

    def describe(self):
        if self.kind=='delete':return f'Delete {self.plan.removed_length:,} bases at {self.position+1:,}'
        if self.kind=='replace':return f'Replace {self.plan.removed_length:,} bases with {len(self.plan.inserted):,} bases at {self.position+1:,}'
        return f'Insert {len(self.plan.inserted):,} bases before base {self.position+1:,}'

    @property
    def cursor_after(self):return self.position+len(self.plan.inserted)
