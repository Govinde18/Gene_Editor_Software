"""Standard-code sequence display tracks; coordinates always refer to the top strand."""
from collections import deque
from core.sequence import COMPLEMENT
from .orf_finder import CODON_TABLE, ORF

THREE_LETTER = dict(zip("ACDEFGHIKLMNPQRSTVWY*X", ["Ala","Cys","Asp","Glu","Phe","Gly","His","Ile","Lys","Leu","Met","Asn","Pro","Gln","Arg","Ser","Thr","Val","Trp","Tyr","Ter","Xaa"]))

THREE_LETTER.update({"U":"Sec","O":"Pyl"})

def six_frame_cells(sequence, start, end, frame, table_id=1):
    """Yield (top-strand codon-centre coordinate, amino acid), signed frames 1..3."""
    from .genetic_code import genetic_code
    mapping,_,_=genetic_code(table_id)
    n=len(sequence);offset=abs(frame)-1
    for left in range(max(0,start-2),min(n-2,end)):
        centre=left+1
        if not start<=centre<end:continue
        if frame>0 and (left-offset)%3:continue
        if frame<0 and (n-offset-left)%3:continue
        if frame>0 and left<offset:continue
        if frame<0 and left+3>n-offset:continue
        codon=sequence[left:left+3].upper()
        if frame<0:codon=codon.translate(COMPLEMENT)[::-1]
        yield centre,mapping.get(codon,"X")

def feature_translation_records(sequence,table_id=1,warnings=None):
    """Complete coding-order residue records, including repeated reference centres."""
    tracks=[]
    for feature in sequence.features:
        # Imported translated features are not always labelled CDS. An explicit
        # protein translation is evidence; a generic gene/promoter name is not.
        translated=(feature.type.strip().upper() in {"CDS","MAT_PEPTIDE","SIG_PEPTIDE","TRANSIT_PEPTIDE"}
                    or bool(feature.qualifiers.get("translation")))
        if not translated or not feature.visible:continue
        try:
            from .translation_exceptions import translated_codons
            records=translated_codons(sequence,feature,table_id)
        except (ValueError,TypeError,IndexError) as exc:
            if warnings is not None:warnings.append(f"{feature.name or 'CDS'}: {exc}")
            continue
        tracks.append((feature,records))
    return tracks


def feature_translation_cells(sequence,table_id=1,warnings=None,with_positions=False):
    """Legacy one-cell-per-centre mapping; record consumers should use records above."""
    return [(feature,{indices[1]:(amino,indices) if with_positions else amino for amino,indices in records})
            for feature,records in feature_translation_records(sequence,table_id,warnings)]

def find_orfs_top_coordinates(sequence, circular=False, min_length=75, table_id=1, alternative_starts=False,require_start=True):
    """ATG to first in-frame stop; longest start per stop, at most one revolution."""
    from .genetic_code import genetic_code
    mapping,starts_allowed,stops=genetic_code(table_id)
    starts_allowed=starts_allowed if alternative_starts else {"ATG"}
    n=len(sequence)
    if not n:return []
    result=[];seen=set()
    for strand,text in [(1,sequence.upper()),(-1,sequence.upper().translate(COMPLEMENT)[::-1])]:
        search=text+text+text[:2] if circular else text
        for frame in range(3):
            starts=deque([frame] if not require_start and not circular else [])
            for index in range(frame,len(search)-2,3):
                codon=search[index:index+3]
                if require_start and codon in starts_allowed and index<n:starts.append(index)
                if circular:
                    while starts and index+3-starts[0]>n:starts.popleft()
                if codon not in stops:continue
                if starts:
                    begin=starts[0];length=index+3-begin
                    if length>=min_length:
                        left=begin if strand==1 else (n-index-3)%n
                        right=left+length
                        key=(left,right,strand)
                        if key not in seen:
                            seen.add(key)
                            dna=search[begin:index+3]
                            protein=("M" if require_start else mapping.get(dna[:3],"X"))+"".join(mapping.get(dna[i:i+3],"X") for i in range(3,len(dna)-3,3))
                            result.append(ORF(left,right,strand,frame+1,length,dna,protein))
                starts.clear()
                if not require_start and index+3<n:starts.append(index+3)
    return sorted(result,key=lambda item:(item.start,item.strand))
