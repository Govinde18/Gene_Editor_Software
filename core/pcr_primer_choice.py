"""Choose exact-end PCR oligos using the existing nearest-neighbor Tm model."""
from dataclasses import dataclass
from .primers import reverse_complement
from .cloning_regions import region_intervals


@dataclass(frozen=True)
class PCRPrimerChoice:
    forward:str
    reverse:str
    forward_tm:float
    reverse_tm:float
    region:str
    ranges:list


def choose_pcr_primers(source,start,end,target_tm=60.0):
    if source is None or len(source)>200_000:raise ValueError('Choose a template of at most 200,000 bases for PCR site review.')
    if isinstance(target_tm,bool) or not isinstance(target_tm,(float,int)) or not 45<=target_tm<=75:raise ValueError('Choose a target Tm from 45 to 75 °C.')
    ranges=region_intervals(len(source),start,end,source.is_circular);dna=''.join(source.seq[a:b] for a,b in ranges)
    if len(dna)<36:raise ValueError('Choose at least 36 bases so the two 18-base minimum primers do not overlap.')
    if set(dna)-set('ACGT'):raise ValueError('Automatic primer choice requires resolved A/C/G/T in the amplified region.')
    from primer_design.engine import PrimerDesignEngine
    engine=PrimerDesignEngine(None);maximum=min(35,len(dna)//2)
    forward=engine.design_primer_for_tm(dna,0,target_tm=target_tm,min_len=18,max_len=maximum)
    reverse=engine.design_primer_for_tm(reverse_complement(dna),0,target_tm=target_tm,min_len=18,max_len=maximum)
    if forward is None or reverse is None:raise ValueError('No supported terminal primer pair was found.')
    return PCRPrimerChoice(forward.sequence,reverse.sequence,forward.tm_nn,reverse.tm_nn,dna,ranges)
