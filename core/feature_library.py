"""User-owned exact-match DNA feature templates; no proprietary database."""
import json
import os
import tempfile
from pathlib import Path
from copy import deepcopy
from .sequence import normalize_dna, COMPLEMENT
from .features import Feature


def feature_key(feature):
    return (feature.name,feature.type,feature.strand,
            tuple(sorted(tuple(part) for part in (feature.parts or [(feature.start,feature.end)]))))


def _matched_parts(start,end,length,strand):
    """Store detected joined locations in coding order, including reverse wraps."""
    if end<=length:return []
    parts=[[start,length],[0,end-length]]
    return parts[::-1] if strand<0 else parts


def _match_evidence(template,identity,coverage,exact,method):
    # Scores belong to this search, never to an earlier hit stored in a template.
    source=template['qualifiers']
    keys=source.keys() if exact else ('citation','source_accession','source_region_1based','db_xref','note')
    result={key:deepcopy(source[key]) for key in keys if key in source and not key.startswith('gge_match_')}
    result.update(gge_match_identity=f'{identity:.6f}',gge_match_coverage=f'{coverage:.6f}',
        gge_match_method=method,gge_match_template_name=template['name'],
        gge_match_template_type=template['type'],gge_match_template_length=str(len(template['sequence'])),gge_match_template_notes=template['notes'])
    if source.get('inference'):result['gge_template_inference']=deepcopy(source['inference'])
    result['inference']='similar to DNA sequence:'+('exact match to ' if exact else 'local alignment to ')+template['name']
    return result


def _template_notes(template):
    return ('\n\nTemplate notes (from library):\n'+template['notes']) if template['notes'] else ''


def template_from_feature(sequence,feature,allow_ambiguity=False):
    parts=feature.parts or [(feature.start,feature.end)]
    n=len(sequence)
    if not all(0<=a<b<=n for a,b in parts):raise ValueError("Feature coordinates are outside the source sequence")
    ordered=sorted(parts)
    if len(parts)==1:
        dna=sequence.seq[parts[0][0]:parts[0][1]]
    elif all(ordered[i][1]==ordered[i+1][0] for i in range(len(ordered)-1)):
        dna=sequence.seq[ordered[0][0]:ordered[-1][1]]
    elif len(parts)==2 and sequence.is_circular and ordered[0][0]==0 and ordered[1][1]==n:
        dna=sequence.seq[ordered[1][0]:]+sequence.seq[:ordered[0][1]]
    else:raise ValueError("Discontinuous compound features cannot be used as a contiguous DNA template")
    if feature.strand==-1:dna=dna.translate(COMPLEMENT)[::-1]
    if not 9<=len(dna)<=50_000:raise ValueError("Feature templates must contain 9–50,000 bases")
    ambiguous=bool(set(dna)-set('ACGT'))
    if ambiguous and not allow_ambiguity:raise ValueError("Resolve ambiguous bases before saving an exact-match feature template")
    result=dict(name=feature.name or feature.type,type=feature.type,sequence=dna,
                color=feature.color,qualifiers=deepcopy(feature.qualifiers),notes=feature.notes)
    if len(dna)<15:result['allow_short']=True
    if ambiguous:result['allow_ambiguity']=True
    return result


class FeatureLibrary:
    def __init__(self,templates=None):
        self.templates=[]
        # Bulk construction validates once per record without repeatedly
        # scanning all previous references. Ordinary add() remains compatible
        # with callers that edit the public templates list between additions.
        self._building_keys=set();self._building_bases=0
        try:
            for template in templates or []:self.add(template)
        finally:del self._building_keys,self._building_bases

    def add(self,template):
        if not isinstance(template,dict):raise ValueError("Invalid feature template")
        sequence=normalize_dna(template.get("sequence",""))
        minimum=9 if template.get('allow_short') is True else 15
        alphabet='ACGTRYSWKMBDHVN' if template.get('allow_ambiguity') is True else 'ACGT'
        if not minimum<=len(sequence)<=50_000 or set(sequence)-set(alphabet):
            raise ValueError("Templates require 15–50,000 unambiguous DNA bases; explicit short/IUPAC reference templates are supported")
        name=template.get("name","");kind=template.get("type","misc_feature")
        if not isinstance(name,str) or not name.strip() or not isinstance(kind,str):raise ValueError("Each template needs a name and feature type")
        if not isinstance(template.get("qualifiers",{}),dict):raise ValueError("Feature qualifiers must be an object")
        if template.get("color") is not None and not isinstance(template["color"],str):raise ValueError("Feature color must be a string")
        key=(name.strip(),kind,sequence);building=hasattr(self,'_building_keys')
        if (key in self._building_keys if building else any((t['name'],t['type'],t['sequence'])==key for t in self.templates)):return False
        bases=self._building_bases if building else sum(len(t['sequence']) for t in self.templates)
        if len(self.templates)>=5000 or bases+len(sequence)>8_000_000:
            raise ValueError("A library is limited to 5,000 templates and 8 million DNA bases")
        self.templates.append(dict(name=name.strip(),type=kind,sequence=sequence,color=template.get("color"),
                                   qualifiers=deepcopy(template.get("qualifiers",{})),notes=str(template.get("notes",""))))
        for flag in ('allow_short','allow_ambiguity'):
            if template.get(flag) is True:self.templates[-1][flag]=True
        if building:self._building_keys.add(key);self._building_bases+=len(sequence)
        return True

    @classmethod
    def load(cls,path):
        if Path(path).stat().st_size>32_000_000:raise ValueError("Feature library file exceeds 32 MB")
        with open(path,encoding="utf-8-sig") as stream:data=json.load(stream)
        if not isinstance(data,dict) or data.get("format")!="govinde-feature-library" or data.get("version")!=1:
            raise ValueError("Choose a Govinde feature library file")
        if not isinstance(data.get("templates"),list):raise ValueError("Invalid library template list")
        return cls(data["templates"])

    def save(self,path):
        destination=Path(path);temporary=None
        try:
            with tempfile.NamedTemporaryFile(mode="w",encoding="utf-8",dir=destination.parent,delete=False,suffix=".tmp") as stream:
                temporary=stream.name
                json.dump(dict(format="govinde-feature-library",version=1,templates=self.templates),stream,ensure_ascii=False,indent=2)
            os.replace(temporary,destination);temporary=None
        finally:
            if temporary and os.path.exists(temporary):os.unlink(temporary)

    def detect(self,sequence,similarity=False,min_identity=.95,min_coverage=.8,protein=False):
        if not sequence.seq:raise ValueError("Open a DNA sequence first")
        if len(sequence)>200_000:raise ValueError("Exact feature detection is limited to 200,000 reference bases")
        n=len(sequence);results=[];seen={feature_key(f) for f in sequence.features};complete_pairs=set()
        for template in self.templates:
            dna=template["sequence"]
            if len(dna)>n:continue
            text=sequence.seq+(sequence.seq[:len(dna)-1] if sequence.is_circular else "")
            reverse=dna.translate(COMPLEMENT)[::-1]
            orientations=[(dna,1)] if reverse==dna else [(dna,1),(reverse,-1)]
            for query,strand in orientations:
                ambiguous=bool(set(query)-set('ACGT'))
                if ambiguous:
                    import re
                    codes=dict(A='A',C='C',G='G',T='T',R='AG',Y='CT',S='CG',W='AT',K='GT',M='AC',B='CGT',D='AGT',H='ACT',V='ACG',N='ACGT')
                    positions=iter(m.start() for m in re.finditer('(?='+''.join('['+codes[c]+']' for c in query)+')',text))
                    start=next(positions,-1)
                else:start=text.find(query)
                while start>=0 and start<n:
                    complete_pairs.add((template['name'],template['sequence'],strand))
                    end=start+len(query)
                    parts=_matched_parts(start,end,n,strand)
                    feature=Feature(name=template["name"],type=template["type"],start=0 if parts else start,
                        end=n if parts else end,strand=strand,parts=parts,color=template["color"],
                        qualifiers=_match_evidence(template,1,1,True,"exact_dna"),
                        notes="Current match: exact DNA identity and full template coverage (100% / 100%)."+_template_notes(template))
                    if ambiguous:
                        identity=sum(a==b for a,b in zip(query,text[start:end]))/len(query)
                        feature.qualifiers.update(gge_match_method='iupac_dna',gge_match_identity=f'{identity:.6f}',gge_match_compatible='1.000000')
                        feature.qualifiers['inference']='similar to DNA sequence:full IUPAC-compatible reference match to '+template['name']
                        feature.notes=f'Full IUPAC-compatible reference match; literal DNA identity {identity:.1%}. Ambiguous reference positions permit concrete target bases; target ambiguity is not treated as evidence. Review before annotation.'+_template_notes(template)
                        if feature.type=='CDS':
                            feature.type='misc_feature'
                            for key in ('translation','codon_start','transl_except','ribosomal_slippage'):feature.qualifiers.pop(key,None)
                    if len(query)<15:
                        feature.qualifiers['gge_match_short_motif']='true'
                        feature.notes+='\nShort motif: review its location and biological context before adding; a short sequence alone does not establish function.'
                    key=feature_key(feature)
                    if "transl_except" in feature.qualifiers or "ribosomal_slippage" in feature.qualifiers:
                        feature.qualifiers["gge_translation_review"]="Template exception coordinates must be reviewed in the target document"
                    if key not in seen:
                        results.append(feature);seen.add(key)
                        if len(results)>5000:raise ValueError("More than 5,000 feature matches. Use a smaller library or longer templates.")
                    start=next(positions,-1) if ambiguous else text.find(query,start+1)
        if protein:
            from .feature_protein import protein_hits
            for template,start,end,strand,identity,coverage,peptide,table,missing_stop in protein_hits(sequence,self.templates):
                complete_pairs.add((template['name'],template['sequence'],strand))
                parts=_matched_parts(start,end,n,strand)
                qualifiers=_match_evidence(template,identity,coverage,False,'exact_protein')
                qualifiers.update(gge_match_protein_identity='1.000000',gge_match_protein_coverage='1.000000',codon_start=['1'],transl_table=[str(table)],translation=[peptide])
                qualifiers['inference']='similar to AA sequence:exact translated protein match to '+template['name']
                feature=Feature(name=template['name'],type='CDS',start=0 if parts else start,end=n if parts else end,
                    strand=strand,parts=parts,color=template['color'],qualifiers=qualifiers,
                    notes=f'Current match: exact protein identity and full protein coverage (100% / 100%); DNA identity {identity:.1%}, DNA template coverage {coverage:.1%}. '+
                        ('The template terminal stop is absent at this target position; the annotation covers the matching protein only. ' if missing_stop else '')+
                        'Protein identity does not establish expression or function.'+_template_notes(template))
                key=feature_key(feature)
                if key not in seen:
                    results.append(feature);seen.add(key)
                    if len(results)>5000:raise ValueError('More than 5,000 feature matches. Use fewer or longer templates.')
        if similarity:
            if not .8<=min_identity<=1 or not .5<=min_coverage<=1:raise ValueError("Similarity identity must be 80–100%; coverage 50–100%")
            from Bio.Align import PairwiseAligner
            aligner=PairwiseAligner(mode="local",match_score=2,mismatch_score=-3,open_gap_score=-5,extend_gap_score=-1)
            from .feature_similarity import best_alignment
            budget=[0]
            for template in self.templates:
                dna=template["sequence"]
                if len(dna)<15 or set(dna)-set('ACGT'):continue
                text=sequence.seq+(sequence.seq[:min(n-1,len(dna)-1)] if sequence.is_circular else "")
                for query,strand in [(dna,1),(dna.translate(COMPLEMENT)[::-1],-1)]:
                    if (template['name'],dna,strand) in complete_pairs:continue
                    best=best_alignment(aligner,text,query,budget)
                    if best is None:continue
                    alignment,offset,seeded=best
                    target,reference=alignment.aligned
                    if not len(target):continue
                    a,b=offset+int(target[0][0]),offset+int(target[-1][1])
                    if a>=n or b-a>n:continue
                    covered=sum(int(y-x) for x,y in reference)
                    matches=sum(sum(text[offset+int(x)+k]==query[int(u)+k] for k in range(int(y-x))) for (x,y),(u,v) in zip(target,reference))
                    identity=matches/alignment.length;coverage=covered/len(dna)
                    if covered<15 or identity<min_identity or coverage<min_coverage:continue
                    parts=_matched_parts(a,b,n,strand)
                    exact=identity==coverage==1
                    feature=Feature(name=template["name"],type=template["type"] if exact else "misc_feature",
                        start=0 if parts else a,end=n if parts else b,strand=strand,parts=parts,color=template["color"],
                        qualifiers=_match_evidence(template,identity,coverage,exact,'local_dna_alignment'),
                        notes=f"{'Exact' if exact else 'Putative partial/similar'} match; identity {identity:.1%}, template coverage {coverage:.1%}. Original template type: {template['type']}. Best local match per template/strand; tied placements are not enumerated. "+('Seeded candidate search; highly diverged or short partial matches can be missed. ' if seeded else '')+"Review biological identity before annotation."+_template_notes(template))
                    if seeded:feature.qualifiers['gge_match_search']='seeded_candidate_windows'
                    key=feature_key(feature)
                    if key not in seen:
                        results.append(feature);seen.add(key)
                        if len(results)>5000:raise ValueError('More than 5,000 feature matches. Use fewer or longer templates.')
        return sorted(results,key=lambda f:(min(a for a,b in f.parts) if f.parts else f.start,f.name,f.strand))
