"""Rebuild the reviewed catalogue expansion from versioned public INSDC records.

Each tuple is a manually reviewed annotation, not an inferred coordinate or a
whole plasmid relabelled as a feature. Source bytes and extracts are auditable.
"""
import hashlib,json,sys
from pathlib import Path
from copy import deepcopy
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from Bio.SeqFeature import ExactPosition
from core.feature_library import FeatureLibrary

ROOT=Path(__file__).resolve().parents[1]
SPECS={
 'OQ630424.1':[(6,462,'f1 origin'),(602,619,'M13 forward primer site'),(669,686,'KS sequencing primer site'),(3538,3555,'SK sequencing primer site'),(3630,3647,'M13 reverse primer site'),(3654,3671,'lac operator'),(3678,3709,'lac promoter'),(3723,3745,'CAP binding site'),(4032,4621,'pUC high-copy origin'),(5652,5757,'AmpR promoter (extended)')],
 'MW987534.1':[(1124,2303,'EF-1alpha promoter'),(2347,3058,'mCherry'),(5634,6203,'PGK-tetO2 promoter')],
 'MW987525.1':[(235,858,'CMV-tetO2 promoter')],
 'MW770352.1':[(1722,2430,'mCherry (variant)')],
 'MK495752.1':[(1264,1612,'lacZ-alpha (pUC57 variant)'),(1994,2609,'pUC origin (pUC57 L0)')],
 'MK495751.1':[(11,631,'pUC origin (pUC57 LI)'),(946,1480,'Gentamicin acetyltransferase')],
 'KJ541671.2':[(36,150,'SITS ribosome binding region'),(159,189,'Myc epitope tag'),(198,222,'8xHis affinity tag'),(930,954,'PreScission cleavage region'),(954,1079,'attR1 recombination region'),(1772,2432,'Chloramphenicol acetyltransferase'),(2676,2697,'attR2 core region'),(2925,2961,'T7 terminator (short)'),(3093,3123,'lac promoter (reverse variant)'),(5107,5136,'AmpR promoter')],
 'KJ541672.1':[(1886,1987,'attR2 recombination region'),(3180,3217,'lac promoter (extended)')],
 'U25267.1':[(2,459,'f1 origin (LIC vector)'),(707,738,'LIC cloning region'),(834,956,'lacZ promoter region')],
 'Y14837.1':[(145,493,'lacZ-alpha (pUC57)'),(510,531,'lac operator (pUC57)'),(577,615,'CAP binding site (pUC57)'),(875,1490,'pMB1 replication region')],
 'X54202.1':[(135,182,'pRSET5a multiple cloning site')],
 'U47295.2':[(0,58,'pGL3 multiple cloning site'),(87,1740,'Firefly luciferase (luc+)'),(88,111,'GL primer2 binding site'),(1771,1993,'SV40 late poly(A) signal'),(2060,2080,'RV primer4 binding site'),(4657,4811,'Upstream poly(A) signal (pGL3)'),(4759,4779,'RV primer3 binding site')],
 'U55763.1':[(612,1410,'EGFP-C1 fusion coding region')],
 'U78872.1':[(257,992,'GST fusion coding region (pGEX-6P-1)'),(917,938,'PreScission recognition region (pGEX)'),(944,981,'pGEX-6P-1 multiple cloning site'),(2316,3013,'pBR322 replication region')],
 'LC760188.1':[(95,974,'araC regulator'),(4631,5177,'p15A origin (pBAD33)')],
 'AF234296.1':[(27,78,'pUC18 multiple cloning site'),(297,323,'T-DNA right border (pCAMBIA)'),(1363,2364,'pVS1 stability region'),(2956,3957,'pVS1 replication region'),(4366,4627,'pBR322 bom region'),(4766,5047,'pBR322 origin (pCAMBIA)'),(5337,6132,'Kanamycin phosphotransferase (pCAMBIA)'),(6556,6582,'T-DNA left border (pCAMBIA)'),(6648,6857,'CaMV poly(A) region'),(6872,7898,'Hygromycin phosphotransferase'),(7933,8714,'CaMV 35S promoter (pCAMBIA)'),(8861,8916,'lacZ promoter (pCAMBIA)')],
 'AF234297.1':[(2078,2331,'NOS poly(A) region'),(11014,11248,'lacZ-alpha (pCAMBIA1301)'),(11298,11836,'CaMV 35S promoter (short)')],
 'AF485783.1':[(789,1168,'ColE1 origin (pBI121)'),(2453,2478,'T-DNA right border (pBI121)'),(2518,2825,'NOS promoter'),(2837,3632,'Neomycin phosphotransferase II (pBI121)'),(4021,4277,'NOS terminator (pBI121 variant)'),(4973,5808,'CaMV 35S promoter (pBI121)'),(5844,7656,'Beta-glucuronidase (GUS)'),(7726,7979,'NOS terminator'),(8620,8646,'T-DNA left border (pBI121)'),(14140,14758,'oriV replication region (pBI121)')],
}

def expansion_templates(folder):
    templates=[]
    for accession,specs in SPECS.items():
        path=folder/(accession+'.gb');record=SeqIO.read(path,'genbank')
        assert record.id==accession
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        for start,end,name in specs:
            matches=[f for f in record.features if f.type!='gene' and f.location is not None and len(f.location.parts)==1 and int(f.location.start)==start and int(f.location.end)==end]
            assert len(matches)==1,(accession,name)
            f=matches[0];assert isinstance(f.location.start,ExactPosition) and isinstance(f.location.end,ExactPosition)
            dna=str(f.extract(record.seq)).upper();assert 15<=len(dna)<=5000 and not set(dna)-set('ACGT')
            q=deepcopy(f.qualifiers)
            kind=q.get('regulatory_class',[f.type])[0] if f.type=='regulatory' else f.type
            if kind=='polyA_signal_sequence':kind='polyA_signal'
            if f.type=='CDS':
                offset=int(q.get('codon_start',['1'])[0])-1;table=int(q.get('transl_table',['1'])[0])
                protein=str(f.extract(record.seq)[offset:].translate(table=table)).rstrip('*')
                if protein!=q['translation'][0]:
                    protein=str(f.extract(record.seq)[offset:].translate(table=table,cds=True))
                assert protein==q['translation'][0],(accession,name,'translation')
            q.update(source_accession=accession,source_region_1based=f'{start+1}..{end} ({"-" if f.location.strand<0 else "+"})',source_sha256=digest,
                     citation='https://www.ncbi.nlm.nih.gov/nuccore/'+accession,inference='similar to DNA sequence:INSDC:'+accession)
            templates.append(dict(name=name,type=kind,sequence=dna,color=None,qualifiers=q,
                notes=f'Public INSDC {accession}, exact annotated region {start+1}..{end}, strand {f.location.strand:+d}. Reviewed 2026-12-05. Source label: '+str(f.qualifiers.get('note',f.qualifiers.get('product',['']))[0])+'. Sequence identity does not establish activity; review the target context.'))
    return templates

def main():
    import argparse,shutil
    parser=argparse.ArgumentParser();parser.add_argument('--review-folder',type=Path,required=True);args=parser.parse_args()
    folder=ROOT/'third_party/common_features'
    # Evaluate every curated extract before touching the shipping catalogue.
    additions=expansion_templates(args.review_folder)
    library=FeatureLibrary.load(folder/'published.ggefeatures');seen={(t['type'],t['sequence']) for t in library.templates}
    count=0
    for template in additions:
        key=(template['type'],template['sequence'])
        if key not in seen:count+=library.add(template);seen.add(key)
    sources=json.loads((folder/'sources.json').read_text(encoding='utf-8'))
    for accession in SPECS:
        source=args.review_folder/(accession+'.gb');shutil.copyfile(source,folder/source.name)
        receipt=dict(accession=accession,url='https://www.ncbi.nlm.nih.gov/nuccore/'+accession,sha256=hashlib.sha256(source.read_bytes()).hexdigest(),storage='GenBank parsed and serialized with Biopython; sequence and qualifiers retained')
        sources=[r for r in sources if r['accession']!=accession]+[receipt]
    library.save(folder/'published.ggefeatures')
    (folder/'sources.json').write_text(json.dumps(sources,indent=2),encoding='utf-8')
    print(json.dumps(dict(added=count,published_templates=len(library.templates),curated_source_records=len(SPECS))))

if __name__=='__main__':main()
