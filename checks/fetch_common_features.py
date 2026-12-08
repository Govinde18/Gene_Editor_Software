"""Rebuild the public-accession library; never reads or uploads local documents."""
import hashlib,json,sys,time,urllib.request
from pathlib import Path
from io import StringIO
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from core.feature_library import FeatureLibrary

ROOT=Path(__file__).resolve().parents[1]
ACCESSIONS=('J01749.1','L09137.2','X06403.1','X52327.1','U55762.1','EF442785.1','U13853.1')


def main():
    library=FeatureLibrary();sources=[];folder=ROOT/'third_party/common_features';folder.mkdir(parents=True,exist_ok=True)
    for accession in ACCESSIONS:
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id='+accession+'&rettype=gbwithparts&retmode=text&tool=GovindeGeneEditor'
        with urllib.request.urlopen(url,timeout=30) as response:raw=response.read(1_000_001)
        if len(raw)>1_000_000:raise ValueError('Unexpected source size')
        record=SeqIO.read(StringIO(raw.decode()),'genbank')
        if record.id!=accession:raise ValueError('Accession/version changed; review the new source first')
        (folder/(accession+'.gb')).write_bytes(raw)
        sources.append(dict(accession=accession,url=url,sha256=hashlib.sha256(raw).hexdigest()))
        for feature in ([] if accession in ('EF442785.1','U13853.1') else record.features):
            if feature.type not in ('CDS','rep_origin','promoter','terminator','regulatory','protein_bind','misc_binding'):continue
            if feature.location is None or any(p.ref for p in feature.location.parts):continue
            if len(feature.location.parts)>1:continue
            # Uncertain boundaries are unsuitable for a definitive whole-feature template.
            if any(type(p).__name__!='ExactPosition' for p in (feature.location.start,feature.location.end)):continue
            sequence=str(feature.extract(record.seq)).upper()
            if not 15<=len(sequence)<=5000 or set(sequence)-set('ACGT'):continue
            qualifiers=feature.qualifiers
            name=next((qualifiers[k][0] for k in ('label','gene','product','note') if qualifiers.get(k)),feature.type)
            library.add(dict(name=name[:180],type=feature.type,sequence=sequence,
                qualifiers={**qualifiers,'inference':'similar to DNA sequence:INSDC:'+accession,'citation':'https://www.ncbi.nlm.nih.gov/nuccore/'+accession},
                notes='Public INSDC template from '+accession+'; source region '+str(feature.location)+'. Sequence similarity does not establish function. Review identity, feature boundaries and context.'))
        time.sleep(.4)
    from checks.extend_common_features import add_curated_puc19
    add_curated_puc19(library,folder)
    library.save(folder/'published.ggefeatures');(folder/'sources.json').write_text(json.dumps(sources,indent=2))
    from checks.extend_common_features import main as extend_reviewed
    extend_reviewed()
    library=FeatureLibrary.load(folder/'published.ggefeatures')
    print(str(len(library.templates))+' templates from '+', '.join(ACCESSIONS))
    for template in library.templates:print(template['name'],template['type'],len(template['sequence']))


if __name__=='__main__':main()
