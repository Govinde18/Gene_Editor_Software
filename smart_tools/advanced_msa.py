"""Local real-engine MSA adapters with verified row/identity preservation."""
from pathlib import Path
from io import StringIO
import sys,os,tempfile,subprocess,shutil
from Bio import SeqIO
from core.alignment_io import validate_alignment

ENGINES=('MUSCLE','MAFFT','Clustal Omega','T-Coffee')


def engine_paths(overrides=None):
    root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))/'third_party'
    choices={'MUSCLE':root/'muscle/muscle.exe','MAFFT':root/'mafft/mafft-win/mafft.bat','Clustal Omega':root/'clustalo/clustalo.exe','T-Coffee':root/'tcoffee/t_coffee.exe'}
    commands={'MUSCLE':'muscle','MAFFT':'mafft','Clustal Omega':'clustalo','T-Coffee':'t_coffee'}
    return {name:str(Path((overrides or {}).get(name) or (p if p.is_file() else shutil.which(commands[name]) or p)).resolve()) for name,p in choices.items()}


def parse_input(text,molecule='DNA'):
    from core.sequence import normalize_dna
    from core.rna import normalize_rna
    from core.protein import normalize_protein
    if molecule not in ('DNA','RNA','protein'):raise ValueError('Choose DNA, RNA or protein')
    records=list(SeqIO.parse(StringIO(text),'fasta'))
    if not 2<=len(records)<=200:raise ValueError('Choose 2–200 FASTA sequences')
    normalize={'DNA':normalize_dna,'RNA':normalize_rna,'protein':normalize_protein}[molecule]
    names=[r.description.strip() for r in records];seqs=[normalize(str(r.seq)) for r in records]
    if len(set(names))!=len(names) or any(not n or len(n)>200 or any(c in n for c in '\r\n\t') for n in names):raise ValueError('Use unique single-line names up to 200 characters')
    if not all(seqs) or max(map(len,seqs))>50000 or sum(map(len,seqs))>300000:raise ValueError('Limit analysis to 50,000 symbols per sequence and 300,000 total')
    if molecule=='protein' and any(set(s)-set('ACDEFGHIKLMNPQRSTVWYBXZ') for s in seqs):raise ValueError('Protein alignment supports standard residues and B/X/Z; remove stops or unsupported J/U/O')
    return names,seqs


def align_engine(names,sequences,molecule='DNA',engine='MUSCLE',paths=None,threads=2,strategy='default'):
    if engine not in ENGINES or type(threads) is not int or not 1<=threads<=8 or strategy not in ('default','accurate','fast'):raise ValueError('Invalid alignment engine options')
    names,sequences=parse_input(''.join('>'+n+'\n'+s+'\n' for n,s in zip(names,sequences)),molecule) if len(names)==len(sequences) else ([],[])
    if not names:raise ValueError('Name/sequence counts differ')
    executable=engine_paths(paths)[engine]
    if not Path(executable).is_file():raise ValueError(engine+' is not installed; choose its executable in Engine Settings')
    from core.process_runner import run_local
    with tempfile.TemporaryDirectory(prefix='gge-msa-') as folder:
        directory=Path(folder);source=directory/'input.fa';output=directory/'alignment.afa';log=directory/'log.txt';errors=directory/'errors.txt'
        input_sequences=[s.replace('U','T') if molecule=='RNA' else s for s in sequences]
        source.write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(input_sequences)),encoding='ascii')
        if engine=='MUSCLE':args=[executable,'-super5' if strategy=='fast' else '-align',str(source),'-output',str(output),'-threads',str(threads),'-amino' if molecule=='protein' else '-nt']
        elif engine=='MAFFT':
            args=[executable,'--thread',str(threads),'--amino' if molecule=='protein' else '--nuc','--out',str(output)]
            args+=['--localpair','--maxiterate','1000'] if strategy=='accurate' else ['--retree','1','--maxiterate','0'] if strategy=='fast' else ['--auto']
            args.append(str(source))
        elif engine=='Clustal Omega':args=[executable,'-i',str(source),'-o',str(output),'--outfmt=fasta','--force','--threads='+str(threads),'--seqtype='+('Protein' if molecule=='protein' else 'DNA')]
        else:args=[executable,str(source),'-output','fasta_aln','-outfile',str(output),'-n_core',str(threads),'-type','protein' if molecule=='protein' else 'dna']
        env=None
        if engine=='MAFFT' and (Path(executable).parent/'usr/bin/bash.exe').is_file():
            base=Path(executable).parent
            args=[str(base/'usr/bin/bash.exe'),'/usr/bin/mafft',*args[1:]]
            env=dict(os.environ,MAFFT_BINARIES='/usr/lib/mafft',PATH=str(base/'usr/bin')+os.pathsep+os.environ.get('PATH',''))
        elif os.name=='nt' and Path(executable).suffix.lower() in ('.bat','.cmd'):
            if any(any(c in a for c in '&|<>^%!\r\n"') for a in args):raise ValueError('Move the engine to a path without command-shell special characters')
            args=[os.environ.get('COMSPEC','cmd.exe'),'/d','/s','/c','"'+subprocess.list2cmdline(args)+'"']
        run_local(args,folder,str(log),str(errors),env=env)
        if not output.is_file() or output.stat().st_size>10000000:raise ValueError('The engine did not produce a supported alignment')
        with output.open(encoding='ascii') as stream:records=list(SeqIO.parse(stream,'fasta'))
        by_id={r.id:str(r.seq).upper().replace('.','-') for r in records}
        if len(records)!=len(names) or set(by_id)!={f'r{i}' for i in range(len(names))}:raise ValueError('Engine output does not preserve input row identities')
        rows=[by_id[f'r{i}'] for i in range(len(names))]
        if any(r.replace('-','')!=s for r,s in zip(rows,input_sequences)):raise ValueError('Engine output changed an input sequence; result was rejected')
        if molecule=='RNA':rows=[r.replace('T','U') for r in rows]
        return validate_alignment(dict(format='gge-alignment',version=1,name=engine+' alignment',molecule=molecule,names=names,rows=rows,
            notes=f'{engine}; strategy {strategy}; threads {threads}. Local execution; input row identity and ungapped sequences verified. Orientation is supplied by the user.',provenance=dict(engine=engine,strategy=strategy,threads=threads)))
