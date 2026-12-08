"""Explicit display boundaries supplied by assembly planners, never motif guesses."""
from copy import deepcopy
from core.workspace_state import reference_hash


def attach_junctions(product,rows):
    """Rows: left name, right name, zero-based boundary, model evidence text."""
    n=len(product);records=[]
    if not n:raise ValueError('Cannot record junctions for an empty product')
    for left,right,boundary,detail in rows:
        if type(boundary) is not int or not 0<=boundary<=n:raise ValueError('Assembly boundary is outside the product')
        records.append(dict(left=str(left) or 'Fragment',right=str(right) or 'Fragment',boundary=boundary%n if product.is_circular else boundary,detail=str(detail)))
    data=dict(version=1,length=n,circular=product.is_circular,product_sha256=reference_hash(product.seq),junctions=records)
    product.file_metadata=dict(product.file_metadata,assembly_junctions=data)
    read_junctions(product)
    return data


def read_junctions(product):
    data=product.file_metadata.get('assembly_junctions')
    if data is None:return None
    if not isinstance(data,dict) or type(data.get('version')) is not int or data['version']!=1:raise ValueError('Unsupported assembly-junction record')
    n=len(product)
    if n<=0:raise ValueError('Cannot inspect junctions of an empty product')
    if type(data.get('length')) is not int or data['length']!=n or type(data.get('circular')) is not bool or data['circular']!=product.is_circular or data.get('product_sha256')!=reference_hash(product.seq):raise ValueError('Junction coordinates belong to a different product. Preview again.')
    rows=data.get('junctions')
    if not isinstance(rows,list) or len(rows)>1000:raise ValueError('Invalid assembly-junction list')
    for row in rows:
        if not isinstance(row,dict) or type(row.get('boundary')) is not int or not 0<=row['boundary']<(n if product.is_circular else n+1):raise ValueError('Invalid product boundary')
        for key,limit in (('left',1000),('right',1000),('detail',20000)):
            if not isinstance(row.get(key),str) or len(row[key])>limit:raise ValueError('Invalid assembly-junction description')
    return deepcopy(data)


def junction_context(product,index,flank=20):
    data=read_junctions(product)
    if data is None or type(index) is not int or not 0<=index<len(data['junctions']):raise ValueError('No coordinate-backed junction selected')
    if type(flank) is not int or not 5<=flank<=100:raise ValueError('Use 5–100 flanking bases')
    row=data['junctions'][index];n=len(product);b=row['boundary']
    if product.is_circular:
        before=min(flank,n//2);after=min(flank,n-before);start=(b-before)%n;stop=start+before+after
        ranges=[[start,min(n,stop)]]+([[0,stop-n]] if stop>n else [])
    else:
        start=max(0,b-flank);stop=min(n,b+flank);before=b-start;ranges=[[start,stop]]
    text=''.join(product.seq[a:c] for a,c in ranges)
    regions='; '.join(f'{a+1}–{c}' for a,c in ranges)
    label=(f'before base {b+1}' if b<n else f'after base {n}')+(' (circular closure)' if product.is_circular and b==0 else '')
    report='\n'.join([f"{row['left']} → {row['right']}",'Product boundary: '+label,'Context regions (1-based): '+regions,
        "5′-"+text[:before]+' | '+text[before:]+"-3′",'Model evidence: '+row['detail'],
        'Boundary is the planner’s fragment transition convention; shared homology does not locate a unique biochemical crossover.',
        'Product SHA-256: '+data['product_sha256']])
    return dict(ranges=ranges,boundary=b,text=report,sequence=text)
