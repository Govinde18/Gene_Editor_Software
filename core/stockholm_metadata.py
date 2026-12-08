"""Stockholm 1.0 markup preservation; no structure/tree interpretation.

Specification: https://sonnhammer.sbc.su.se/Stockholm.html
Sequences are validated by Biopython; this retains GF/GS/GR/GC tags including
those not exposed by the installed AlignIO reader.
"""
import re


def _tag(value):return isinstance(value,str) and bool(re.fullmatch(r'[^\s\x00-\x1f]{1,100}',value))
def _text(value):return isinstance(value,str) and len(value)<=10000 and not any(c in value for c in '\r\n\x00')


def validate_stockholm(value,names,width):
    if not isinstance(value,dict) or value.get('version')!=1:raise ValueError('Invalid Stockholm annotation metadata')
    gf,gs,gr,gc,comments=(value.get(k) for k in ('gf','gs','gr','gc','comments'))
    def pairs(values):
        return isinstance(values,list) and len(values)<=2000 and all(isinstance(p,list) and len(p)==2 and _tag(p[0]) and _text(p[1]) for p in values)
    if not pairs(gf) or not isinstance(gs,list) or len(gs)!=len(names) or any(not pairs(row) for row in gs):raise ValueError('Invalid Stockholm descriptive annotations')
    def tracks(values):
        return isinstance(values,dict) and len(values)<=50 and all(_tag(tag) and isinstance(track,str) and len(track)==width and not any(c.isspace() or ord(c)<32 for c in track) for tag,track in values.items())
    if not tracks(gc) or not isinstance(gr,list) or len(gr)!=len(names) or any(not tracks(row) for row in gr):raise ValueError('Stockholm annotation track lengths must match alignment columns')
    if not isinstance(comments,list) or len(comments)>2000 or any(not _text(v) or not v.startswith('#') or v.startswith(('#=','# STOCKHOLM')) for v in comments):raise ValueError('Invalid Stockholm comments')
    return value


def parse_metadata(text,names,width):
    value=dict(version=1,gf=[],gs=[[] for _ in names],gr=[{} for _ in names],gc={},comments=[]);indices={name:i for i,name in enumerate(names)}
    for line in text.splitlines():
        line=line.strip()
        if not line or line.startswith('# STOCKHOLM') or line=='//':continue
        kind=line.split(None,1)[0]
        if kind in ('#=GF','#=GC'):
            items=line.split(None,2)
            if len(items)!=3:raise ValueError('Incomplete Stockholm file/column annotation')
            kind,tag,body=items
            if kind=='#=GF':value['gf'].append([tag,body])
            else:value['gc'][tag]=value['gc'].get(tag,'')+body
        elif kind in ('#=GS','#=GR'):
            items=line.split(None,3)
            if len(items)!=4 or items[1] not in indices:raise ValueError('Stockholm annotation refers to an unknown sequence')
            kind,name,tag,body=items;index=indices[name]
            if kind=='#=GS':value['gs'][index].append([tag,body])
            else:value['gr'][index][tag]=value['gr'][index].get(tag,'')+body
        elif line.startswith('#='):raise ValueError('Unsupported Stockholm annotation class; preserve the source file for review')
        elif line.startswith('#'):value['comments'].append(line)
    return validate_stockholm(value,names,width)


def render_stockholm(data):
    annotation=data.get('stockholm',dict(version=1,gf=[],gs=[[] for _ in data['names']],gr=[{} for _ in data['names']],gc={},comments=[]))
    validate_stockholm(annotation,data['names'],len(data['rows'][0]));lines=['# STOCKHOLM 1.0']+annotation['comments']
    for tag,value in annotation['gf']:
        lines.append(f"#=GF {tag} {len(data['names']) if tag=='SQ' else value}")
    if 'stockholm' not in data:lines.append(f"#=GF SQ {len(data['names'])}")
    for index,(name,row) in enumerate(zip(data['names'],data['rows'])):
        for tag,value in annotation['gs'][index]:lines.append(f'#=GS {name} {tag} {value}')
        if 'row_descriptions' in data and not any(tag=='DE' for tag,_ in annotation['gs'][index]):lines.append(f"#=GS {name} DE {data['row_descriptions'][index]}")
        lines.append(name+' '+row)
        for tag,value in annotation['gr'][index].items():lines.append(f'#=GR {name} {tag} {value}')
    for tag,value in annotation['gc'].items():lines.append(f'#=GC {tag} {value}')
    return '\n'.join(lines+['//',''])
