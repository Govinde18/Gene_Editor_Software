"""Bounded, versioned document display preferences; no biological edits."""
import json

FLAGS=('comp','feat','enz','prim','trans','colors','align','three','minimap','minimap_preview','feature_trans','orfs','alternative_starts','auto_frame')
COLOR_MODES=('History Colors','Custom DNA Colors','GC Content','Purine/Pyrimidine','Nucleotide Colors')
WIDTHS=(0,50,60,70,80,100)


def validate_display(value):
    if not isinstance(value,dict) or len(json.dumps(value,allow_nan=False))>30000 or value.get('version')!=1:raise ValueError('Invalid sequence display preferences')
    flags=value.get('flags',{})
    if not isinstance(flags,dict) or any(k not in FLAGS or type(v) is not bool for k,v in flags.items()):raise ValueError('Invalid display switch')
    frames=value.get('frames',[])
    if not isinstance(frames,list) or len(frames)>6 or any(type(f) is not int or f not in (-3,-2,-1,1,2,3) for f in frames) or len(set(frames))!=len(frames):raise ValueError('Invalid reading frames')
    from smart_tools.genetic_code import available_genetic_codes
    if type(value.get('code',1)) is not int or value.get('code',1) not in {i for i,_ in available_genetic_codes()}:raise ValueError('Unsupported saved genetic code')
    minimum=value.get('orf_minimum',75)
    if type(minimum) is not int or not 6<=minimum<=30000 or minimum%3:raise ValueError('Invalid saved minimum ORF length')
    for key in ('orf_only','orf_require_start'):
        if key in value and type(value[key]) is not bool:raise ValueError('Invalid saved ORF switch')
    width=value.get('width',0)
    if value.get('color_mode','Nucleotide Colors') not in COLOR_MODES or type(width) is not int or not (width==0 or 10<=width<=1000):raise ValueError('Invalid saved sequence layout')
    if type(value.get('font_size',12)) is not int or not 8<=value.get('font_size',12)<=24:raise ValueError('Invalid saved sequence font size')
    if type(value.get('group_bases',False)) is not bool:raise ValueError('Invalid base grouping preference')
    search=value.get('search',{})
    if not isinstance(search,dict) or search.get('mode','DNA') not in ('DNA','Protein','Features','Primers','Enzymes','Annotations') or not isinstance(search.get('text',''),str) or len(search.get('text',''))>500 or type(search.get('visible',False)) is not bool:raise ValueError('Invalid saved sequence search')
    review=value.get('read_review',{})
    if not isinstance(review,dict) or type(review.get('row',0)) is not int or not 0<=review.get('row',0)<=30 or any(type(review.get(k,False)) is not bool for k in ('matches','highlight')):raise ValueError('Invalid read-review display')
    for key in ('map_features','map_enzymes','map_primers','map_labels','split_view'):
        if key in value and type(value[key]) is not bool:raise ValueError('Invalid map display switch')
    if value.get('split_orientation','top-bottom') not in ('top-bottom','side-by-side'):raise ValueError('Invalid split-view orientation')
    ratios=value.get('split_ratios',{})
    if not isinstance(ratios,dict) or any(key not in ('top-bottom','side-by-side') or not isinstance(pair,list) or len(pair)!=2 or any(type(x) is not int or not 1<=x<=999 for x in pair) or sum(pair)!=1000 for key,pair in ratios.items()):raise ValueError('Invalid split-view proportions')
    enzymes=value.get('enzymes')
    if enzymes is not None:
        if not isinstance(enzymes,dict) or not isinstance(enzymes.get('set'),str) or len(enzymes['set'])>200 or not isinstance(enzymes.get('checked'),list) or len(enzymes['checked'])>2000 or any(not isinstance(n,str) or len(n)>100 for n in enzymes['checked']):raise ValueError('Invalid saved enzyme selection')
    return value
