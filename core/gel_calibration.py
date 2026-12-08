"""Measured distance calibration; no extrapolation beyond observed standards."""
from bisect import bisect_left
from math import isfinite,log10
import json
from pathlib import Path


def validate_calibration(data):
    if not isinstance(data,dict) or data.get('format')!='gge-gel-calibration' or data.get('version')!=1:raise ValueError('Choose a Govinde measured gel calibration')
    if not isinstance(data.get('source'),str) or not data['source'].strip() or len(data['source'])>2000:raise ValueError('Identify the measured gel/calibration source')
    conditions=data.get('conditions',{})
    if not isinstance(conditions,dict):raise ValueError('Invalid calibration conditions')
    if not isinstance(conditions.get('buffer'),str) or not conditions['buffer'].strip():raise ValueError('Calibration must identify buffer')
    for key in ('agarose_percent','field_v_cm','run_minutes','gel_length_mm'):
        v=conditions.get(key)
        if type(v) not in (float,int) or not isfinite(v) or v<=0:raise ValueError('Calibration requires positive agarose %, V/cm, minutes and gel length in mm')
    points=data.get('points')
    if not isinstance(points,list) or not 3<=len(points)<=200:raise ValueError('Supply 3–200 measured [bp, distance_mm] standards')
    for p in points:
        if not isinstance(p,list) or len(p)!=2 or type(p[0]) is not int or not 10<=p[0]<=100_000_000 or type(p[1]) not in (int,float) or not isfinite(p[1]) or not 0<=p[1]<=conditions['gel_length_mm']:raise ValueError('Invalid calibration standard')
    previous_bp=previous_dist=None
    for p in sorted(points):
        bp,d=p
        if previous_bp is not None and (bp<=previous_bp or d>=previous_dist):raise ValueError('Standard sizes must be unique and migration must decrease with size')
        previous_bp,previous_dist=bp,d
    return data


def migration_mm(bp,data):
    data=validate_calibration(data);points=sorted(data['points'])
    if not points[0][0]<=bp<=points[-1][0]:return None
    sizes=[p[0] for p in points];i=bisect_left(sizes,bp)
    if i<len(points) and sizes[i]==bp:return points[i][1]
    (a,x),(b,y)=points[i-1:i+1]
    fraction=(log10(bp)-log10(a))/(log10(b)-log10(a))
    return x+fraction*(y-x)


def load_calibration(path):
    if Path(path).stat().st_size>100_000:raise ValueError('Calibration file exceeds 100 kB')
    return validate_calibration(json.loads(Path(path).read_text(encoding='utf-8')))


def validate_gel(data):
    if not isinstance(data,dict) or data.get('format')!='gge-gel' or data.get('version')!=1:raise ValueError('Choose a Govinde saved gel')
    lanes=data.get('lanes')
    if not isinstance(lanes,list) or not 0<=len(lanes)<=30:raise ValueError('Use at most 30 sample lanes')
    for lane in lanes:
        if not isinstance(lane,list) or len(lane)!=2:raise ValueError('Invalid gel lane')
        name,sizes=lane
        if not isinstance(name,str) or len(name)>100 or not isinstance(sizes,list) or len(sizes)>200 or any(type(s) is not int or not 10<=s<=100_000_000 for s in sizes):raise ValueError('Invalid gel lane')
    sizes=data.get('ladder',[])
    if not isinstance(sizes,list) or not 1<=len(sizes)<=200 or any(type(s) is not int or not 10<=s<=100_000_000 for s in sizes):raise ValueError('Invalid ladder')
    if data.get('calibration'):validate_calibration(data['calibration'])
    return data
