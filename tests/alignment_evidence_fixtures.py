"""Generated alignment fixtures; no research sequences."""
def evidence():
    return dict(format='gge-alignment',version=1,name='Synthetic evidence',molecule='DNA',names=['forward','reverse'],rows=['AC--GT','AT--GT'],read_qualities=[[30,5,None,None,None,40],[40,30,None,None,20,10]],read_strands=[1,-1],source_coordinates=dict(version=1,positions=[[1,2,None,None,3,4],[7,6,None,None,5,4]],lengths=[8,10],directions=[1,-1],labels=['Original input calls: forward','Original input calls: reverse']))

STOCKHOLM='''# STOCKHOLM 1.0
# Synthetic annotation fixture
#=GF ID SyntheticFamily
#=GF DE Synthetic annotated alignment
#=GF CC First comment
#=GF CC Second comment
#=GF NH (one:0.1,two:0.2);
#=GF SQ 2
#=GS one AC SYNTH001
#=GS one DE First synthetic row
#=GS one DR PDB; SYNTH A;
#=GS one ZZ preserved custom tag
one AC-
two AT-
#=GR one PP 99.
#=GR one SS HH.
#=GC RF xx.
#=GC SS_cons <<.

one -GT
two -GT
#=GR one PP .87
#=GR one SS .HH
#=GC RF .xx
#=GC SS_cons .>>
//
'''
