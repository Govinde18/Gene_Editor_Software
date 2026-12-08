"""One display color for a primer across list, map, sequence and PCR views."""
from PySide6.QtGui import QColor
from ui import theme

def primer_color(primer):
    value=getattr(primer,'color',None)
    custom=QColor(value) if isinstance(value,str) else QColor()
    return custom.name() if custom.isValid() else theme.c('primer_fwd' if primer.strand==1 else 'primer_rev')
