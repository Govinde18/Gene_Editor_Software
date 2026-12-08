"""Deterministic label placement with an explicit overflow policy."""
from PySide6.QtCore import QRectF,Qt


def elide_label(text, metrics, width, suffix=''):
    """Shorten names first so an enzyme label can retain its cut coordinate."""
    if metrics.horizontalAdvance(text)<=width:return text
    if suffix and text.endswith(suffix) and width>=metrics.horizontalAdvance(suffix+'…'):
        return metrics.elidedText(text[:-len(suffix)],Qt.ElideRight,int(width-metrics.horizontalAdvance(suffix)))+suffix
    return metrics.elidedText(text,Qt.ElideRight,int(width))

def stack_labels(items, top, bottom, gap=4):
    """Keep a sorted vertical stack in bounds. Hide excess labels, never overlap."""
    ordered = sorted(items, key=lambda item: item["rect"].center().y())
    kept, hidden = [], []
    height = 0
    for item in ordered:
        size = item["rect"].height() + (gap if kept else 0)
        if height + size <= bottom - top:
            kept.append(item); height += size
        else:
            hidden.append(item)
    for index, item in enumerate(kept):
        rect = item["rect"]
        rect.moveTop(max(top, rect.top(), kept[index-1]["rect"].bottom() + gap if index else top))
    if kept and kept[-1]["rect"].bottom() > bottom:
        kept[-1]["rect"].moveBottom(bottom)
        for index in range(len(kept)-2, -1, -1):
            kept[index]["rect"].moveBottom(min(kept[index]["rect"].bottom(), kept[index+1]["rect"].top()-gap))
    return kept, hidden
