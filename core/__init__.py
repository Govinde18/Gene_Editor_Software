from pathlib import Path
import sys
_vendor=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))/'third_party/python'
if _vendor.is_dir() and str(_vendor) not in sys.path:sys.path.insert(0,str(_vendor))
from .engine import CoreEngine
from .sequence import Sequence
from .features import Feature
