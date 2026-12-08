"""Read the immutable build profile bundled by the release builder."""
import json,sys
from pathlib import Path


def public_build():
    if not getattr(sys,'frozen',False):return False
    path=Path(getattr(sys,'_MEIPASS',Path(sys.executable).parent))/'release-profile.json'
    if not path.is_file():return False  # Older local previews predate the marker.
    return json.loads(path.read_text(encoding='utf-8')).get('profile')=='public-gpl'


def rna_folding_available():
    if public_build():return False
    from importlib.util import find_spec
    return find_spec('RNA') is not None
