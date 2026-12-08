"""Short functional transitions shared by maps, sequence hints and record trees."""
import weakref

_reduced=False
_listeners=[]
_DURATIONS={'map_zoom':140,'sequence_hint':280,'map_hint':700}


def reduced():return _reduced
def duration(kind):return 0 if _reduced else _DURATIONS[kind]


def subscribe(callback):
    reference=weakref.WeakMethod(callback)
    if not any(entry()==callback for entry in _listeners):_listeners.append(reference)


def set_reduced(enabled):
    global _reduced
    enabled=bool(enabled)
    if enabled==_reduced:return
    _reduced=enabled
    for reference in list(_listeners):
        callback=reference()
        if callback is None:_listeners.remove(reference);continue
        try:callback()
        except RuntimeError:_listeners.remove(reference)  # closed native widget
