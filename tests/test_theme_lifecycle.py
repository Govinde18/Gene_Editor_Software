"""Theme subscriptions must not retain discarded windows."""
import gc
import unittest
import weakref
from ui import theme


class ThemeLifecycleTests(unittest.TestCase):
    def test_bound_subscriber_does_not_retain_owner(self):
        class Listener:
            def refresh(self):pass
        owner=Listener();reference=weakref.ref(owner)
        theme.subscribe(owner.refresh)
        theme.subscribe(owner.refresh)
        self.assertEqual(sum(entry.get()==owner.refresh for entry in theme._subscribers),1)
        del owner;gc.collect()
        self.assertIsNone(reference())

    def test_free_callback_can_be_removed(self):
        callback=lambda:None
        theme.subscribe(callback);theme.unsubscribe(callback)
        self.assertFalse(any(entry.get()==callback for entry in theme._subscribers))
