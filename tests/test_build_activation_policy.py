"""Candidate builds must leave the validated launcher target untouched."""
import unittest
from build_app import activation_requested


class BuildActivationPolicyTests(unittest.TestCase):
    def test_unset_activation_never_publishes_candidate(self):
        self.assertFalse(activation_requested({}))

    def test_only_explicit_one_requests_activation(self):
        self.assertTrue(activation_requested({'GOVINDE_ACTIVATE_BUILD':'1'}))

    def test_disabled_empty_and_unrecognized_values_never_publish(self):
        for value in ('0','','false','yes','true','2',None):
            with self.subTest(value=value):self.assertFalse(activation_requested({'GOVINDE_ACTIVATE_BUILD':value}))
