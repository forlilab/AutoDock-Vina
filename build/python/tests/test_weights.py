"""Check the default weights exposed by the Python API."""

import unittest

from vina import Vina


class TestWeights(unittest.TestCase):
    def test_ad4_default_weights_round_trip(self):
        v = Vina(sf_name='ad4', cpu=1, verbosity=0)
        weights = v.info()['weights']
        self.assertEqual(weights, (0.1662, 0.1209, 0.1406, 0.1322, 50, 0.2983))
        v.set_weights(weights)
        self.assertEqual(v.info()['weights'], weights)
