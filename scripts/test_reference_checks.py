"""Run with python -O to verify that invalid MoonBit output cannot pass."""
import json
import subprocess
import sys
import unittest
from unittest.mock import patch

import fit_reference_check
import reference_check


class ReferenceChecks(unittest.TestCase):
    def rejects(self, script, record, count, reason):
        stdout = (json.dumps(record) + '\n') * count
        result = subprocess.CompletedProcess([], 0, stdout=stdout)
        with patch('subprocess.run', return_value=result), patch.object(sys, 'argv', [script.__file__]):
            with self.assertRaisesRegex(AssertionError, reason):
                script.main()

    def test_empty_output(self):
        for script in (reference_check, fit_reference_check):
            with self.subTest(script=script.__name__):
                self.rejects(script, {}, 0, 'count')

    def test_synthesis(self):
        size = 17 * 33
        for reason, values in [
            ('shape', [0]),
            ('non-finite', [float('nan')] * size),
            ('absolute error', [0] * size),
        ]:
            with self.subTest(reason=reason):
                self.rejects(reference_check, {'kind': 'synthesis', 'value': values}, 56, reason)

    def test_reference_rank(self):
        with patch.object(reference_check, 'lstsq', return_value=(None, None, 8, None)):
            self.rejects(reference_check, {'kind': 'fit', 'value': []}, 56, 'rank')

    def test_weighted_fit(self):
        record = dict(degree=0, weights=[1, 1], values=[-1, 1], coefficients=[0], rms=1, rank=1)
        for field, value, reason in [
            ('rank', 0, 'rank'),
            ('coefficients', [0, 0], 'shape'),
            ('coefficients', [float('inf')], 'non-finite'),
            ('rms', float('nan'), 'non-finite'),
            ('coefficients', [1], 'coefficient error'),
            ('rms', 0, 'RMS error'),
        ]:
            with self.subTest(field=field, reason=reason):
                self.rejects(fit_reference_check, {**record, field: value}, 40, reason)


if __name__ == '__main__':
    unittest.main()
