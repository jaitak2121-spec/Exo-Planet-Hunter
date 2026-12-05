"""Regression checks for TPS field isolation and label linkage geometry."""
import tempfile
import unittest
from pathlib import Path

from cosmothon_ml.spoc_followup.acquire import linkage, tps_fields


class TriggerClockTest(unittest.TestCase):
    def test_uses_original_tps_clock_and_ignores_dv_fit(self):
        xml = """<dvTargetResults xmlns="http://www.nasa.gov/2018/TESS/DV" ticId="42">
          <planetResults planetNumber="1">
            <allTransitsFit><modelParameters>
              <modelParameter name="transitEpochBtjd" value="1900.0"/>
              <modelParameter name="orbitalPeriodDays" value="1.0"/>
            </modelParameters></allTransitsFit>
            <planetCandidate planetNumber="1" epochTjd="1875.125"
                            orbitalPeriodInDays="2.5" trialTransitPulseDurationInHours="2.0"/>
          </planetResults>
        </dvTargetResults>"""
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "candidate.xml"
            path.write_text(xml)
            self.assertEqual(list(tps_fields(path, 42)), [dict(tce=1, period=2.5, epoch=1875.125, hours=2.)])
            with self.assertRaises(ValueError):
                list(tps_fields(path, 43))

    def test_phase_is_circular_and_half_period_alias_fails(self):
        trigger = dict(period=2., epoch=3001.99, hours=2.)
        reference = dict(catalogue_period=2., catalogue_epoch=2500., catalogue_hours=2.)
        match = linkage(trigger, reference)
        self.assertIsNotNone(match)
        self.assertAlmostEqual(match[1], .01)
        self.assertIsNone(linkage(dict(trigger, epoch=3001.), reference))
        self.assertIsNone(linkage(dict(trigger, period=1.), reference))


if __name__ == "__main__":
    unittest.main()
