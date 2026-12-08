import unittest
from core.focus_region import FocusRegion


class FocusRegionTests(unittest.TestCase):
    def test_contiguous_and_origin_spanning_ranges_keep_source_coordinates(self):
        region=FocusRegion(25,131,600);self.assertEqual(region.ranges,[(25,131)]);self.assertEqual(region.line_indices(60),[0,1,2]);self.assertEqual(region.size,106)
        wrapped=FocusRegion(570,23,600,True);self.assertEqual(wrapped.ranges,[(0,23),(570,600)])
        self.assertEqual(wrapped.line_indices(60),[0,9]);self.assertEqual(wrapped.size,53)
        self.assertEqual(wrapped.intersections(10,580),[(10,23),(570,580)])
        self.assertEqual(FocusRegion(25,25,600,True).size,600)
    def test_clamping_cannot_enter_hidden_regions(self):
        region=FocusRegion(570,23,600,True)
        self.assertEqual(region.clamp(30,0,60),23);self.assertEqual(region.clamp(540,9,60),570)
        self.assertFalse(region.contains(400));self.assertTrue(region.contains(600,caret=True))
    def test_invalid_and_zero_based_half_open_endpoints(self):
        self.assertEqual(FocusRegion(0,1,1).size,1)
        for args in ((0,0,100),(2,2,100),(-1,2,100),(2,101,100),(90,10,100),(True,3,100),(0,3,0)):
            with self.assertRaises(ValueError):FocusRegion(*args)


if __name__=='__main__':unittest.main()
