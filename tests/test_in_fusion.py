import random
import unittest

from cloning.in_fusion import plan_in_fusion
from core.sequence import Sequence


class InFusionPlanningTests(unittest.TestCase):
    def setUp(self):
        rng = random.Random(7319)
        self.vector_bases = "".join(rng.choice("ACGT") for _ in range(520))
        self.insert_a = "".join(rng.choice("ACGT") for _ in range(90))
        self.insert_b = "".join(rng.choice("ACGT") for _ in range(75))
        self.vector = Sequence(name="Synthetic vector", seq=self.vector_bases, topology="circular")

    def test_insertion_product_and_terminal_homology_primers(self):
        position = 207
        plan = plan_in_fusion(self.vector, [("insert", self.insert_a)], position,
                              overlap=15)
        self.assertEqual(plan.product.seq,
                         self.vector_bases[:position] + self.insert_a + self.vector_bases[position:])
        self.assertEqual(plan.product.topology, "circular")
        self.assertEqual(len(plan.primers), 2)
        self.assertEqual(plan.primers[0].overlap_region, self.vector_bases[position-15:position])
        self.assertEqual(plan.primers[1].overlap_region,
                         self.vector_bases[position:position+15].translate(str.maketrans("ACGT", "TGCA"))[::-1])
        self.assertIn("In-Fusion", plan.report())
        self.assertEqual(len(plan.junctions), 2)

    def test_replacement_and_ordered_multiple_inserts(self):
        start, end = 140, 188
        plan = plan_in_fusion(self.vector, [("first", self.insert_a), ("second", self.insert_b)],
                              start, end, overlap=18)
        self.assertEqual(plan.product.seq,
                         self.vector_bases[:start] + self.insert_a + self.insert_b + self.vector_bases[end:])
        self.assertEqual([primer.name for primer in plan.primers],
                         ["1_first_F", "1_first_R", "2_second_F", "2_second_R"])
        self.assertEqual(len(plan.junctions), 3)
        self.assertEqual(len(plan.pcr_products), 2)

    def test_rejects_unsupported_inputs(self):
        linear = Sequence(name="linear", seq=self.vector_bases, topology="linear")
        with self.assertRaisesRegex(ValueError, "circular vector"):
            plan_in_fusion(linear, [("insert", self.insert_a)], 10)
        with self.assertRaisesRegex(ValueError, "A/C/G/T"):
            plan_in_fusion(self.vector, [("ambiguous", "N" + self.insert_a[1:])], 10)
        with self.assertRaisesRegex(ValueError, "15–60"):
            plan_in_fusion(self.vector, [("insert", self.insert_a)], 10, overlap=14)


if __name__ == "__main__":
    unittest.main()
