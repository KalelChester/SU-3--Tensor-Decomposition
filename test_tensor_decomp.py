"""Unit tests for SU(3) tensor product decomposition and Dynkin label parsing.

Irreducible representations (irreps) of SU(3) are specified by their Dynkin
labels (p, q) with non-negative integers p, q >= 0, where the dimension is:
    dim(p, q) = (p + 1) * (q + 1) * (p + q + 2) / 2
"""

import unittest

import tensor_decomp as td


class TensorDecompositionTests(unittest.TestCase):
    """Tests for SU(3) tensor product decomposition and input validation."""

    def test_fundamental_times_fundamental(self):
        """Verify 3 x 3 = 3-bar + 6: (1,0) x (1,0) -> (0,1) + (2,0)."""
        self.assertEqual(
            td.tensor_product_decomposition(((1, 0), (1, 0))),
            {(0, 1): 1, (2, 0): 1},
        )

    def test_fundamental_times_antifundamental(self):
        """Verify 3 x 3-bar = 1 + 8: (1,0) x (0,1) -> (0,0) + (1,1)."""
        self.assertEqual(
            td.tensor_product_decomposition(((1, 0), (0, 1))),
            {(0, 0): 1, (1, 1): 1},
        )

    def test_six_times_antifundamental(self):
        """Verify 6 x 3-bar = 3 + 15: (2,0) x (0,1) -> (1,0) + (2,1)."""
        self.assertEqual(
            td.tensor_product_decomposition(((2, 0), (0, 1))),
            {(1, 0): 1, (2, 1): 1},
        )

    def test_adjoint_times_adjoint_multiplicities(self):
        """Verify 8 x 8 = 1 + 8 + 8 + 10 + 10-bar + 27 (multiplicity > 1)."""
        self.assertEqual(
            td.tensor_product_decomposition(((1, 1), (1, 1))),
            {
                (0, 0): 1,
                (0, 3): 1,
                (1, 1): 2,
                (2, 2): 1,
                (3, 0): 1,
            },
        )

    def test_three_fundamentals(self):
        """Verify 3 x 3 x 3 = 1 + 8 + 8 + 10 for a three-factor product."""
        self.assertEqual(
            td.tensor_product_decomposition(((1, 0), (1, 0), (1, 0))),
            {(0, 0): 1, (1, 1): 2, (3, 0): 1},
        )

    def test_singlet_is_the_tensor_identity(self):
        """Verify the singlet (0,0) acts as the identity element: 1 x 15 = 15."""
        self.assertEqual(
            td.tensor_product_decomposition(((0, 0), (2, 1))),
            {(2, 1): 1},
        )

    def test_larger_irreps(self):
        """Verify 42 x 8 = 24 + 15 + 60 + 42 + 42 + 15 + 90 + 48 (dim 336)."""
        self.assertEqual(
            td.tensor_product_decomposition(((3, 2), (1, 1))),
            {
                (1, 3): 1,
                (2, 1): 1,
                (2, 4): 1,
                (3, 2): 2,
                (4, 0): 1,
                (4, 3): 1,
                (5, 1): 1,
            },
        )
        
    def test_four_fundamentals(self):
        """Verify 3^4 = 15' + 15 + 15 + 15 + 6-bar + 6-bar + 3 + 3 + 3 (dim 81)."""
        self.assertEqual(
            td.tensor_product_decomposition(((1, 0), (1, 0), (1, 0), (1, 0))),
            {(0, 2): 2, (1, 0): 3, (2, 1): 3, (4, 0): 1},
        )

    def test_parse_irreps(self):
        """Verify parsing a formatted tensor product string into Dynkin tuples."""
        self.assertEqual(
            td.parse_irreps("(1,0) * (0,1)"),
            ((1, 0), (0, 1)),
        )

    def test_rejects_invalid_dynkin_labels(self):
        """Verify negative or malformed Dynkin labels raise ValueError."""
        for label in ((-1, 0), (1, -1)):
            with self.subTest(label=label), self.assertRaises(ValueError):
                td.tensor_product_decomposition((label, (0, 0)))

        for text in ("3", "-1,0", "1,2,3"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                td.parse_dynkin_label(text)

    def test_requires_at_least_two_irreps(self):
        """Verify decomposing fewer than two irreps raises ValueError."""
        for irreps in ((), ((1, 0),)):
            with self.subTest(irreps=irreps), self.assertRaises(ValueError):
                td.tensor_product_decomposition(irreps)


if __name__ == "__main__":
    unittest.main()