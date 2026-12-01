import math
import unittest

from flowpatch import manufactured_case, solve


class PoissonTests(unittest.TestCase):
    def test_manufactured_quadratic_and_fixed_boundary(self):
        rhs, boundary, exact = manufactured_case(9)
        result = solve(rhs, boundary, 1 / 8, tolerance=1e-9)
        self.assertTrue(result["converged"])
        self.assertLessEqual(result["relative_residual"], 1e-9)
        for y, row in enumerate(result["values"]):
            for x, value in enumerate(row):
                self.assertAlmostEqual(value, exact[y][x], delta=1e-8)
                if x in (0, 8) or y in (0, 8):
                    self.assertEqual(value, boundary[y][x])

    def test_rhs_sign_and_spacing(self):
        rhs = [[4.0] * 3 for _ in range(3)]
        boundary = [[0.0] * 3 for _ in range(3)]
        result = solve(rhs, boundary, 0.5, max_iterations=1)
        self.assertTrue(result["converged"])
        self.assertEqual(result["values"][1][1], 0.25)
        self.assertEqual(result["relative_residual"], 0)

    def test_zero_rhs_uses_absolute_residual(self):
        boundary = [[(x + y) / 4 for x in range(5)] for y in range(5)]
        result = solve([[0.0] * 5 for _ in range(5)], boundary, 0.25)
        self.assertTrue(result["converged"])
        for y, row in enumerate(result["values"]):
            for x, value in enumerate(row):
                self.assertAlmostEqual(value, boundary[y][x], delta=1e-8)

    def test_iteration_limit_does_not_claim_success(self):
        rhs, boundary, _ = manufactured_case(9)
        result = solve(rhs, boundary, 0.125, max_iterations=1)
        self.assertFalse(result["converged"])
        self.assertEqual(result["iterations"], 1)
        self.assertGreater(result["relative_residual"], 1e-8)

    def test_zero_iteration_can_report_an_exact_solution(self):
        grid = [[0.0] * 3 for _ in range(3)]
        result = solve(grid, grid, 1, max_iterations=0)
        self.assertTrue(result["converged"])
        self.assertEqual(result["iterations"], 0)

    def test_residual_matches_independent_stencil_calculation(self):
        rhs, boundary, _ = manufactured_case(5)
        result = solve(rhs, boundary, 0.25, max_iterations=3)
        u = result["values"]
        squares = []
        for y in range(1, 4):
            for x in range(1, 4):
                minus_laplacian = (4 * u[y][x] - u[y-1][x] - u[y+1][x]
                                   - u[y][x-1] - u[y][x+1]) * 16
                squares.append((4 - minus_laplacian) ** 2)
        self.assertAlmostEqual(result["relative_residual"], math.sqrt(sum(squares)) / 12)

    def test_invalid_numbers_shapes_and_limits(self):
        valid = [[0.0] * 3 for _ in range(3)]
        for bad in ([], [[0, 0], [0, 0]], [[0, 0, 0], [0, 0], [0, 0, 0]],
                    [[0, math.nan, 0]] * 3, [[0, True, 0]] * 3):
            with self.subTest(grid=bad), self.assertRaises(ValueError):
                solve(bad, valid, 1)
        for spacing in (0, -1, math.inf, 1e-300):
            with self.subTest(spacing=spacing), self.assertRaises(ValueError):
                solve(valid, valid, spacing)
        for maximum in (-1, True, 1.5):
            with self.subTest(maximum=maximum), self.assertRaises(ValueError):
                solve(valid, valid, 1, max_iterations=maximum)
        with self.assertRaises(ValueError):
            solve(valid, valid, 1, tolerance=math.nan)


if __name__ == "__main__":
    unittest.main()
