"""Jacobi iteration for minus Laplacian u equals rhs on a square grid."""

import math


def _finite(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("values must be finite numbers")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError("values must be finite numbers") from exc
    if not math.isfinite(value):
        raise ValueError("values must be finite numbers")
    return value


def _grid(values):
    if not isinstance(values, (list, tuple)) or not 3 <= len(values) <= 65:
        raise ValueError("grid size must be from 3 to 65")
    n = len(values)
    if any(not isinstance(row, (list, tuple)) or len(row) != n for row in values):
        raise ValueError("grid must be square")
    return [[_finite(value) for value in row] for row in values]


def solve(rhs, boundary, spacing, tolerance=1e-8, max_iterations=10000):
    """Solve with fixed boundary values and an initially zero interior.

    Report the interior residual L2 norm divided by the interior rhs L2 norm.
    If rhs is zero, report the absolute residual L2 norm instead.
    """
    rhs, boundary = _grid(rhs), _grid(boundary)
    n = len(rhs)
    if len(boundary) != n:
        raise ValueError("rhs and boundary sizes must match")
    spacing, tolerance = _finite(spacing), _finite(tolerance)
    h2 = spacing * spacing
    if spacing <= 0 or not math.isfinite(h2) or h2 == 0 or tolerance <= 0:
        raise ValueError("spacing and tolerance must be positive and usable")
    if type(max_iterations) is not int or max_iterations < 0:
        raise ValueError("max_iterations must be a nonnegative integer")
    values = [[boundary[y][x] if x in (0, n - 1) or y in (0, n - 1) else 0.0
               for x in range(n)] for y in range(n)]
    rhs_norm = math.hypot(*(rhs[y][x] for y in range(1, n - 1) for x in range(1, n - 1)))
    if not math.isfinite(rhs_norm):
        raise ValueError("rhs norm exceeds the supported numeric range")
    divisor = rhs_norm or 1.0

    for iteration in range(max_iterations + 1):
        residual = math.hypot(*(
            rhs[y][x] + (values[y - 1][x] + values[y + 1][x]
                        + values[y][x - 1] + values[y][x + 1] - 4 * values[y][x]) / h2
            for y in range(1, n - 1) for x in range(1, n - 1)
        )) / divisor
        if not math.isfinite(residual):
            raise ValueError("residual exceeds the supported numeric range")
        if residual <= tolerance or iteration == max_iterations:
            return {"values": values, "iterations": iteration,
                    "relative_residual": residual, "converged": residual <= tolerance}
        next_values = [row[:] for row in values]
        for y in range(1, n - 1):
            for x in range(1, n - 1):
                value = (values[y - 1][x] + values[y + 1][x]
                         + values[y][x - 1] + values[y][x + 1] + h2 * rhs[y][x]) / 4
                if not math.isfinite(value):
                    raise ValueError("iteration exceeds the supported numeric range")
                next_values[y][x] = value
        values = next_values


def manufactured_case(size=9):
    """Return rhs, boundary and exact u = x(1-x) + y(1-y) on the unit square."""
    if type(size) is not int or not 3 <= size <= 65:
        raise ValueError("grid size must be an integer from 3 to 65")
    axis = [i / (size - 1) for i in range(size)]
    exact = [[x * (1 - x) + y * (1 - y) for x in axis] for y in axis]
    rhs = [[4.0] * size for _ in range(size)]
    return rhs, [row[:] for row in exact], exact
