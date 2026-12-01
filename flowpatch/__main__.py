import argparse
import json

from .poisson import manufactured_case, solve


def main():
    parser = argparse.ArgumentParser(description="Run a manufactured Poisson problem")
    parser.add_argument("--size", type=int, default=9)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--max-iterations", type=int, default=10000)
    args = parser.parse_args()
    try:
        rhs, boundary, exact = manufactured_case(args.size)
        report = solve(rhs, boundary, 1 / (args.size - 1), args.tolerance, args.max_iterations)
    except ValueError as exc:
        parser.error(str(exc))
    report["max_error"] = max(abs(actual - expected)
                              for row, target in zip(report["values"], exact)
                              for actual, expected in zip(row, target))
    report["size"] = args.size
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["converged"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
