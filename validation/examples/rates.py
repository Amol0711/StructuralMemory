"""Reconstruct and bound the log rates for constrained switching."""

from decimal import Decimal, ROUND_CEILING, ROUND_HALF_EVEN, localcontext
import json
import finite_history


def log_ratio(value):
    return (Decimal(value.numerator) / value.denominator).ln()


def finite_history_rows():
    model = finite_history
    cross_ratio = model.verify_matrix_facts()
    rule, initial, periods = model.RULES["constrained"]
    with localcontext() as ctx:
        ctx.prec = 72
        crossing = Decimal(cross_ratio.numerator) / cross_ratio.denominator
        diameter = crossing.ln()
        tau = (crossing.sqrt() - 1) / (crossing.sqrt() + 1)
        for length in (1, 2, 4, 6):
            vertices, edges = model.make_graph(length, rule, initial)
            edge_bound = log_ratio(max(e[-1] for e in edges))
            estimates = []
            lower_errors, upper_errors = [], []
            for i, period in enumerate(periods):
                cycle_product = model.period_product(period, length, edges)
                model.certify_extremal_cycle(vertices, edges, len(period), cycle_product, i == 0)
                estimate = log_ratio(cycle_product) / len(period)
                estimates.append(estimate)
                a, b = model.reference_products(period)
                lo, hi = log_ratio(a) / len(period), log_ratio(b) / len(period)
                lower_errors.append(max(lo - estimate, estimate - hi, Decimal(0)))
                upper_errors.append(max(abs(estimate - lo), abs(estimate - hi)))
            projective = diameter * tau ** (length - 1)
            assert max(upper_errors) <= edge_bound <= projective
            q = Decimal("0.000001")
            lo = max(lower_errors).quantize(q, rounding=ROUND_HALF_EVEN)
            hi = max(upper_errors).quantize(q, rounding=ROUND_HALF_EVEN)
            assert lo == hi
            yield (
                length,
                *(x.quantize(q, rounding=ROUND_HALF_EVEN) for x in estimates),
                projective.quantize(q, rounding=ROUND_CEILING),
                edge_bound.quantize(q, rounding=ROUND_CEILING),
                lo,
            )


def results():
    rows = [[str(x) for x in row] for row in finite_history_rows()]
    assert rows == [
        ["1", "-0.038310", "0.014085", "1.791760", "0.097164", "0.011479"],
        ["2", "-0.030362", "0.023283", "0.752905", "0.015315", "0.002282"],
        ["4", "-0.028435", "0.025438", "0.132942", "0.000865", "0.000127"],
        ["6", "-0.028356", "0.025558", "0.023474", "0.000049", "0.000007"],
    ]
    return rows


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                columns=[
                    "L",
                    "minimum",
                    "maximum",
                    "projective_bound",
                    "edge_bound",
                    "largest_error",
                ],
                rows=results(),
            ),
            indent=2,
        )
    )
