"""Independent formula checks for the contour shift-ratio implementation.

These checks detect normalization and gamma-cancellation errors. They are
not substitutes for the mathematical identity or the interval contour
certificates. All checks use complex Arb balls, including a rectangle
whose shifted argument contains the removable point s=1.
"""

import json
from pathlib import Path

from multiquadratic_contour import MultiQuadratic
from flint import arb, acb, ctx
from weng_certify import Xi


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    ctx.prec = 256
    fields = [(), (-3,), (-4,), (5,), (-4, -3, 12), (-8, -4, 8),
              (5, 8, 40), (-4, -3, 5, 12, -15, -20, 60)]
    arguments = [
        (acb("2.5", "0.3"), 1),
        (acb("4", "1.25"), 2),
        (acb(2), 1),
        (acb("1.5"), 1),
        (acb(arb(2, arb(1)/1024), arb(0, arb(1)/1024)), 1),
    ]
    records = []
    for ds in fields:
        field = MultiQuadratic(ds)
        for x, k in arguments:
            calculated = field.shift_ratio(x, k)
            direct = Xi(x-k) / Xi(x)
            for ql in field.factors:
                direct *= ql.completed_ratio(x-k, x)
            assert calculated.is_finite() and direct.is_finite()
            assert (calculated-direct).contains(0), (ds, x, k, calculated, direct)
        records.append({"quadratic_discriminants": list(ds), "degree": field.degree,
                        "signature": [field.r1, field.r2], "arguments_checked": len(arguments)})
    report = {"precision_bits": ctx.prec, "checks": sum(r["arguments_checked"] for r in records),
              "description": "Rising-factorial signature formula versus independent completed quadratic products",
              "records": records}
    Path(__file__).with_name("evaluator_checks.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
