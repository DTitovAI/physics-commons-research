"""Write the ideal 12-mode control using the positive embedding of sqrt(2)."""
from itertools import product
import json

from verify import U


def control():
    rows = []
    for mode in range(12):
        row = []
        for column in U:
            sign = column.get(mode, 0)
            if mode < 6:
                row.append(2 * sign)
            else:
                row.append([[0, sign], []] if sign else 0)
        rows.append(row)
    records = []
    for bits in product(range(2), repeat=3):
        record = {"modes": [6 + 2 * i + bit for i, bit in enumerate(bits)]}
        if sum(bits) % 2 == 0:
            record["unitaries"] = [
                {"matrix": [[1, 0], [0, d]], "denominator": 1} for d in (-1, 1, 1)
            ]
        records.append(record)
    return {"field": {"polynomial": [-2, 0, 1], "interval": [1, 2, 1]},
            "matrix": rows, "denominator": 4, "heralds": records}


if __name__ == "__main__":
    print(json.dumps(control(), indent=2))
