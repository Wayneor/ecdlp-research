"""Reproduce the distribution of discovery times on a partially filled square grid."""
import argparse
import hashlib
import json
import math
import random
import statistics
from pathlib import Path


N_SAMPLE = 2000
BITS = (20, 24, 28, 32)
PACES = {"balanced": (1, 1), "columns_first_2_1": (2, 1), "columns_first_1_2": (1, 2)}


def prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, math.isqrt(n) + 1, 2))


def curve_parameters(bits):
    # y^2 = x^3 + x has order q+1 for q = 3 mod 4.
    for n in range(2**bits - 1, 2**(bits - 1), -2):
        if prime(n) and prime(4 * n - 1):
            return n, 4 * n - 1
    raise ArithmeticError("prime pair unavailable")


def shape(n):
    width = math.isqrt(n - 1) + 1
    height = (n + width - 1) // width
    return width, height


def grid_histogram(n, pace):
    """CDF increments by counting the number of real cells in each rectangle."""
    width, height = shape(n)
    last_width = n - (height - 1) * width
    columns = rows = count = 1
    histogram = [1]
    while columns < width or rows < height:
        for axis, advances in enumerate(pace):
            for _ in range(advances):
                if axis == 0 and columns < width:
                    columns += 1
                elif axis == 1 and rows < height:
                    rows += 1
                else:
                    break
                visible = columns * rows
                if rows == height:
                    visible -= max(0, columns - last_width)
                histogram.append(visible - count)
                count = visible
    assert sum(histogram) == n and min(histogram) >= 0
    return histogram


def cell_time(cell, n, pace):
    """Independent per-cell timestamps from each axis' position in the event stream."""
    width, height = shape(n)
    row, col = divmod(cell, width)
    col_rate, row_rate = pace
    col_time = 0 if col == 0 else col + min(height - 1, (col - 1) // col_rate * row_rate)
    row_time = 0 if row == 0 else row + min(width - 1, ((row - 1) // row_rate + 1) * col_rate)
    return max(col_time, row_time)


def sequential_histogram(n):
    width, height = shape(n)
    return [0] * (width - 1) + [width] * (height - 1) + [n - (height - 1) * width]


def histogram_stats(hist):
    n = sum(hist)
    occupied = [t for t, f in enumerate(hist) if f]
    total = sum(t * f for t, f in enumerate(hist))
    square_sum = sum(t * t * f for t, f in enumerate(hist))
    cumulative = 0
    for median, freq in enumerate(hist):
        cumulative += freq
        if 2 * cumulative >= n:
            break
    return {
        "total": total, "square_sum": square_sum, "mean": total / n, "median": median,
        "min": occupied[0], "max": occupied[-1],
        "variance": (n * square_sum - total**2) / n**2
    }


def small_crosscheck():
    cases = 0
    for n in range(2, 151):
        width, height = shape(n)
        for pace in PACES.values():
            hist = grid_histogram(n, pace)
            direct = [0] * len(hist)
            for index in range(n):
                direct[cell_time(index, n, pace)] += 1
                # Extra cells fold modulo n into the first row. Test both representations.
                if index + n < width * height:
                    assert cell_time(index + n, n, pace) >= cell_time(index, n, pace)
            assert hist == direct
            cases += 1
        sequential = sequential_histogram(n)
        assert sum(sequential) == n
        assert sum(t * f for t, f in enumerate(sequential)) == sum(
            width - 1 + k // width for k in range(n)
        )
    return cases


def check_curve_identity():
    fields = [q for q in range(7, 203, 4) if prime(q)]
    for q in fields:
        square_counts = [0] * q
        for y in range(q):
            square_counts[y*y % q] += 1
        assert 1 + sum(square_counts[(x**3+x) % q] for x in range(q)) == q+1
    return len(fields)


def format_row(n, values, hist, setup, fixed_storage):
    ex = histogram_stats(hist)
    count = len(values)
    scale = math.sqrt(n)
    mean = statistics.mean(values)
    sd = statistics.stdev(values)
    normal_half = 1.959963984540054 * sd / math.sqrt(count)
    # Hoeffding, two-sided. The distribution is sampled with replacement.
    rigorous_half = (ex["max"] - ex["min"]) * math.sqrt(math.log(40) / (2 * count))
    canonical = lambda a: round(a, 10)
    def ci(half):
        return [canonical((mean + setup - half) / scale), canonical((mean + setup + half) / scale)]
    return {
        "setup_charged": setup, "exact_online_total": ex["total"],
        "exact_online_square_sum": ex["square_sum"],
        "exact_mean_norm": canonical((ex["mean"] + setup) / scale),
        "exact_median_norm": canonical((ex["median"] + setup) / scale),
        "exact_max_norm": canonical((ex["max"] + setup) / scale),
        "exact_max_additions": ex["max"] + setup,
        "exact_peak_table_entries": fixed_storage or ex["max"] + 2,
        "sample_mean_norm": canonical((mean + setup) / scale),
        "sample_median_norm": canonical((statistics.median(values) + setup) / scale),
        "sample_max_norm": canonical((max(values) + setup) / scale),
        "sample_max_additions": max(values) + setup,
        "sample_peak_table_entries": fixed_storage or max(values) + 2,
        "sample_mean_table_entries": canonical(fixed_storage or mean + 2),
        "mean_table_entries_ci95_normal": ([fixed_storage, fixed_storage] if fixed_storage else
                                           [canonical(mean + 2 - normal_half), canonical(mean + 2 + normal_half)]),
        "mean_norm_ci95_normal": ci(normal_half),
        "mean_norm_ci95_hoeffding": ci(rigorous_half)
    }


def run():
    cases = small_crosscheck()
    curve_checks = check_curve_identity()
    tables = []
    for bits in BITS:
        n, q = curve_parameters(bits)
        width, height = shape(n)
        assert width == height and width == 2**(bits // 2)
        seed = int.from_bytes(hashlib.sha256(f"T-0141/grid/1/{bits}".encode()).digest(), "big")
        rng = random.Random(seed)
        inputs = [rng.randrange(n) for _ in range(N_SAMPLE)]
        digest = hashlib.sha256(b"".join(k.to_bytes(4, "big") for k in inputs)).hexdigest()
        sequential = [width - 1 + k // width for k in inputs]
        rows = {"sequential": format_row(n, sequential, sequential_histogram(n), 1, width)}
        for label, pace in PACES.items():
            hist = grid_histogram(n, pace)
            values = [cell_time(k, n, pace) for k in inputs]
            row = format_row(n, values, hist, bits // 2, None)
            if label == "balanced":
                # Full square exact mean is (8m^2 - 9m + 1)/(6m).
                full_six_sum = width * (8 * width**2 - 9 * width + 1)
                missing = width**2 - n
                assert 6 * row["exact_online_total"] == full_six_sum - 6 * missing * (2 * width - 2)
            rows[label] = row
        tables.append({"bits": bits, "n": n, "q": q, "width": width, "sample_sha256": digest, "methods": rows})
    return {"size_per_curve": N_SAMPLE, "small_grid_checks": cases,
            "small_curve_checks": curve_checks, "curves": tables}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-tables", action="store_true")
    args = parser.parse_args()
    result = run()
    path = Path(__file__).with_name("tables.json")
    if args.write_tables:
        path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        assert result == json.loads(path.read_text(encoding="utf-8"))
    groups = result["curves"]
    point = 4/3
    within = sum(row["methods"]["balanced"]["mean_norm_ci95_normal"][0] <= point <=
                 row["methods"]["balanced"]["mean_norm_ci95_normal"][1] for row in groups)
    rigorous = sum(row["methods"]["balanced"]["mean_norm_ci95_hoeffding"][0] <= point <=
                   row["methods"]["balanced"]["mean_norm_ci95_hoeffding"][1] for row in groups)
    summary = {"ok": True, "uniform_draws": N_SAMPLE * len(groups), "prime_subgroups": len(groups),
               "small_grid_checks": result["small_grid_checks"], "balanced_95_normal_includes_limit": within,
               "small_curve_checks": result["small_curve_checks"],
               "balanced_95_hoeffding_includes_limit": rigorous,
               "largest_exact_mean_normalized": groups[-1]["methods"]["balanced"]["exact_mean_norm"]}
    print(json.dumps(summary, separators=(",", ":")))
