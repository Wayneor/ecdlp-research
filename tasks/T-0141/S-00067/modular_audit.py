"""Independent histogram oracle based on the union of residue classes in a rectangle."""
from collections import Counter
from math import isqrt, sqrt
import sys


def residue_count(n, m, rows, columns):
    q, d = divmod(n, m)
    duplicates_same_row = max(0, rows-q) * max(0, columns-d)
    duplicates_next_row = max(0, rows-q-1) * max(0, columns+d-m)
    return rows*columns - duplicates_same_row - duplicates_next_row


def distribution(n, column_first=True):
    m = 1+isqrt(n-1)
    rows = columns = count = 1
    counts = Counter({0: 1})
    for step in range(1, 2*m-1):
        if bool(step % 2) == column_first:
            columns += 1
        else:
            rows += 1
        covered = residue_count(n, m, rows, columns)
        if covered > count:
            counts[step] = covered-count
        count = covered
    assert sum(counts.values()) == n
    return counts


def test():
    for n in range(2, 170):
        m = 1 + isqrt(n-1)
        for rows in range(1, m+1):
            for cols in range(1, m+1):
                occupied = {(m*i+j) % n for i in range(rows) for j in range(cols)}
                assert len(occupied) == residue_count(n, m, rows, cols)
        for order in [False, True]:
            dist = distribution(n, order)
            assert 0 < max(dist) <= 2*m-2
    print('Independent double-count formula verified for every rectangular prefix for n=2..169.')


if __name__ == '__main__':
    test()
    for arg in sys.argv[1:]:
        n = int(arg)
        for column_first in [True, False]:
            dist = distribution(n, column_first)
            total = sum(rank*freq for rank, freq in dist.items())
            print(n, 'columns_first', column_first, 'cost_sum', total,
                  'mean/sqrt(n)', round(total/n/sqrt(n),9), 'max', max(dist))
