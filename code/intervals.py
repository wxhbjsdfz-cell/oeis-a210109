"""Prefix-interval recurrence for three divided blocks, any ordered alphabet."""

import argparse


def tail_start(prefix, length, remaining, q):
    """Smallest global index accepted by a second cut after this prefix.

    The right endpoint of the prefix interval is returned for an empty tail.
    """
    base = q ** remaining
    best = base
    for left_len in range(1, length):
        lm = q ** left_len - 1
        rm = q ** (length - left_len) - 1
        left, middle = divmod(prefix, rm + 1)
        if left * rm < middle * lm:
            best = min(best, middle * (base - 1) // rm + 1)
    return prefix * base + best


def count(n, q=2):
    """Count words of length n. Prefixes keep their length even with leading zeros."""
    if n < 1 or q < 2:
        raise ValueError("require n >= 1 and q >= 2")

    def visit(prefix, length, cap):
        size = q ** (n - length)
        if length >= n or cap <= prefix * size:
            return 0
        cap = min(cap, (prefix + 1) * size)
        start = tail_start(prefix, length, n - length, q)
        total = max(cap - start, 0)
        if length + 1 < n:
            new_cap = min(cap, start)
            for digit in range(q):
                total += visit(q * prefix + digit, length + 1, new_cap)
        return total

    return visit(0, 0, q**n)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int)
    parser.add_argument("--alphabet", type=int, default=2)
    args = parser.parse_args()
    print(count(args.length, args.alphabet))
