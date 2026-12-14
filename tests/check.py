"""Cross-check using literal block permutations, intervals, and three diagram builders."""

from itertools import permutations, product
from pathlib import Path
import argparse
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from intervals import count


def literal(n, q):
    orders = tuple(permutations(range(3)))[1:]
    hits = 0
    for w in product(range(q), repeat=n):
        ok = False
        for j in range(2, n):
            for i in range(1, j):
                blocks = w[:i], w[i:j], w[j:]
                strict = all(w < blocks[a]+blocks[b]+blocks[c] for a, b, c in orders)
                x, y, z = blocks
                if strict != (x+y < y+x and y+z < z+y):
                    raise AssertionError((w, i, j))
                ok |= strict
        hits += ok
    return hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--through", type=int, default=22)
    parser.add_argument("--lex-through", type=int, default=17)
    parser.add_argument("--repeat-through", type=int, default=22)
    args = parser.parse_args()
    for q, limit in ((2, 12), (3, 8), (4, 6)):
        for n in range(1, limit+1):
            if literal(n, q) != count(n, q):
                raise AssertionError((q, n))
    print("Literal permutations agree with the interval recursion on all three grids.")
    table = (ROOT / "examples" / "counts.txt").read_text().splitlines()
    if not 1 <= args.through <= len(table) or not 0 <= args.lex_through <= len(table) or not 0 <= args.repeat_through <= len(table):
        parser.error("limits must be within the supplied table")
    for i, line in enumerate(table, 1):
        n, a, nodes = map(int, line.split())
        if n != i or (i <= 17 and count(i) != a):
            raise AssertionError((n, a))
        for limit, mode in ((args.through, []), (args.lex_through, ["--lex"]),
                            (args.repeat_through, ["--repeat"])):
            if n <= limit:
                output = subprocess.check_output([args.executable.resolve(), str(n), *mode], text=True)
                if list(map(int, output.split())) != [n, a, nodes]:
                    raise AssertionError((n, mode, output, line))
    print(f"Diagram counts and node totals match through {args.through} (lex through {args.lex_through}, repeat through {args.repeat_through}).")


if __name__ == "__main__":
    main()
