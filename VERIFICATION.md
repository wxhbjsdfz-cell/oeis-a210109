# Verification notes

All computations use exact integer arithmetic. The table records length, count and the size of the final reachable reduced diagram without the two terminals. A node count is a diagnostic, not a proof of identity of Boolean functions.

## The three comparison routines

For adjacent binary blocks X and Y of lengths a and b, interpret their digits as integers x and y including all leading zeros in the lengths. The paper proves that XY < YX if and only if

$$x(2^b-1)<y(2^a-1).$$

* Default mode computes the first allowed y by a wide integer product and division.
* The `--lex` routine compares XY to YX as bit strings. Start with false for a complete tie. Reading positions from right to left, replace the state t at each pair of bits u and v by $(u<v)\lor((u\le v)\land t)$. The diagram visits cuts in the reverse of the default order.
* The `--repeat` routine obtains the threshold by shifting repeated copies of X. Let P be the integer formed by the first b digits of the repetition and let R be x rotated left by b positions within a bits. Then

$$2^b x = P(2^a-1)+R.$$

This follows by summing the geometric series for the periodic digits, including the all-ones expansion. The difference R minus x is strictly between the negative and positive values of $2^a-1$, since the two extreme words rotate to themselves. Subtracting x, dividing by $2^a-1$ and taking the floor gives the first acceptable y as $P+[R\ge x]$. This mode also orders equal-cost cuts differently. The repeated block fits into the machine word since the copies span at most $a+b-1$ bits.

## Counting and validation

The Boolean engine is shared. Equal subdiagrams are merged using a hash table that tests the full key, so a hash collision cannot merge distinct nodes. The operation cache similarly compares both input IDs and separates AND and OR. On compaction it is invalidated. Child IDs are smaller than parent IDs by construction and compaction preserves this invariant.

The current executable checks top-down and bottom-up counts. Section 3 gives the bottom-up formula. For the top-down check, start the root with $2^i$ arrivals if its bit index is i. Pass the arrivals down each outgoing edge from level i to level j with multiplicity $2^{j-i-1}$. The two terminals at level n must receive a total of $2^n$ assignments. True-terminal arrivals must agree with the bottom-up count.

During preparation on 14 December 2026, the default builder reproduced the 36 entries in the linked OEIS snapshot and computed lengths 37, 38 and 39. The additional comparisons below agreed in both columns. These cross-checks do not constitute independent implementations of the entire diagram engine.

| n | Other builder | Count | Nodes |
|---:|---|---:|---:|
| 37 | lexicographic bit comparisons | 124920847797 | 2221961 |
| 38 | periodic digits | 250520280898 | 3307834 |
| 39 | periodic digits | 502325424247 | 4803772 |

The small tests check all three builders and also use a separate Python implementation of the interval recurrence and a literal five-permutation oracle. The latter enumerates every word and every split in its test ranges, so it also checks the strict comparison lemma in cases where multiple splits succeed.

```sh
python3 tests/check.py ./divided --through 26 --lex-through 23 --repeat-through 26
```

The code accepts any positive length up to 63 as a representational limit. The test suite does not claim to evaluate all these lengths.
