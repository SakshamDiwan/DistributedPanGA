import random
import unittest
from collections import Counter
from prototype import (Occurrence, factors, multiply, blocked_seeds, seed_multiset,
                       exhaustive_seeds, worked_example)


def synthetic_cases():
    """300 reproducible inputs x both mask modes; includes dense duplicate runs."""
    rng = random.Random(20261203)
    for trial in range(300):
        n = rng.randrange(0, 19)
        roots = [''.join(rng.choices('ACGT', k=12)) for _ in range(3)]
        pool = [rng.choice(roots) + ''.join(rng.choices('ACGT', k=28)) for _ in range(5)]
        words = []
        for _ in range(n):
            w = rng.choice(pool)
            if rng.random() < .45:
                cut = rng.randrange(12, 40)
                w = w[:cut] + rng.choice('ACGT') + w[cut+1:]
            words.append(w)
        occ = [Occurrence(w, rng.randrange(2**32), rng.randrange(300),
                          rng.randrange(2), rng.choice([0, 0, 11, 12, 13, 39, 40, 41]))
               for w in words]
        yield occ, rng.choice([0, 1, 2, 3, 4, 5, 10, 100]), trial


class FoundationsTests(unittest.TestCase):
    def test_worked_matrix(self):
        L, R, labels = factors(worked_example(), 4)
        self.assertEqual(labels, [(12, 'A'*12), (13, 'A'*13)])
        self.assertEqual(L, {(2, 0): 12, (0, 1): 13, (1, 1): 13})
        self.assertEqual(multiply(L, R), {(0,0):13,(0,1):13,(1,0):13,(1,1):13,
                                         (2,0):12,(2,1):12,(2,2):12})
        self.assertEqual(set(blocked_seeds(worked_example(), 4)),
                         {(0,1,13),(1,0,13),(2,0,12),(2,1,12)})

    def test_strict_cutoff_includes_self(self):
        self.assertEqual(len(list(blocked_seeds(worked_example(), 3))), 2)
        self.assertEqual(list(blocked_seeds(worked_example(), 2)), [])
        for f in (0, 1):
            self.assertEqual(seed_multiset(worked_example(), f), Counter())

    def test_no_shortest_rare_prefix_rule(self):
        a, b = worked_example()[:2]
        # Their 12-base prefix is already rare at f=3; FastGA still uses 13.
        self.assertEqual(list(blocked_seeds([a, b], 3)), [(0,1,13),(1,0,13)])

    def test_directed_not_symmetric(self):
        seeds = set(blocked_seeds(worked_example(), 4))
        self.assertIn((2,0,12), seeds)
        self.assertNotIn((0,2,12), seeds)

    def test_nested_prefix_naive_overcount(self):
        # All-prefix AA^T counts both 12 and 13 for (0,1); desired count is one.
        o = worked_example()
        counts = sum(o[0].word[:d] == o[1].word[:d] for d in (12,13))
        self.assertEqual(counts, 2)
        self.assertEqual(sum(i == 0 and j == 1 for i,j,d in blocked_seeds(o, 4)), 1)

    def test_masks_after_frequency(self):
        word = 'A'*40
        o = [Occurrence(word, 1, 0), Occurrence(word, 2, 1), Occurrence(word, 3, 2, mask=41)]
        self.assertEqual(seed_multiset(o, 3), Counter())
        self.assertEqual(sum(seed_multiset(o, 4).values()), 2)
        soft = [Occurrence(word, 1, 0, mask=40), Occurrence(word, 2, 1)]
        self.assertEqual(sum(seed_multiset(soft, 3).values()), 2)
        self.assertEqual(seed_multiset(soft, 3, True), Counter())

    def test_identical_words_and_payload_multiplicity(self):
        o = [Occurrence('A'*40, 10, 1)] * 3
        result = seed_multiset(o, 4)
        self.assertEqual(sum(result.values()), 6)
        self.assertEqual(list(result.values()), [6])
        self.assertEqual(list(result.keys())[0][1][:2], '28')

    def test_wire_strands_positions(self):
        result = seed_multiset(worked_example()[:2], 3)
        self.assertEqual(result, Counter({('C','0d640000000000c80000000180'):1,
                                          ('C','0dc80000000100640000000000'):1}))

    def test_task_wire_orientation_flag(self):
        old = seed_multiset(worked_example(), 4)
        new = seed_multiset(worked_example(), 4, task_format=True)
        expected = Counter()
        for (kind, raw), count in old.items():
            data = bytearray.fromhex(raw)
            data[0] |= 0x80 if kind == 'C' else 0
            expected[kind, data.hex()] += count
        self.assertEqual(new, expected)
        self.assertEqual(sum(new.values()), 4)
        for (kind, raw), count in new.items():
            self.assertEqual(bool(bytes.fromhex(raw)[0] & 0x80), kind == 'C')
            self.assertIn(bytes.fromhex(raw)[0] & 0x7f, (12, 13))

    def test_empty_singleton_prefix_boundary(self):
        for o in ([], worked_example()[:1], [Occurrence('A'*40,1,0), Occurrence('T'*40,2,1)]):
            self.assertEqual(seed_multiset(o,100), Counter())

    def test_randomized_and_blocks(self):
        for o,f,trial in synthetic_cases():
            for soft in (False,True):
                with self.subTest(trial=trial,cutoff=f,soft=soft):
                    expected = exhaustive_seeds(o,f,soft)
                    for block in (1,2,7):
                        self.assertEqual(seed_multiset(o,f,soft,block),expected)
                    L,R,_ = factors(o,f,soft)
                    product = multiply(L,R)
                    self.assertEqual({(i,j):d for (i,j),d in product.items() if i!=j},
                                     {(i,j):d for i,j,d in blocked_seeds(o,f,soft)})

    def test_input_validation(self):
        with self.assertRaises(ValueError): Occurrence('A'*39,0,0)
        with self.assertRaises(ValueError): Occurrence('A'*40,-1,0)
        with self.assertRaises(ValueError): list(blocked_seeds([],row_block=0))
        with self.assertRaises(ValueError): factors([],cutoff=-1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
