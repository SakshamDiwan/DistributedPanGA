"""Occurrence-level adaptive-prefix join. Research only; Python standard library.

Scope: the NEW_GIX self merge, K=40, sampled oriented occurrences as input.
No extraction, chaining, alignment, MPI, canonicalization, or deduplication.
"""
from dataclasses import dataclass
from collections import Counter


@dataclass(frozen=True)
class Occurrence:
    word: str
    position: int
    contig: int
    strand: int = 0
    mask: int = 0

    def __post_init__(self):
        if len(self.word) != 40 or set(self.word) - set('ACGT'):
            raise ValueError('expected a 40-base ACGT word')
        if not 0 <= self.position < 2**32 or not 0 <= self.contig < 2**15:
            raise ValueError('prototype wire layout: four position and two contig bytes')
        if self.strand not in (0, 1) or not 0 <= self.mask <= 255:
            raise ValueError('invalid strand or mask')


def lcp(a, b):
    return next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), 40)


def factors(occurrences, cutoff=10, soft_mask=False):
    """Return weighted sparse L, binary sparse R, and (length,prefix) columns.

    Rows retain input occurrence identity even for duplicate words/payloads.
    L[i,a] = selected length; R[j,a] = 1 for every eligible prefix member.
    Frequencies are measured BEFORE mask filtering and include the anchor.
    Implementation favors clarity over scalability: constructing R scans input.
    """
    if cutoff < 0:
        raise ValueError('cutoff must be nonnegative')
    order = sorted(range(len(occurrences)), key=lambda i: occurrences[i].word)
    selected = {}
    for k, i in enumerate(order):
        d = max(lcp(occurrences[i].word, occurrences[order[t]].word)
                for t in (k-1, k+1) if 0 <= t < len(order)) if len(order) > 1 else 0
        if d >= 12:
            selected[i] = (d, occurrences[i].word[:d])
    columns = []
    L, R = {}, {}
    for label in sorted(set(selected.values())):
        d, prefix = label
        members = [j for j, o in enumerate(occurrences) if o.word.startswith(prefix)]
        if len(members) >= cutoff:
            continue
        a = len(columns)
        columns.append(label)
        limit = d if soft_mask else 41
        for j in members:
            if occurrences[j].mask < limit:
                R[j, a] = 1
                if selected.get(j) == label:
                    L[j, a] = d
    return L, R, columns


def multiply(L, R):
    """Small ordinary arithmetic sparse product LR^T, including its diagonal."""
    members = {}
    for (j, a), value in R.items():
        members.setdefault(a, []).append((j, value))
    out = {}
    for (i, a), value in L.items():
        for j, right in members.get(a, ()):
            out[i, j] = out.get((i, j), 0) + value * right
    return out


def blocked_seeds(occurrences, cutoff=10, soft_mask=False, row_block=1):
    """Matrix-free row blocks: never materialize S or the full output multiset.

    Factors and membership lists are still resident. row_block limits active
    anchor rows, not total input memory or a downstream consumer's storage.
    """
    if row_block < 1:
        raise ValueError('row_block must be positive')
    L, R, _ = factors(occurrences, cutoff, soft_mask)
    members = {}
    for j, a in R:
        members.setdefault(a, []).append(j)
    row_label = {i: a for i, a in L}
    for start in range(0, len(occurrences), row_block):
        for i in range(start, min(start + row_block, len(occurrences))):
            if i in row_label:
                a = row_label[i]
                for j in members[a]:
                    if i != j:
                        yield i, j, L[i, a]


def wire_seed(occurrences, i, j, length, task_format=False):
    """Native payloads: A strand cleared, B retained; task format flags C in byte 0."""
    a, b = occurrences[i], occurrences[j]
    kind = 'N' if a.strand == b.strand else 'C'
    payload_a = a.position.to_bytes(4, 'little') + a.contig.to_bytes(2, 'little')
    payload_b = b.position.to_bytes(4, 'little') + (b.contig | b.strand << 15).to_bytes(2, 'little')
    marker = length | (0x80 if task_format and kind == 'C' else 0)
    return kind, (bytes([marker]) + payload_a + payload_b).hex()


def seed_multiset(occurrences, cutoff=10, soft_mask=False, row_block=1, task_format=False):
    return Counter(wire_seed(occurrences, *s, task_format=task_format) for s in
                   blocked_seeds(occurrences, cutoff, soft_mask, row_block))


def exhaustive_seeds(occurrences, cutoff=10, soft_mask=False):
    """Independent slow mathematical reference: all pairwise string comparisons.

    This is NOT an independent FastGA oracle. Native C comparison is separate.
    """
    out = Counter()
    for i, a in enumerate(occurrences):
        lengths = {j: lcp(a.word, b.word) for j, b in enumerate(occurrences) if i != j}
        d = max(lengths.values(), default=0)
        if d < 12:
            continue
        partners = [j for j, length in lengths.items() if length == d]
        if len(partners) + 1 >= cutoff:
            continue
        limit = d if soft_mask else 41
        if a.mask >= limit:
            continue
        for j in partners:
            if occurrences[j].mask < limit:
                out[wire_seed(occurrences, i, j, d)] += 1
    return out


def worked_example():
    return [Occurrence('A'*12 + 'AC' + 'A'*26, 100, 0),
            Occurrence('A'*12 + 'AG' + 'A'*26, 200, 1, 1),
            Occurrence('A'*12 + 'T' + 'A'*27, 300, 2)]


if __name__ == '__main__':
    o = worked_example()
    L, R, labels = factors(o, 4)
    print('columns:', labels)
    print('L:', L, 'R:', R)
    print('LR^T:', multiply(L, R))
    print('off-diagonal seeds:', list(blocked_seeds(o, 4)))
