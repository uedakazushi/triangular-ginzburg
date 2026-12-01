"""Rational flattening, intertwiner and uncompressed relation matrices."""
from fractions import Fraction
from itertools import product

def rank(rows):
    pivots = {}
    for original in rows:
        items = original.items() if isinstance(original, dict) else enumerate(original)
        row = {i: Fraction(v) for i, v in items if v}
        while row:
            p = min(row)
            if p in pivots:
                c = row[p]
                for i, v in pivots[p].items():
                    row[i] = row.get(i, 0) - c * v
                    if not row[i]:
                        del row[i]
            else:
                c = row[p]
                pivots[p] = {i: v / c for i, v in row.items()}
                break
    return len(pivots)


def flattening(ds, tensor, axis):
    left, right = [i for i in range(3) if i != axis]
    rows = []
    for i, j in product(range(ds[left]), range(ds[right])):
        row = []
        for k in range(ds[axis]):
            ix = [0, 0, 0]
            ix[left], ix[right], ix[axis] = i, j, k
            row.append(tensor.get(tuple(ix), 0))
        rows.append(row)
    return rank(rows)


def endomorphism_matrix(ds, tensor, axis):
    left, right = [i for i in range(3) if i != axis]
    p, q, m = ds[left], ds[right], ds[axis]

    def val(i, j, k):
        ix = [0, 0, 0]
        ix[left], ix[right], ix[axis] = i, j, k
        return tensor.get(tuple(ix), 0)

    rows = []
    for k, i, j in product(range(m), range(p), range(q)):
        row = [0] * (p * p + q * q)
        for ell in range(p):
            row[i * p + ell] += val(ell, j, k)
        for ell in range(q):
            row[p * p + ell * q + j] -= val(i, ell, k)
        rows.append(row)
    r = rank(rows)
    return {"shape": [len(rows), p * p + q * q], "rank": r,
            "endomorphism_dimension": p * p + q * q - r}


def relations(ds, tensor):
    out = []
    for axis in range(3):
        rels = []
        for k in range(ds[(axis + 2) % 3]):
            rels.append({(ix[axis], ix[(axis + 1) % 3]): v
                         for ix, v in tensor.items()
                         if ix[(axis + 2) % 3] == k and v})
        out.append(rels)
    return out


def raw_quotient(ds, tensor, degree, start):
    words = list(product(*(range(ds[(start + j) % 3]) for j in range(degree))))
    word_index = {w: i for i, w in enumerate(words)}
    rels = relations(ds, tensor)
    rows = []
    for pos in range(degree - 1):
        axis = (start + pos) % 3
        for left in product(*(range(ds[(start + j) % 3]) for j in range(pos))):
            for right in product(*(range(ds[(start + j) % 3])
                                   for j in range(pos + 2, degree))):
                for rel in rels[axis]:
                    rows.append({word_index[left + pair + right]: v
                                 for pair, v in rel.items()})
    r = rank(rows)
    return {"start": start, "degree": degree,
            "shape": [len(rows), len(words)], "rank": r,
            "quotient_dimension": len(words) - r}

