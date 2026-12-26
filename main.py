# Sliding 15-Puzzle Blitz: Fastest Solver
#
# Exact A* search guided by additive (disjoint) pattern databases.
# Three precomputed 5-5-5 pattern tables (tiles {1..5}, {6..10},
# {11..15}) are stored compressed in t0.txt / t1.txt / t2.txt as
# base64 LZMA streams of delta values: each entry holds
# (PDB_value - manhattan_value) // 2 for one abstract state, indexed
# in base 16 over the five tile positions plus the blank position.
# Groups 0 and 1 store one byte per state; group 2 packs two values
# per byte (low nibble first).  The heuristic is the Manhattan sum
# plus twice the stored deltas, which equals the additive PDB sum,
# so it is admissible and every answer is proven optimal by the
# search itself (A* expands states in nondecreasing f order with a
# consistent heuristic and a closed set).
#
# Usage: python3 -P -s main.py
# Reads the single /input/<id>.in file (or $MAKEFUN_INPUT_DIR) and
# writes the optimal move count per board to /output/<id>.out
# (or $MAKEFUN_OUTPUT_DIR).  Pure Python 3 standard library only.

import os
import base64
import lzma

os.umask(0o022)

_HERE = os.path.dirname(os.path.abspath(__file__))


def _load_table(name):
    with open(os.path.join(_HERE, name), "r", encoding="ascii") as fh:
        text = fh.read()
    blob = base64.b64decode("".join(text.split()))
    return lzma.decompress(blob)


# Pattern tables: B0/B1 hold one delta byte per state, N2 holds two
# delta nibbles per byte (state index even -> low nibble).
B0 = _load_table("t0.txt")
B1 = _load_table("t1.txt")
N2 = _load_table("t2.txt")

# Neighbours of each blank cell.
NBR = (
    (1, 4), (0, 2, 5), (1, 3, 6), (2, 7),
    (0, 5, 8), (1, 4, 6, 9), (2, 5, 7, 10), (3, 6, 11),
    (4, 9, 12), (5, 8, 10, 13), (6, 9, 11, 14), (7, 10, 15),
    (8, 13), (9, 12, 14), (10, 13, 15), (11, 14),
)

GROUPS = ((1, 2, 3, 4, 5), (6, 7, 8, 9, 10), (11, 12, 13, 14, 15))

# Per-tile data, built once at import.
_GOF = [0] * 16      # tile -> group index
_SHF = [0] * 16      # tile -> bit shift of its digit inside the group index
for _gi, _grp in enumerate(GROUPS):
    for _j, _t in enumerate(_grp):
        _GOF[_t] = _gi
        _SHF[_t] = (5 - _j) * 4  # tile digits sit above the blank digit

# Manhattan distance MD[t][pos], flattened as MD[t * 16 + pos].
_MD = []
for _t in range(16):
    _gr, _gc = (_t - 1) // 4, (_t - 1) % 4
    for _p in range(16):
        _MD.append(abs(_p // 4 - _gr) + abs(_p % 4 - _gc))
_MD = tuple(_MD)

# DMD[(tile * 16 + blank) * 16 + nb] = MD[tile][blank] - MD[tile][nb].
_DMD = tuple(
    _MD[_t * 16 + _b] - _MD[_t * 16 + _n]
    for _t in range(16) for _b in range(16) for _n in range(16)
)

# SWAP[(blank * 16 + nb) * 16 + tile] = board bits to xor when the tile
# at nb slides into the blank at blank.
_SWAP = []
for _b in range(16):
    for _n in range(16):
        for _t in range(16):
            _SWAP.append((_t << (4 * _b)) ^ (_t << (4 * _n)))
_SWAP = tuple(_SWAP)

# DD[blank * 16 + nb] = nb - blank (blank-digit delta of a group index).
_DD = tuple(_n - _b for _b in range(16) for _n in range(16))

# DSH[(blank * 16 + nb) * 16 + tile] = (blank - nb) << shift(tile),
# the tile-digit delta of the moved tile's own group index.
_DSH = []
for _b in range(16):
    for _n in range(16):
        for _t in range(16):
            _DSH.append((_b - _n) << _SHF[_t])
_DSH = tuple(_DSH)

_MAXF = 128
_MAXG = 96


def _solve_one(board, blank, i0, i1, i2, m0, m1, m2, buckets, topg):
    """Optimal move count for one board, by exact A* search."""
    # Local bindings: the inner loop runs hundreds of thousands of times.
    B0l = B0
    B1l = B1
    N2l = N2
    NBRl = NBR
    GOFl = _GOF
    DDl = _DD
    DSHl = _DSH
    DMDl = _DMD
    SWAPl = _SWAP
    INF = 1 << 30
    d0 = B0l[i0]
    d1 = B1l[i1]
    d2 = (N2l[i2 >> 1] >> ((i2 & 1) << 2)) & 15
    h0 = m0 + m1 + m2 + 2 * (d0 + d1 + d2)
    if h0 == 0:
        return 0
    closed = {board: 0}
    buckets[h0][0].append((board, blank, i0, i1, i2, m0, m1, m2))
    topg[h0] = 0
    curf = h0
    cget = closed.get
    while True:
        while topg[curf] < 0:
            curf += 1
        g = topg[curf]
        stack = buckets[curf][g]
        b, bl, a0, a1, a2, q0, q1, q2 = stack.pop()
        if not stack:
            tg = g - 1
            while tg >= 0 and not buckets[curf][tg]:
                tg -= 1
            topg[curf] = tg
        if cget(b, INF) != g:
            continue
        v0 = B0l[a0]
        v1 = B1l[a1]
        v2 = (N2l[a2 >> 1] >> ((a2 & 1) << 2)) & 15
        h = q0 + q1 + q2 + 2 * (v0 + v1 + v2)
        if h == 0:
            return g
        g1 = g + 1
        for nb in NBRl[bl]:
            tile = (b >> (4 * nb)) & 15
            nb_board = b ^ SWAPl[(bl * 16 + nb) * 16 + tile]
            if cget(nb_board, INF) <= g1:
                continue
            gi = GOFl[tile]
            dd = DDl[bl * 16 + nb]
            ni0 = a0 + dd
            ni1 = a1 + dd
            ni2 = a2 + dd
            dm = DMDl[(tile * 16 + bl) * 16 + nb]
            if gi == 0:
                ni0 += DSHl[(bl * 16 + nb) * 16 + tile]
                nv = B0l[ni0]
                nh = h - (q0 + 2 * v0) + (q0 + dm + 2 * nv)
                nq0, nq1, nq2 = q0 + dm, q1, q2
            elif gi == 1:
                ni1 += DSHl[(bl * 16 + nb) * 16 + tile]
                nv = B1l[ni1]
                nh = h - (q1 + 2 * v1) + (q1 + dm + 2 * nv)
                nq0, nq1, nq2 = q0, q1 + dm, q2
            else:
                ni2 += DSHl[(bl * 16 + nb) * 16 + tile]
                nv = (N2l[ni2 >> 1] >> ((ni2 & 1) << 2)) & 15
                nh = h - (q2 + 2 * v2) + (q2 + dm + 2 * nv)
                nq0, nq1, nq2 = q0, q1, q2 + dm
            nf = g1 + nh
            closed[nb_board] = g1
            # Bounds guard: f/g stay well inside the preallocated
            # buckets for boards needing <=60 moves, but grow the
            # table instead of crashing if an unexpected board appears.
            if nf >= len(buckets):
                need = nf - len(buckets) + 1
                buckets.extend([[] for _ in range(len(buckets[0]))]
                               for _ in range(need))
                topg.extend([-1] * need)
            if g1 >= len(buckets[nf]):
                extra = g1 - len(buckets[nf]) + 1
                for row in buckets:
                    row.extend([] for _ in range(extra))
            buckets[nf][g1].append((nb_board, nb, ni0, ni1, ni2, nq0, nq1, nq2))
            if g1 > topg[nf]:
                topg[nf] = g1


def _board_data(cells):
    """Pack one board into (board int, blank, group indexes, group MDs)."""
    board = 0
    blank = -1
    pos = [0] * 16
    for p, v in enumerate(cells):
        board |= v << (4 * p)
        pos[v] = p
        if v == 0:
            blank = p
    idx = []
    mds = []
    for grp in GROUPS:
        x = 0
        md = 0
        for t in grp:
            x = x * 16 + pos[t]
            md += _MD[t * 16 + pos[t]]
        idx.append(x * 16 + blank)
        mds.append(md)
    return board, blank, idx[0], idx[1], idx[2], mds[0], mds[1], mds[2]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if not names:
        return
    in_name = names[0]
    case_id = in_name[:-3]
    with open(os.path.join(in_dir, in_name), "r", encoding="utf-8") as fh:
        nums = [int(x) for x in fh.read().split()]
    # Bucket stacks are reused across boards and cleared fully after
    # each board (cheaper than tracking touched buckets per push).
    buckets = [[[] for _ in range(_MAXG)] for _ in range(_MAXF)]
    topg = [-1] * _MAXF
    out_lines = []
    for k in range(0, len(nums) - 15, 16):
        board, blank, i0, i1, i2, m0, m1, m2 = _board_data(nums[k:k + 16])
        out_lines.append(str(_solve_one(board, blank, i0, i1, i2, m0, m1, m2,
                                        buckets, topg)))
        for row in buckets:
            for stack in row:
                if stack:
                    stack.clear()
        for f in range(len(topg)):
            topg[f] = -1
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, case_id + ".out"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
