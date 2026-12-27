"""Optimal 15-puzzle solver: A* with additive pattern databases + walking distance.

Reads one input file holding 1..14 boards (4 lines of 4 ints each, 0 = blank)
and writes one line per board: the fewest moves that solve it.

Heuristic (admissible, so A* proves optimality):
  h = max(h_pdb, h_free, h_wd)
  - h_pdb: sum over three disjoint groups of five tiles of a pattern-database
    value. Each table gives, for the positions of the blank and the group's
    tiles, the fewest moves of that group's tiles needed to bring them home
    (blank moves through other tiles cost 0). Groups are disjoint, so the
    sum never exceeds the true number of moves.
  - h_free: same idea for a second partition, with tables that ignore the
    blank (a group tile may slide to any adjacent cell not held by a group
    tile). Weaker per group, but a different partition, so the max helps.
  - h_wd: walking distance. Row part counts vertical moves needed given,
    for each row, how many tiles in it belong to each goal row (and the
    blank's row); column part likewise. Their sum bounds total moves.
Tables are precomputed offline and stored in tables.txt as base64 text of
lzma-compressed nibble-packed delta tables: each entry stores
(value - group Manhattan distance) / 2, which is a small non-negative
integer because value and Manhattan distance have the same parity.
"""

import base64
import heapq
import lzma
import os
import struct
import sys

# Partition for the blank-included pattern databases.
GROUPS = ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15))
# Partition for the blank-free pattern databases.
FGROUPS = ((1, 2, 5, 6, 3), (4, 7, 8, 12, 11), (9, 10, 13, 14, 15))

GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))
BLANK_MULT = 1 + (1 << 24) + (1 << 48)

# TILE_SHIFT[t]: bit shift of tile t's position nibble inside the packed
# blank-included codes (three 24-bit codes: blank nibble + five tile nibbles).
TILE_SHIFT = [0] * 16
for _gi, _g in enumerate(GROUPS):
    for _slot, _t in enumerate(_g):
        TILE_SHIFT[_t] = 24 * _gi + 4 * (_slot + 1)
# FTILE_G[t] / FTILE_SHIFT[t]: group and nibble shift in packed free codes
# (three 20-bit codes: five tile nibbles).
FTILE_G = [0] * 16
FTILE_SHIFT = [0] * 16
for _gi, _g in enumerate(FGROUPS):
    for _slot, _t in enumerate(_g):
        FTILE_G[_t] = _gi
        FTILE_SHIFT[_t] = 20 * _gi + 4 * _slot

# MOVES[blank]: (new_blank, 4*new_blank, is_vertical, other_line)
MOVES = []
for _blank in range(16):
    _r, _c = _blank // 4, _blank % 4
    _ms = []
    if _r > 0:
        _ms.append((_blank - 4, 4 * (_blank - 4), 1, _r - 1))
    if _r < 3:
        _ms.append((_blank + 4, 4 * (_blank + 4), 1, _r + 1))
    if _c > 0:
        _ms.append((_blank - 1, 4 * (_blank - 1), 0, _c - 1))
    if _c < 3:
        _ms.append((_blank + 1, 4 * (_blank + 1), 0, _c + 1))
    MOVES.append(tuple(_ms))
BR = [i // 4 for i in range(16)]
BC = [i % 4 for i in range(16)]

MD = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    for _p in range(16):
        MD[_t][_p] = abs(_p // 4 - (_t - 1) // 4) + abs(_p % 4 - (_t - 1) % 4)
GOAL_ROW = [0] + [(t - 1) // 4 for t in range(1, 16)]
GOAL_COL = [0] + [(t - 1) % 4 for t in range(1, 16)]
# LINE_BIT[line][k]: bit of the 3-bit count field for (line, goal-line k)
# in a walking-distance code.
LINE_BIT = [[1 << (3 * (line * 4 + k)) for k in range(4)] for line in range(4)]

_LOW = bytes(b & 15 for b in range(256))
_HIGH = bytes(b >> 4 for b in range(256))


def _expand_nibbles(nib):
    """Expand nibble-packed delta bytes to one byte per entry."""
    out = bytearray(2 * len(nib))
    out[0::2] = nib.translate(_LOW)
    out[1::2] = nib.translate(_HIGH)
    return out


def load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables.txt")
    with open(path, "rb") as fh:
        blobs = fh.read().split()
    tables = []
    for blob in blobs[:6]:
        tables.append(_expand_nibbles(lzma.decompress(base64.b64decode(blob))))
    wd = {}
    raw = lzma.decompress(base64.b64decode(blobs[6]))
    for (x,) in struct.iter_unpack("<Q", raw):
        wd[x & ((1 << 50) - 1)] = x >> 50
    return tables[0], tables[1], tables[2], tables[3], tables[4], tables[5], wd


T0, T1, T2, F0, F1, F2, WD = load_tables()
FTABLES = (F0, F1, F2)


def solve(board):
    """Fewest moves to solve one board (list of 16 ints, 0 = blank)."""
    state = 0
    pos = [0] * 16
    for i, t in enumerate(board):
        state |= t << (4 * i)
        pos[t] = i
    blank = pos[0]
    manh = 0
    for t in range(1, 16):
        manh += MD[t][pos[t]]

    packed = 0
    dsum = 0
    for gi, g in enumerate(GROUPS):
        code = blank
        for slot, t in enumerate(g):
            code |= pos[t] << (4 * (slot + 1))
        packed |= code << (24 * gi)
        dsum += (T0, T1, T2)[gi][code]
    h = manh + 2 * dsum

    fpacked = 0
    fdsum = 0
    for gi, g in enumerate(FGROUPS):
        code = 0
        for slot, t in enumerate(g):
            code |= pos[t] << (4 * slot)
        fpacked |= code << (20 * gi)
        fdsum += FTABLES[gi][code]
    fh = manh + 2 * fdsum
    if fh > h:
        h = fh

    # Walking-distance codes: 3-bit counts per (line, goal line), blank line
    # in bits 48..49.
    rc = [0] * 16
    cc = [0] * 16
    for i, t in enumerate(board):
        if t:
            rc[(i // 4) * 4 + (t - 1) // 4] += 1
            cc[(i % 4) * 4 + (t - 1) % 4] += 1
    rcode = (blank // 4) << 48
    ccode = (blank % 4) << 48
    for i, c in enumerate(rc):
        rcode |= c << (3 * i)
    for i, c in enumerate(cc):
        ccode |= c << (3 * i)
    wdr = WD[rcode]
    wdc = WD[ccode]
    if wdr + wdc > h:
        h = wdr + wdc

    heap = [(h, 0, state, blank, packed, rcode, ccode, wdr, wdc, manh,
             fpacked, fdsum)]
    best = {state: 0}
    push = heapq.heappush
    pop = heapq.heappop
    best_get = best.get
    moves = MOVES
    tsh = TILE_SHIFT
    md = MD
    grow = GOAL_ROW
    gcol = GOAL_COL
    lbit = LINE_BIT
    brs = BR
    bcs = BC
    goal = GOAL
    bmult = BLANK_MULT
    ft = FTABLES
    ftg = FTILE_G
    ftsh = FTILE_SHIFT
    wd_table = WD
    t0, t1, t2 = T0, T1, T2

    while heap:
        _f, negg, state, blank, packed, rcode, ccode, wdr, wdc, manh, \
            fpacked, fdsum = pop(heap)
        g = -negg
        if best_get(state, -1) != g:
            continue
        if state == goal:
            return g
        # Components marked -1 were not looked up when this node was
        # generated because an upper bound (parent value + 1) already
        # showed they could not raise h; compute them now that the node
        # is actually being expanded.
        if wdr < 0:
            wdr = wd_table[rcode]
        if wdc < 0:
            wdc = wd_table[ccode]
        if fdsum < 0:
            fdsum = (ft[0][fpacked & 0xFFFFF]
                     + ft[1][(fpacked >> 20) & 0xFFFFF]
                     + ft[2][(fpacked >> 40) & 0xFFFFF])
        fh = manh + 2 * fdsum
        wd = wdr + wdc
        ng = g + 1
        br = brs[blank]
        bc = bcs[blank]
        blank_shift = 4 * blank
        for nb, nb_shift, is_vert, other in moves[blank]:
            tile = (state >> nb_shift) & 15
            ns = state - (tile << nb_shift) + (tile << blank_shift)
            if best_get(ns, 999) <= ng:
                continue
            npacked = packed + (nb - blank) * bmult + ((blank - nb) << tsh[tile])
            mdt = md[tile]
            nmanh = manh + mdt[blank] - mdt[nb]
            nh = nmanh + 2 * (t0[npacked & 0xFFFFFF]
                              + t1[(npacked >> 24) & 0xFFFFFF]
                              + t2[(npacked >> 48) & 0xFFFFFF])
            nfpacked = fpacked + ((blank - nb) << ftsh[tile])
            if fh + 1 <= nh:
                # Free-partition h of the child is at most fh + 1, so it
                # cannot beat nh; defer its table lookup (see above).
                nfdsum = -1
            else:
                gi = ftg[tile]
                shift = 20 * gi
                old_code = (fpacked >> shift) & 0xFFFFF
                nfdsum = (fdsum - ft[gi][old_code]
                          + ft[gi][(nfpacked >> shift) & 0xFFFFF])
                nfh = nmanh + 2 * nfdsum
                if nfh > nh:
                    nh = nfh
            if is_vert:
                k = grow[tile]
                nrcode = rcode + ((other - br) << 48) + lbit[br][k] - lbit[other][k]
                nccode = ccode
                nwdc = wdc
                if wd + 1 <= nh:
                    nwdr = -1
                else:
                    nwdr = wd_table[nrcode]
                    if nwdr + nwdc > nh:
                        nh = nwdr + nwdc
            else:
                k = gcol[tile]
                nccode = ccode + ((other - bc) << 48) + lbit[bc][k] - lbit[other][k]
                nrcode = rcode
                nwdr = wdr
                if wd + 1 <= nh:
                    nwdc = -1
                else:
                    nwdc = wd_table[nccode]
                    if nwdr + nwdc > nh:
                        nh = nwdr + nwdc
            best[ns] = ng
            push(heap, (ng + nh, -ng, ns, nb, npacked, nrcode, nccode,
                        nwdr, nwdc, nmanh, nfpacked, nfdsum))
    return -1  # unreachable for solvable boards


def main():
    if len(sys.argv) >= 3:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        name = names[0]
        in_path = os.path.join("/input", name)
        os.makedirs("/output", exist_ok=True)
        out_path = os.path.join("/output", name[:-3] + ".out")
    with open(in_path, "r", encoding="utf-8") as fh:
        nums = [int(x) for x in fh.read().split()]
    answers = []
    for i in range(0, len(nums), 16):
        answers.append(str(solve(nums[i:i + 16])))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
