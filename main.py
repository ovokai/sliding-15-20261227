#!/usr/bin/env python3
"""Optimal 15-puzzle solver: IDA* guided by additive pattern databases.

Heuristic: max over four 6-6-3 tile partitions (two partition geometries,
each also used under board transposition, which reuses the same tables).
Each 6-tile group table is prebuilt offline (exact additive PDB values,
blank included, cost counted only when a pattern tile slides) and stored
compactly: one base byte per tile configuration (minimum over blank
positions) plus a bitplane marking blank slots whose value is base + 2.
The search is IDA* with move ordering and a per-iteration transposition
table.  Reads boards (16 integers each) from stdin, prints the optimal
number of single-tile slides per board.
"""

import os
import sys
import zlib
from array import array
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))

# Neighbour cells for each of the 16 board cells.
NEIGH = []
for _c in range(16):
    _r, _col = divmod(_c, 4)
    _ns = []
    if _r > 0:
        _ns.append(_c - 4)
    if _r < 3:
        _ns.append(_c + 4)
    if _col > 0:
        _ns.append(_c - 1)
    if _col < 3:
        _ns.append(_c + 1)
    NEIGH.append(tuple(_ns))
NEIGH = tuple(NEIGH)

IDENT = tuple(range(16))
TRANSPOSE = tuple((c % 4) * 4 + c // 4 for c in range(16))

# Two 6-6-3 partitions.  Each group: (tiles in table order, asset name).
# The 3-tile groups live in pdb_small.bin at the given byte offset.
PARTITION_E = [
    ((1, 2, 5, 6, 9, 10), "pdb_e1.bin"),
    ((3, 4, 7, 8, 11, 12), "pdb_e2.bin"),
    ((13, 14, 15), ("pdb_small.bin", 0)),
]
PARTITION_G = [
    ((1, 5, 9, 13, 14, 15), "pdb_g1.bin"),
    ((2, 3, 4, 6, 7, 8), "pdb_g2.bin"),
    ((10, 11, 12), ("pdb_small.bin", 43680)),
]

BASE_LEN = 5765760  # P(16, 6) tile configurations per 6-tile group


def load_asset(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return zlib.decompress(fh.read())


def build_rank_helpers():
    """Tables that turn packed tile positions into a configuration rank.

    rank.bin holds T1 (array('I'), rank contribution of the first four
    packed positions) followed by T2 (bytes, contribution of the last
    two positions given the mask of the first four).  MASK_ID maps a
    4-bit-set mask to its T2 block; T3 ranks a packed 3-tile group.
    """
    raw = load_asset("rank.bin")
    t1 = array("I")
    t1.frombytes(raw[:65536 * 4])
    t2 = raw[65536 * 4:]
    mask_id = [0] * 65536
    for mid, comb in enumerate(combinations(range(16), 4)):
        mask = 0
        for c in comb:
            mask |= 1 << c
        mask_id[mask] = mid
    # Rank prefix multipliers for a 3-tile group (blank term added later).
    t3 = [0] * 4096
    for packed in range(4096):
        p0 = packed & 15
        p1 = (packed >> 4) & 15
        p2 = (packed >> 8) & 15
        used = (1 << p0) | (1 << p1)
        t3[packed] = (
            p0 * 2730
            + (p1 - ((1 << p0) & ((1 << p1) - 1)).bit_count()) * 182
            + (p2 - (used & ((1 << p2) - 1)).bit_count()) * 13
        )
    return t1, t2, mask_id, t3


T1, T2, MASK_ID, T3 = build_rank_helpers()


def transposed_partition(groups):
    """Same partition seen through board transposition.

    Transposition fixes the blank's goal cell, so the transposed
    partition's groups reuse the very same PDB tables: a group whose
    goal cells are S becomes the tiles whose transposed goal cell lies
    in S, ordered to match the table, with positions transposed.
    """
    part = []
    for tiles, asset in groups:
        goalset = [t - 1 for t in tiles]
        new_tiles = tuple(
            sorted(
                (t for t in range(1, 16) if TRANSPOSE[t - 1] in goalset),
                key=lambda t: goalset.index(TRANSPOSE[t - 1]),
            )
        )
        part.append((new_tiles, asset, TRANSPOSE))
    return part


def plain_partition(groups):
    return [(tiles, asset, IDENT) for tiles, asset in groups]


class Solver:
    def __init__(self):
        partitions = []
        for groups in (PARTITION_E, PARTITION_G):
            partitions.append(plain_partition(groups))
            partitions.append(transposed_partition(groups))
        self.tiles = []
        self.base = []
        self.bits = []
        self.part = []
        self.trans = []
        self.k = []
        self.tile_groups = [[] for _ in range(16)]
        asset_cache = {}
        for pi, part in enumerate(partitions):
            for tiles, asset, trans in part:
                gi = len(self.tiles)
                if isinstance(asset, tuple):
                    name, offset = asset
                    if name not in asset_cache:
                        asset_cache[name] = load_asset(name)
                    table = asset_cache[name][offset:offset + 43680]
                    base, bits = table, None
                else:
                    if asset not in asset_cache:
                        raw = load_asset(asset)
                        asset_cache[asset] = (raw[:BASE_LEN], raw[BASE_LEN:])
                    base, bits = asset_cache[asset]
                self.tiles.append(tiles)
                self.base.append(base)
                self.bits.append(bits)
                self.part.append(pi)
                self.trans.append(trans)
                self.k.append(len(tiles))
                for idx, t in enumerate(tiles):
                    self.tile_groups[t].append((gi, idx, pi))
        self.tile_groups = [tuple(x) for x in self.tile_groups]
        self.ng = len(self.tiles)
        self.npart = len(partitions)

    def group_value(self, gi, packed, mask, mask4, tblank):
        cl = tblank - (mask & ((1 << tblank) - 1)).bit_count()
        if self.k[gi] == 6:
            cr = T1[packed & 0xFFFF] + T2[(MASK_ID[mask4] << 8) | (packed >> 16)]
            idx = cr * 10 + cl
            return self.base[gi][cr] + 2 * ((self.bits[gi][idx >> 3] >> (idx & 7)) & 1)
        return self.base[gi][T3[packed] + cl]

    def setup(self, board):
        pos_of = [0] * 16
        for i, t in enumerate(board):
            pos_of[t] = i
        blank = pos_of[0]
        packed = [0] * self.ng
        mask = [0] * self.ng
        mask4 = [0] * self.ng
        val = [0] * self.ng
        for gi in range(self.ng):
            trans = self.trans[gi]
            pk = mk = mk4 = 0
            for idx, t in enumerate(self.tiles[gi]):
                p = trans[pos_of[t]]
                pk |= p << (4 * idx)
                mk |= 1 << p
                if idx < 4:
                    mk4 |= 1 << p
            packed[gi] = pk
            mask[gi] = mk
            mask4[gi] = mk4
            val[gi] = self.group_value(gi, pk, mk, mk4, trans[blank])
        sums = [0] * self.npart
        for gi, v in enumerate(val):
            sums[self.part[gi]] += v
        return blank, packed, mask, mask4, val, sums

    def solve(self, board):
        blank, packed, mask, mask4, val, sums = self.setup(board)
        board = board[:]
        tile_groups = self.tile_groups
        trans_all = self.trans
        ks = self.k
        bases = self.base
        bits_all = self.bits
        neigh = NEIGH
        t1, t2, mask_id, t3 = T1, T2, MASK_ID, T3
        tt = {}

        def dfs(g, bound, blank, prev, h, sums, bint):
            if h == 0:
                return -g - 1
            ent = tt.get(bint)
            if ent is not None and ent[0] <= g:
                return ent[1] + (g - ent[0])
            best = 10 ** 9
            children = []
            for nb in neigh[blank]:
                if nb == prev:
                    continue
                tile = board[nb]
                changes = []
                new_sums = sums[:]
                # Only the group containing the moved tile (one per
                # partition) can change value: in every other group the
                # blank merely moves through a don't-care cell, which
                # costs 0 in the abstract space.
                for gi, idx, pi in tile_groups[tile]:
                    trans = trans_all[gi]
                    pk = packed[gi]
                    old = (pk >> (4 * idx)) & 15
                    newp = trans[blank]
                    npk = pk ^ ((old ^ newp) << (4 * idx))
                    nmk = mask[gi] ^ ((1 << old) | (1 << newp))
                    nmk4 = mask4[gi] ^ (((1 << old) | (1 << newp)) if idx < 4 else 0)
                    tb = trans[nb]
                    cl = tb - (nmk & ((1 << tb) - 1)).bit_count()
                    if ks[gi] == 6:
                        cr = t1[npk & 0xFFFF] + t2[(mask_id[nmk4] << 8) | (npk >> 16)]
                        idx2 = cr * 10 + cl
                        nv = bases[gi][cr] + 2 * ((bits_all[gi][idx2 >> 3] >> (idx2 & 7)) & 1)
                    else:
                        nv = bases[gi][t3[npk] + cl]
                    changes.append((gi, npk, nmk, nmk4, nv))
                    new_sums[pi] += nv - val[gi]
                children.append((max(new_sums), nb, tile, changes, new_sums))
            # (nh, nb) is unique per child, so plain tuple sort orders
            # by heuristic value and never reaches the list fields.
            children.sort()
            for nh, nb, tile, changes, new_sums in children:
                f = g + 1 + nh
                if f > bound:
                    if f < best:
                        best = f
                    continue
                saved = []
                for gi, npk, nmk, nmk4, nv in changes:
                    saved.append((gi, packed[gi], mask[gi], mask4[gi], val[gi]))
                    packed[gi] = npk
                    mask[gi] = nmk
                    mask4[gi] = nmk4
                    val[gi] = nv
                board[blank] = tile
                board[nb] = 0
                res = dfs(
                    g + 1, bound, nb, blank, nh, new_sums,
                    bint ^ ((tile << (4 * blank)) | (tile << (4 * nb))),
                )
                board[blank] = 0
                board[nb] = tile
                for gi, op, om, om4, ov in saved:
                    packed[gi] = op
                    mask[gi] = om
                    mask4[gi] = om4
                    val[gi] = ov
                if res < 0:
                    return res
                if res < best:
                    best = res
            tt[bint] = (g, best)
            return best

        bint = 0
        for i, t in enumerate(board):
            bint |= t << (4 * i)
        h0 = max(sums)
        bound = h0
        while True:
            tt.clear()
            res = dfs(0, bound, blank, -1, h0, sums, bint)
            if res < 0:
                return -res - 1
            bound = res


def main():
    nums = list(map(int, sys.stdin.read().split()))
    boards = [nums[i:i + 16] for i in range(0, len(nums) - 15, 16)]
    if not boards:
        return
    solver = Solver()
    out = [str(solver.solve(board)) for board in boards]
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
