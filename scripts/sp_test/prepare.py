#!/usr/bin/env python3
"""Split a tronko database into reference (80%) and queries (20%).

Inputs:
  --trees  newick file, one tree per line (each line = one cluster)
  --msa    one or more aligned FASTA files (sequences found by ID)
  --tax    one or more taxonomy files (ID<TAB>domain;phylum;...;species)

Outputs in --out:
  ref_input/N_MSA.fasta, N_taxonomy.txt, RAxML_bestTree.N.reroot  (tronko-build -y input)
  ref.fasta         ungapped reference sequences (tronko-assign -a)
  reads.fasta       one simulated read per query (read name = sequence ID)
  query_truth.txt   ID<TAB>true taxonomy of each query
"""
import argparse
import gzip
import os
import random
import sys


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(paths):
    seqs = {}
    for path in paths:
        name, parts = None, []
        with opener(path) as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        seqs[name] = "".join(parts)
                    name, parts = line[1:].split()[0], []
                elif line:
                    parts.append(line)
        if name is not None:
            seqs[name] = "".join(parts)
    return seqs


def read_tax(paths):
    tax = {}
    for path in paths:
        with opener(path) as f:
            for line in f:
                line = line.rstrip("\n")
                if line:
                    sid, path_ = line.split("\t", 1)
                    tax[sid.strip()] = path_.strip()
    return tax


class Node:
    __slots__ = ("name", "length", "children")

    def __init__(self):
        self.name, self.length, self.children = "", None, []


def parse_newick(s):
    """Iterative parser (CO1 trees are too deep for recursion)."""
    s = s.strip().rstrip(";")
    root = cur = Node()
    stack = []
    i, n = 0, len(s)
    while i < n:
        c = s[i]
        if c == "(":
            child = Node()
            cur.children.append(child)
            stack.append(cur)
            cur = child
            i += 1
        elif c == ",":
            cur = Node()
            stack[-1].children.append(cur)
            i += 1
        elif c == ")":
            cur = stack.pop()
            i += 1
        else:
            j = i
            while j < n and s[j] not in "(),":
                j += 1
            tok = s[i:j].strip()
            name, sep, bl = tok.partition(":")
            cur.name = name.strip()
            cur.length = bl.strip() if sep else None
            i = j
    return root


def postorder(root):
    order, st = [], [root]
    while st:
        x = st.pop()
        order.append(x)
        st.extend(x.children)
    return reversed(order)


def leaves(root):
    return [x.name for x in postorder(root) if not x.children]


def add_len(a, b):
    if a is None and b is None:
        return None
    return repr(float(a or 0) + float(b or 0))


def prune(root, keep):
    """Keep only leaves in `keep`; merge branches of nodes left with one child."""
    rep = {}
    for x in postorder(root):
        if not x.children:
            rep[id(x)] = x if x.name in keep else None
            continue
        kids = [rep[id(c)] for c in x.children if rep[id(c)] is not None]
        if not kids:
            rep[id(x)] = None
        elif len(kids) == 1:
            kids[0].length = add_len(x.length, kids[0].length)
            rep[id(x)] = kids[0]
        else:
            x.children = kids
            rep[id(x)] = x
    new_root = rep[id(root)]
    if new_root is not None:
        new_root.length = None
    return new_root


def to_newick(root):
    def label(x):
        return x.name + (":" + x.length if x.length is not None else "")

    out, st = [], [root]
    while st:
        x = st.pop()
        if isinstance(x, str):
            out.append(x)
        elif x.children:
            out.append("(")
            st.append(")" + label(x))
            for k, c in enumerate(reversed(x.children)):
                if k > 0:
                    st.append(",")
                st.append(c)
        else:
            out.append(label(x))
    return "".join(out) + ";"


def make_read(seq, length, error, rng):
    if len(seq) > length:
        start = rng.randrange(len(seq) - length + 1)
        seq = seq[start:start + length]
    if error > 0:
        seq = "".join(rng.choice([b for b in "acgt" if b != ch.lower()])
                      if rng.random() < error else ch for ch in seq)
    return seq


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--trees", required=True)
    p.add_argument("--msa", required=True, nargs="+")
    p.add_argument("--tax", required=True, nargs="+")
    p.add_argument("--out", required=True)
    p.add_argument("--query-frac", type=float, default=0.2)
    p.add_argument("--read-len", type=int, default=150)
    p.add_argument("--error", type=float, default=0.0, help="substitution rate per base")
    p.add_argument("--min-ref", type=int, default=3,
                   help="each cluster keeps at least this many reference sequences")
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()

    rng = random.Random(a.seed)
    msa = read_fasta(a.msa)
    tax = read_tax(a.tax)
    with opener(a.trees) as f:
        trees = [parse_newick(l) for l in f if l.strip()]
    print(f"{len(trees)} trees, {len(msa)} MSA sequences, {len(tax)} taxonomy entries")

    ref_dir = os.path.join(a.out, "ref_input")
    os.makedirs(ref_dir, exist_ok=True)
    ref_fa = open(os.path.join(a.out, "ref.fasta"), "w")
    reads = open(os.path.join(a.out, "reads.fasta"), "w")
    truth = open(os.path.join(a.out, "query_truth.txt"), "w")

    n_ref = n_query = 0
    for i, tree in enumerate(trees, start=1):
        ids = leaves(tree)
        missing = [x for x in ids if x not in msa or x not in tax]
        if missing:
            sys.exit(f"tree {i}: {len(missing)} IDs not in MSA/taxonomy, e.g. {missing[:3]}")
        nq = min(round(a.query_frac * len(ids)), max(0, len(ids) - a.min_ref))
        queries = set(rng.sample(ids, nq))
        keep = set(ids) - queries

        with open(os.path.join(ref_dir, f"{i}_MSA.fasta"), "w") as fm, \
             open(os.path.join(ref_dir, f"{i}_taxonomy.txt"), "w") as ft:
            for sid in ids:
                if sid in keep:
                    fm.write(f">{sid}\n{msa[sid]}\n")
                    ft.write(f"{sid}\t{tax[sid]}\n")
                    ref_fa.write(f">{sid}\n{msa[sid].replace('-', '')}\n")
        with open(os.path.join(ref_dir, f"RAxML_bestTree.{i}.reroot"), "w") as fw:
            fw.write(to_newick(prune(tree, keep)) + "\n")

        for sid in ids:
            if sid in queries:
                read = make_read(msa[sid].replace("-", ""), a.read_len, a.error, rng)
                reads.write(f">{sid}\n{read}\n")
                truth.write(f"{sid}\t{tax[sid]}\n")
        n_ref += len(keep)
        n_query += len(queries)

    for fh in (ref_fa, reads, truth):
        fh.close()
    print(f"wrote {len(trees)} clusters: {n_ref} reference, {n_query} query sequences -> {a.out}")


if __name__ == "__main__":
    main()
