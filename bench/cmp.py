#!/usr/bin/env python3
"""Compare two bench/slice.sh tables: pool and nexus HWM, wall and sys medians."""
import collections
import csv
import statistics as st
import sys


def load(f):
    g = collections.defaultdict(list)
    for r in csv.DictReader(open(f), delimiter='\t'):
        g[(r['z'], r['form'], r['source'], int(r['n']))].append(r)
    return g


def hwm(rs, name):
    v = [int(p.split(':')[2]) for r in rs for p in r['procs'].split(',') if p.startswith(name)]
    return st.median(v) / 1024 if v else 0


def med(rs, f):
    return st.median(float(r[f]) for r in rs)


a, b = load(sys.argv[1]), load(sys.argv[2])
print("z form   src    n       | pool HWM MiB      | nexus HWM     | wall s          | sys s")
for k in sorted(b):
    if k not in a:
        continue
    A, B = a[k], b[k]
    print(f"{k[0]} {k[1]:6} {k[2]:6} {k[3]:7} | {hwm(A, 'pool'):6.0f} -> {hwm(B, 'pool'):6.0f} | "
          f"{hwm(A, 'morloc-nexus'):5.0f} -> {hwm(B, 'morloc-nexus'):5.0f} | {med(A, 'wall'):5.2f} -> "
          f"{med(B, 'wall'):5.2f} | {med(A, 'sys'):5.2f} -> {med(B, 'sys'):5.2f}  load {med(B, 'load1'):.1f}")
