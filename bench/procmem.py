#!/usr/bin/env python3
"""Run a command and report its time and per-process peak memory.

Usage: procmem.py [-i INPUT] [-o OUTPUT] -- CMD...

Prints one tab-separated line on stderr:
  wall cpu_user cpu_sys minflt children_maxrss_kb pss_sum_max_kb procs
where procs is a comma list of name:pid:vmhwm_kb, one per process seen.

Peak memory is the VmHWM of each process (a high-water mark, read from
/proc while the process lives; growth in the last poll interval before a
process exits can be missed), the largest PSS sum over the whole tree at
any poll, and ru_maxrss of the waited children (the largest single
process, as the kernel reports it).
"""
import os
import resource
import subprocess
import sys
import time

POLL = 0.02


def children_of(pid):
    try:
        with open(f"/proc/{pid}/task/{pid}/children") as f:
            return [int(c) for c in f.read().split()]
    except OSError:
        return []


def tree(root):
    out, todo = [], [root]
    while todo:
        p = todo.pop()
        out.append(p)
        todo.extend(children_of(p))
    return out


def status(pid):
    name, hwm = "?", 0
    try:
        with open(f"/proc/{pid}/status") as f:
            for line in f:
                if line.startswith("Name:"):
                    name = line.split()[1]
                elif line.startswith("VmHWM:"):
                    hwm = int(line.split()[1])
    except OSError:
        return None
    return name, hwm


def pss(pid):
    try:
        with open(f"/proc/{pid}/smaps_rollup") as f:
            for line in f:
                if line.startswith("Pss:"):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0


def main():
    args = sys.argv[1:]
    inp = out = None
    while args and args[0] != "--":
        if args[0] == "-i":
            inp, args = args[1], args[2:]
        elif args[0] == "-o":
            out, args = args[1], args[2:]
        else:
            sys.exit(f"procmem: unknown option {args[0]}")
    cmd = args[1:]
    fin = open(inp, "rb") if inp else subprocess.DEVNULL
    fout = open(out, "wb") if out else subprocess.DEVNULL
    t0 = time.monotonic()
    proc = subprocess.Popen(cmd, stdin=fin, stdout=fout)
    peaks, pss_max = {}, 0
    while proc.poll() is None:
        total = 0
        for p in tree(proc.pid):
            s = status(p)
            if s is None:
                continue
            name, hwm = s
            if hwm > peaks.get(p, (name, 0))[1]:
                peaks[p] = (name, hwm)
            total += pss(p)
        pss_max = max(pss_max, total)
        time.sleep(POLL)
    wall = time.monotonic() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    procs = ",".join(f"{n}:{p}:{h}" for p, (n, h) in sorted(peaks.items()))
    print(
        f"{wall:.3f}\t{ru.ru_utime:.3f}\t{ru.ru_stime:.3f}\t{ru.ru_minflt}\t"
        f"{ru.ru_maxrss}\t{pss_max}\t{procs}",
        file=sys.stderr,
    )
    sys.exit(proc.returncode)


if __name__ == "__main__":
    main()
