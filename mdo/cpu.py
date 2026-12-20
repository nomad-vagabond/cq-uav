"""
CPU affinity of the process (Linux).

OpenCascade spins worker threads during the section cuts: on a multi-core machine they burn several
times the useful CPU time in the kernel and make the numerical route slower, not faster (about
7 s per design on 16 cores against 5.4 s on one). Pinning must happen before numpy starts: OpenBLAS
sizes its thread pool to the CPUs it sees at import, and a pool of 16 threads squeezed onto one CPU
afterwards is far slower than either.

    pin_and_reexec(1)   (the CLI) pins the process and restarts the same command line, so every
                        library starts on the pinned CPUs
    taskset -c 0 python my_study.py    the same from outside, for scripts using the Python API
"""

import os
import sys

_FLAG = "MDO_PINNED_CPUS"


def pin_and_reexec(n=1):
    """pin to n of the allowed CPUs and re-execute the interpreter with the same arguments (once)"""
    if not n or not hasattr(os, "sched_setaffinity") or os.environ.get(_FLAG):
        return None
    cpus = sorted(os.sched_getaffinity(0))[:n]
    os.sched_setaffinity(0, cpus)
    os.environ[_FLAG] = ",".join(map(str, cpus))
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ.setdefault(var, str(n))
    sys.stdout.flush()
    sys.stderr.flush()
    os.execv(sys.executable, sys.orig_argv)
