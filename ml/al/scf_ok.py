"""Strict SCF convergence for pw.x outputs written with scf_must_converge = .false.

With that flag pw.x prints "convergence has been achieved in N iterations" also when it stops at electron_maxstep
unconverged (found 12-12: Co-N3C al1_* frame_00, N = 200 = maxstep, scf accuracy 3e-4 Ry vs conv_thr 1e-8 Ry).
A cycle counts as converged only if N < electron_maxstep (pw.x default 100).
"""
import re


def maxstep(inp_text):
    m = re.search(r"electron_maxstep\s*=\s*(\d+)", inp_text)
    return int(m.group(1)) if m else 100


def cycles(out_text, inp_text):
    """One bool per SCF cycle in the output (ionic steps of a relax, or the single SCF)."""
    n = maxstep(inp_text)
    return [int(i) < n for i in re.findall(r"convergence has been achieved in\s+(\d+) iterations", out_text)]


def converged(out_text, inp_text):
    """Single SCF done and converged: one cycle, N < maxstep, and pw.x finished (JOB DONE)."""
    c = cycles(out_text, inp_text)
    return bool(c) and all(c) and "JOB DONE" in out_text
