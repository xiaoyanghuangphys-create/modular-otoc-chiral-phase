"""Exact half-filled translating packet and direct-sum calibration."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "followup" / "extended_boundary_otoc"))
from packets import contract, evaluate, stack_rows, summary, wave_pairs
from strip import cyclic_lines


def test_packet_translation_and_signed_stack_count():
    ell, ny, twist = 16, 256, .271
    p = 2*np.pi*(np.arange(ny)+twist)/ny
    b, raw, pairs = wave_pairs(ell,p,twist)
    np.testing.assert_allclose(np.linalg.eigvalsh(b),[-1.,1.],atol=1e-14)
    assert raw > 0
    aa = contract(pairs,np.full(ny,.5))
    np.testing.assert_allclose(aa,.5*np.eye(2),atol=1e-14)
    saved={}
    for direction in (-1,1):
        for ray in (-1,1):
            # An exactly translating fiber has phase exp(−is*direction*p);
            # target translation supplies exp(−ipD), where D=2ell here.
            ac = contract(pairs,.5*np.exp(-1j*(1-direction*ray)*2*ell*p))
            lines = cyclic_lines(aa,ac,ac)
            saved[direction,ell,ray] = (b,lines)
            z = summary(evaluate(b,lines))
            np.testing.assert_allclose(z["Q"],.5,atol=1e-13)
            np.testing.assert_allclose(z["K_over_Q2"],-int(ray==direction),atol=1e-13)
            np.testing.assert_allclose(z["P_over_Q2"],2*int(ray==direction),atol=1e-13)
    result={r["stack"]:r["c_inferred"] for r in stack_rows(saved)}
    for label,exact in (("one",1),("reflected",-1),("two",2),("opposite pair",0),
                        ("two plus one minus",1),("unequal two",25/17),("hidden second",1),
                        ("hidden counterpropagating partner",1)):
        np.testing.assert_allclose(result[label],exact,atol=1e-13)
