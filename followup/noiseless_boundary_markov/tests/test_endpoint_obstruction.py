"""Checks independent of the bulk parent scans."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from check_endpoint_obstruction import cluster, rows_for_strip


def test_filter_bound_matches_direct_entropy_and_nesting():
    rows = list(rows_for_strip(-.5, 20, 20, 3, [1,2,4,6]))
    for row in rows:
        assert abs(row['CMI_direct']-row['CMI_resolvent']) < 5.e-12
        assert 0 < row['sum_lower'] <= row['CMI_direct']
    assert np.all(np.diff([r['CMI_direct'] for r in rows]) < 0)


def test_resolvent_loewner_bound_without_translation_symmetry():
    rng = np.random.default_rng(49136)
    v = np.linalg.qr(rng.normal(size=(10,10))+1j*rng.normal(size=(10,10)))[0]
    c = (v*np.linspace(0,1,10))@v.conj().T
    for t in (.001,.1,1.,10.):
        for cov in (c,np.eye(10)-c):
            g = np.linalg.inv(t*np.eye(10)+cov)
            mx = np.linalg.inv(t*np.eye(6)+cov[:6,:6])[:2,:2]
            rhs = g[:2,6:]@np.linalg.solve(g[6:,6:],g[6:,:2])
            assert np.linalg.norm(g[:2,:2]-mx-rhs) < 2.e-10
            d = np.linalg.slogdet(g[:2,:2])[1]-np.linalg.slogdet(mx)[1]
            assert d >= t*t*np.linalg.norm(g[:2,6:],'fro')**2


def test_two_cell_singular_value_order_and_trace_bounds():
    for m, order in [(-1.,8),(-.5,4)]:
        a,b = (cluster(m,q,2,128) for q in (.01,.005))
        assert abs(np.log2(a['lam_min']/b['lam_min'])-order) < .01
        assert b['weight'] > .1
        assert abs(b['trace_f']-b['upper']) < 1.e-14
    c = cluster(-.5,.02,8,192)
    assert c['lower'] <= c['trace_f']*(1+1e-14) <= c['upper']*(1+2e-14)
