"""Verify the unrounded times and reconstruct Table 5 with the standard library."""
from pathlib import Path
import csv
from math import isclose
from statistics import mean
root=Path(__file__).resolve().parent
def rows(file):
    with (root/file).open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h))
def same(n,m):
    assert isclose(n,m,abs_tol=1e-5,rel_tol=1e-9),(n,m)
raw={r['case_id']:r for r in rows('FD_stage_timers.csv')}
cost=rows('Design_cost_by_case.csv')
assert len(raw)==len(cost)==len({r['case_id'] for r in cost})==30
for c in cost:
    t=raw[c['case_id']]
    def time(*terms):
        return sum(float(t[k+'_s']) for k in terms)
    seed=sum(float(c['TD_%d_s'%n]) for n in range(1,7))
    same(seed,float(c['TD_sum_s']))
    same(seed/6,float(c['TD_one_seed_s']))
    lin=time('rotor_lin','support_lin')
    rotor=time('rotor_ports','rotor_impedance','rotor_wind')
    lines=time('line_condense')
    cond=rotor+lines
    coupled=time('upper','support','spectra')-lin-cond
    stages=dict(trim=time('trim'),linearization=lin,condensation=cond,coupled=coupled,
                stability_damping=time('prior','damping'),setup_output=time('setup','welch_save'))
    for k,x in stages.items():
        assert x>0
        same(x,float(c['FD_'+k+'_s']))
    same(time('prior'),float(c['FD_prior_s']))
    same(time('damping'),float(c['FD_local_s']))
    same(rotor,float(c['FD_rotor_condensation_s']))
    same(lines,float(c['FD_mooring_condensation_s']))
    same(float(c['FD_total_s']),sum(stages.values()))
    same(float(c['FD_spectrum_s']),lin+cond+coupled+stages['setup_output'])
    same(float(c['TD_to_FD_total']),seed/sum(stages.values()))
valid=[c for c in cost if int(c['included'])]
groups=[[c for c in valid if c['turbine']==t] for t in ['5 MW','15 MW','22 MW']]+[valid]
assert list(map(len,groups))==[9,10,10,29]
keys=['TD_one_seed_s','TD_sum_s','FD_trim_s','FD_linearization_s','FD_condensation_s','FD_coupled_s','FD_stability_damping_s','FD_setup_output_s','FD_total_s']
table=rows('Table5.csv')
assert len(keys)==len(table)
for key,row in zip(keys,table):
    for g,val in zip(groups,list(row.values())[1:]):
        assert f'{mean(float(c[key]) for c in g):.2f}'==val
for g in (cost,valid):
    td,fd=[sum(float(c[k]) for c in g)/3600 for k in ('TD_sum_s','FD_total_s')]
    print(f'{len(g)} points, TD {td:.2f} h, FD {fd:.2f} h, TD/FD {td/fd:.1f}')
print('Verified all time accounts and 36 means in Table 5.')

import json
viewer = (root/'viewer/times.js').read_text().strip()
times = json.loads(viewer.removeprefix('const jobTimes=').rstrip(';'))
assert set(times) == {row['case_id'] for row in cost}
for row in cost:
    for value, field in zip(times[row['case_id']], ('FD_total_s','TD_one_seed_s','TD_to_FD_total'), strict=True):
        same(value, float(row[field]))
print('Verified per-case timing display.')
