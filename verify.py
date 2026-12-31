"""Run with Python and NumPy 2.x after extracting the archive."""
from pathlib import Path
import numpy as np
import csv

root = Path(__file__).resolve().parent
def read(name):
    with (root/name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

cases=read('cases.csv')
assert len(cases)==41 and len(read('seeds.csv'))==246
totals={}
count=0
for case in cases:
    cid=case['case_id']
    path=root/'data'/(cid+'.csv')
    x=np.loadtxt(path,skiprows=1,delimiter=',')
    f=x[:,0]
    np.testing.assert_allclose(np.diff(f),1/600,atol=1.e-11)
    names=path.read_text().splitlines()[0].split(',')[1::10]
    a=x[:,1:].reshape(len(f),len(names),10)
    fd,td=a[:,:,0],a[:,:,1]
    np.testing.assert_allclose(td,a[:,:,4:].mean(axis=2),rtol=1.e-7,atol=1.e-13)
    if case['study']=='Fixed':
        rows=[r for r in read('thrust_rms.csv') if float(r['wind_m_s'])==float(case['wind_m_s'])]
        assert len(rows)==4
        for r in rows:
            take=(f>=float(r['bin_min_hz'])-1.e-10)&(f<=float(r['bin_max_hz'])+1.e-10)
            if r['band'].startswith('Broadband'):
                for h in rows:
                    if h['band'] in ('3P','6P'):
                        take &= (f<float(h['bin_min_hz'])-1.e-10)|(f>float(h['bin_max_hz'])+1.e-10)
            rms=np.sqrt(a[take,0,:2].sum(0)/600)
            np.testing.assert_allclose(rms,[float(r['FD_RMS_MN']),float(r['TD_RMS_MN'])],rtol=1.e-7)
            np.testing.assert_allclose(100*(rms[0]/rms[1]-1),float(r['error_pct']),atol=1.e-6)
        continue
    assert len(names)==19
    rows=[r for r in read('floating_rms.csv') if r['case_id']==cid]
    assert len(rows)==95
    for r in rows:
        k=names.index(r['channel'].replace(' ','_')+'_FD')
        take=(f>=float(r['lo'])-1.e-10)&(f<=float(r['hi'])+1.e-10)
        rms=np.sqrt(np.trapezoid(a[take,k,:2],f[take],axis=0))
        share=rms[1]**2/np.trapezoid(td[:,k],f)
        np.testing.assert_allclose(rms,[float(r['FD']),float(r['TD'])],rtol=1.e-7)
        err=100*(rms[0]/rms[1]-1)
        np.testing.assert_allclose(err,float(r['error_pct']),atol=1.e-6)
        assert int(r['included'])==(case['status']=='Retained' and share>.1)
        if int(r['included']):
            totals.setdefault(r['band'],[]).append(err)
        count+=1
assert count==2850
for r in read('floating_summary.csv'):
    errors=np.array(totals[r['band']])
    result=[len(errors),*np.percentile(abs(errors),[50,90]),(abs(errors)<=20).sum(),np.median(errors)]
    np.testing.assert_allclose(result,list(map(float,list(r.values())[1:])),atol=1.e-6)
    print(r['band'], np.round(result,4))
for row in read('damping.csv'):
    np.testing.assert_allclose(sum(float(v) for k,v in row.items() if k.endswith('_pp')),float(row['equivalent_pct']),atol=1.e-9)

# Check the fairlead correction and the support projection in each floating case.
matrices=np.load(root/'stiffness.npz')
audits=read('checks.csv')
assert len(audits)==30
for a in audits:
    prefix=a['model']+'_'+a['wind']+'_'
    k,z,j,g=[matrices[prefix+t] for t in ('K_pull','K_active','J','K_geo')]
    assert k.shape==z.shape==(9,9) and j.shape==(9,6)
    assert float(a['pull_m'])==2.0 and float(a['residual'])<=0.01
    np.testing.assert_allclose(k,z,rtol=0,atol=1.e-5)
    np.testing.assert_allclose(j,matrices[prefix+'J_response'],rtol=0,atol=1.e-8)
    np.testing.assert_allclose(matrices[prefix+'K_moor'],g+j.T@k@j)
print('Verified 30 port matrices, 41 spectra and 246 time-domain realizations.')

for i,r in enumerate(read("Table8.csv")):
    q=read("floating_summary.csv")[i]
    assert r["Band"]==q["band"] and int(r["Count"])==int(q["count"])
    assert int(r["Within ±20%"])==int(q["within20"])
    for a,b in [("Median (%)","median"), ("90th percentile (%)","p90")]:
        assert r[a]==format(float(q[b]),".2f")
for r in read("damping.csv"):
    expected=next(x for x in cases if x["turbine"]==r["model"] and x["study"]=="Floating" and float(x["wind_m_s"])==float(r["wind_m_s"]))
    if r["axis"]=="Pitch":
        assert (float(r["equivalent_pct"])>0)==(expected["status"]=="Retained")
    else:
        assert float(r["equivalent_pct"])>0
print("Verified Table 8 and final pitch and surge stability classifications.")

# Cross-check the public viewer and the 9 m/s controller-wind comparison.
import json
for case in cases:
    key = case['case_id']
    script = (root/'viewer'/f'{key}.js').read_text().strip().rstrip(';')
    meta, curves = json.loads('[' + script.removeprefix('show(')[:-1] + ']')
    assert meta[0] == key
    values = np.loadtxt(root/'data'/f'{key}.csv', delimiter=',', skiprows=1)
    channels = values[:, 1:].reshape(len(values), -1, 10)
    np.testing.assert_allclose(curves, channels[:, :, [0,4,5,6,7,8,9]].transpose(1,2,0),
                               atol=1e-12, rtol=1e-7)
cross = np.loadtxt(root/'supplement/thrust_9ms_cross_terms.csv', delimiter=',', skiprows=1)
fixed = np.loadtxt(root/'data/fixed-22MW-U9.csv', delimiter=',', skiprows=1)
np.testing.assert_allclose(cross[:, [0,1,3,4,5]], fixed[:, :5], atol=1e-11)
low = (cross[:,0] > 0) & (cross[:,0] <= .05)
rms = np.sqrt(cross[low,1:4].sum(0)/600)
np.testing.assert_allclose(100*(rms[:2]/rms[2]-1), [-5.7,-18.8], atol=.05)
print('Verified all viewer spectra and the controller-wind cross-term comparison.')
