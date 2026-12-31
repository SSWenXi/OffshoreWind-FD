from pathlib import Path
import numpy as np
p=Path(__file__).parent
s=np.loadtxt(p/'case8.csv',delimiter=',',skiprows=1)
x=np.loadtxt(p/'data/floating-5MW-U8.csv',delimiter=',',skiprows=1)
np.testing.assert_allclose(s[:,[0,7,1,2,3]],x[:,[0,11,12,13,14]])
m=np.load(p/'stiffness.npz')
v=np.load(p/'sensitivity.npz')
delta=m['5MW_8_K_pull']-m['5MW_8_K_LM_0']
y=np.arange(len(delta))%3==1
mask=y[:,None]^y[None,:]
np.testing.assert_allclose(v['cross_only'],delta*mask,atol=1.e-5)
np.testing.assert_allclose(v['other_only'],delta*(~mask),atol=1.e-5)
e=(np.sqrt(np.trapezoid(s[:,4:],s[:,0],axis=0)/np.trapezoid(s[:,1],s[:,0]))-1)*100
print('Fig. 13b, sway RMS errors (%)',e)
np.testing.assert_allclose(e,[78.3,84.4,5.1,3.0],atol=.05)
