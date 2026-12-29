"""Redraw the case overviews from the public CSVs without a simulator."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
dst = root / "method/results"
(dst / "plots").mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({"font.family":"serif", "font.serif":["Times New Roman","DejaVu Serif"],
                     "font.size":11, "axes.linewidth":.7, "xtick.direction":"in",
                     "ytick.direction":"in", "path.simplify":False})

def chart(meta,channels,unit,F,A):
 name=meta['case_id']; fixed=len(A)==1
 fig,axs=plt.subplots(1 if fixed else 7,3,figsize=(13,3.9 if fixed else 18))
 fig.subplots_adjust(.067,.17 if fixed else .052,.98,.71 if fixed else .928,.23,.5)
 title=meta['turbine']+'   /   '+str(meta['wind_m_s']).removesuffix('.0')+' m/s   /   TI '+str(meta['TI_pct'])+'%'
 title+= '   /   Fixed support' if fixed else f"   /   Hs {meta['Hs_m']} m   /   Tp {meta['Tp_s']} s"
 fig.text(.035,.94 if fixed else .985,title,va='top',size=15,weight='bold')
 if meta['status']!='Retained' and not fixed:fig.text(.975,.985,'Excluded from statistics   /   '+meta['status'],color='#a03720',ha='right',va='top',size=13)
 for k,ax in enumerate(axs.flat):
  if not fixed and k>=len(A):
   ax.axis("off");continue
  a=A[0 if fixed else k];p=meta['FD_rpm']/60
  lo,hi=(0,F[-1]) if not fixed or k==0 else ((3*p-.055,3*p+.055) if k==1 else (6*p-.05,min(.85,6*p+.05)))
  mask=(F>=lo)&(F<=hi)&(F>0 if fixed else True)
  x=F[mask];t=a[1:,mask];y=a[0,mask]
  ax.fill_between(x,t.min(0),t.max(0),color='#d7e2eb',label='TD range (six seeds)')
  ax.plot(x,t.mean(0),color='#af4620',lw=1.1,label='TD mean')
  ax.plot(x,y,color='#114d7a',lw=1.15,ls='--',label='FD')
  if fixed and k:ax.set_ylim(bottom=0);ax.axvline(3*k*p,c='.4',ls=':',lw=.9)
  else:ax.set_yscale('log')
  ax.grid(alpha=.24,lw=.5);ax.set_xlim(lo,hi)
  ax.set_title((['Thrust','Thrust near 3P','Thrust near 6P'][k] if fixed else channels[k])+'   ('+('MN' if fixed else unit[k])+')²/Hz',loc='left',fontsize=11.5)
  if fixed or k>=16:ax.set_xlabel('Frequency (Hz)')
 fig.legend(*axs.flat[0].get_legend_handles_labels(),ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,.88 if fixed else .972))
 fig.savefig(dst/'plots'/f'{name}.png',dpi=155);plt.close(fig)


def redraw():
    with (root / "cases.csv").open() as file:
        cases = list(csv.DictReader(file))
    for row in cases:
        path = root / "data" / (row["case_id"] + ".csv")
        with path.open() as stream:
            header = stream.readline().strip().split(",")
            table = np.loadtxt(stream, delimiter=",")
        names = [x[:-3].replace("_", " ") for x in header[1::10]]
        units = ["m"]*3 + ["deg"]*3 + ["MN"]*3 + ["MN m"]*3 + ["m/s²"]*3 + ["MN"]*3 + ["MW"]
        if row["study"] == "Fixed":
            units = ["MN"]
        row["FD_rpm"] = float(row["FD_rpm"])
        data = table[:,1:].reshape(len(table), -1, 10)
        spectra = data[:,:,[0,4,5,6,7,8,9]].transpose(1,2,0)
        chart(row, names, units, table[:,0], spectra)


if __name__ == "__main__":
    redraw()
