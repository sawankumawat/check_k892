from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from scipy.special import kv
import uproot
p=Path(__file__).resolve().parent
import sys
file=Path(sys.argv[1])
out=Path(sys.argv[2]) if len(sys.argv)>2 else p.parent/'input'
f=uproot.open(file)
base='phimassshiftstudy/DoublePhi/Response/'
g=f[base+'hGen4KForResponse']
h=f[base+'Raw/hMassResponse']
def unpack(h):
    n=int(h.member('fFilledBins')); packed=[]; content=[]
    for c in h.member('fBinContent'):
        size=c.member('fSingleCoordinateSize')
        a=c.member('fCoordinates').view(np.uint8).reshape(-1,size)
        v=np.array(c.member('fContent')); z=min(n,len(a),len(v)); n-=z
        packed.append(np.sum(a[:z].astype(np.uint64)<<(8*np.arange(size,dtype=np.uint64)),axis=1))
        content.append(v[:z])
    assert n==0
    word=np.concatenate(packed);v=np.concatenate(content).astype(float); off=0;out=[]
    for ax in h.member('fAxes'):
        nb=ax.member('fNbins');nbits=(nb+1).bit_length()
        z=((word>>off)&((1<<nbits)-1)).astype(int);off+=nbits
        assert np.all(z<=nb+1)
        out.append(z)
    x=np.array(out).T
    assert np.sum(v)==h.member('fEntries')
    return x,v
x,v=unpack(h)
# Independent QA verifies decoded generated and reconstructed pT projections exactly.
for axis,name in [(1,'hRecMatchedPtGen'),(3,'hRecPt')]:
    h1=f['phimassshiftstudy/DoublePhi/'+name].values(flow=True)
    assert np.array_equal(np.bincount(x[:,axis],v,minlength=len(h1)),h1)
# Verify the mass-circle selection independently using the pre-circle two-mass histogram.
c=f[base+'Raw/hPhiMassCorrelation'];cx,cv=unpack(c)
cm=[]
for k,a in enumerate(c.member('fAxes')[:2]):
    cm.append(a.member('fXmin')+(cx[:,k]-.5)*(a.member('fXmax')-a.member('fXmin'))/a.member('fNbins'))
circle=float(cv[np.hypot(cm[0]-1.01946,cm[1]-1.01946)<.005].sum())
medges=g.axes[0].edges(); edges=g.axes[1].edges()
M=2.685; mbin=int(np.searchsorted(medges,M,side='right')-1)
# Use generated 4K mass, NOT the unphysical stored mother mass axis.
ng=g.values(flow=True)[mbin+1,:]
R=np.zeros((len(edges)+1,len(edges)+1))
sel=x[:,0]==mbin+1
np.add.at(R,(x[sel,1],x[sel,3]),v[sel])
assert np.all(R.sum(axis=1)<=ng)
ng=ng[1:-1]; raw=R[1:-1,:].sum(axis=1); R=R[1:-1,1:-1]
assert np.all(R.sum(1)==raw)
valid=ng>0
acc=np.divide(raw,ng,out=np.zeros_like(ng),where=valid)
err=np.sqrt(np.divide(acc*(1-acc),ng,out=np.zeros_like(ng),where=valid))
P=np.divide(R,ng[:,None],out=np.zeros_like(R),where=ng[:,None]>0)
out.mkdir(parents=True,exist_ok=True)
np.savetxt(out/'mc_generated.csv',np.column_stack([edges[:-1],edges[1:],ng]),delimiter=',',header='pt_low,pt_high,Ngen',comments='',fmt='%.17g')
rows=np.array([(i,j,R[i,j]) for i in range(len(ng)) for j in range(len(ng))])
np.savetxt(out/'mc_response.csv',rows,delimiter=',',header='gen_bin,rec_bin,Nmatched',comments='',fmt='%.17g')
(out/'mc_extraction.json').write_text(json.dumps(dict(mass_window=medges[mbin:mbin+2].tolist(),mass=M,n_gen=int(ng.sum()),n_rec=int(raw.sum()),mass_circle_check=circle,response_total=float(v.sum())),indent=2))
print('Extracted',ng.sum(),raw.sum(),len(ng),'bins')
