from pathlib import Path
import numpy as np
from PIL import Image
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
import json
p=Path(__file__).resolve().parent
a=np.array(Image.open(p.parent/'input/image(20261226-102800).webp').convert('RGB'))
# phi plot: horizontal origin/scale and vertical log10 decade calibration
px0=817.5; pxscale=43.83
# tick rows for 10^2,10^1,...,10^-10
phiticks=np.array([[40,2],[90,1],[140,0],[240,-2],[489,-7],[539,-8],[589,-9],[639,-10]])
pc=np.polyfit(phiticks[:,0],phiticks[:,1],1)
# Exact bin boundaries inferred from horizontal bars and point centres.
pb=np.array([[.4,.6]]+[[i/10,(i+1)/10] for i in range(6,20)]+[[i/10,(i+2)/10] for i in range(20,30,2)]+[[3,3.5],[3.5,4],[4,4.5],[4.5,5],[5,6],[6,8],[8,11],[11,15]],float)
# Pixel centre of each black marker. Low-pT centre is extracted by the neutral dark-pixel ridge.
py=[]
for i,(l,h) in enumerate(pb):
    xx=round(px0+pxscale*(l+h)/2)
    if h<=2:
        z=a[309:345,xx-1:xx+2]
        m=(z.max(2)<75)&((z.max(2)-z.min(2))<35)
        y=np.argwhere(m)[:,0].mean()+309
    else:
        y={2.2:344.6,2.4:350.,2.6:355.5,2.8:360.9,3.:366.3,3.5:374.8,4.:387.,4.5:398.6,5.:409.3,6.:423.9,8.:448.7,11.:481.9,15.:518.0}[h]
    py.append(y)
py=np.array(py)
# The displayed black INEL>0 spectrum is multiplied by 10^-2.
phiv=10**np.polyval(pc,py)*100.
# Effective diagonal errors from graphical resolution and visible line/box widths (not original covariances).
phipix=np.where(pb[:,1]>=8,2.,1.5)
phie=phiv*np.log(10)*abs(pc[0])*phipix
phi=np.column_stack([pb,phiv,phie,py,phipix])
# inclusive corrected Omega: black 0-100% markers in right panel. Scaling factor 2^16.
# The charge-separated markers largely overlap; use their common centre as the per-charge approximation.
# 2 times the common centre approximates the sum; the global amplitude is free in the fit.
ob=np.array([[.8,1.2],[1.2,1.4],[1.4,1.6],[1.6,1.8],[1.8,2.],[2.,2.5],[2.5,3.2],[3.2,4.],[4.,5.],[5.,6.5]])
oy=np.array([196.1,197.6,198.8,200.8,202.7,206.7,214.5,224.9,238.2,255.2])
oc=np.polyfit(np.array([67,96.5,126,155,184,213,242.5,271.5,301,330,359,388,417.5,446.5,475.5,505,534,563]),np.arange(6,-12,-1),1)
ov=2*10**np.polyval(oc,oy)/(2**16)
# No numerical Omega systematic or statistical uncertainties supplied. Use a conservative 2-pixel effective uncertainty
# and extra 3% relative charge-overlap uncertainty, plus 1 pixel for the final bin.
opix=np.r_[np.full(8,2.),2.5,3.]
oe=ov*np.hypot(np.log(10)*abs(oc[0])*opix,.03)
omega=np.column_stack([ob,ov,oe,oy,opix])
print('phi calibration',pc,'omega calibration',oc)
for name,v in [('phi',phi),('omega',omega)]:
 print(name,v);np.savetxt(p/(name+'_digitized.csv'),v,delimiter=',',header='pt_low,pt_high,yield,effective_error,y_pixel,error_pixel',comments='')
def tail(pt,m,T,n):
 a=n*T;u=1+(np.sqrt(np.asarray(pt)**2+m*m)-m)/a
 return a*a*u**(2-n)/(n-2)+a*(m-a)*u**(1-n)/(n-1)
def avg(b,m,T,n):return (tail(b[:,0],m,T,n)-tail(b[:,1],m,T,n))/(b[:,1]-b[:,0])
def fit(ds,ms):
 def fun(x):
  T,n=x[:2];return np.concatenate([(v[:,2]-np.exp(x[2+i])*avg(v[:,:2],ms[i],T,n))/v[:,3] for i,v in enumerate(ds)])
 r=least_squares(fun,[.4,9.]+[-3.]*len(ds),bounds=([.03,2.001]+[-30]*len(ds),[2,100]+[10]*len(ds)),xtol=1e-13,ftol=1e-13,gtol=1e-13)
 c=np.linalg.inv(r.jac.T@r.jac);ndf=len(r.fun)-len(r.x);ch=float(r.fun@r.fun)
 print('FIT',r.x,np.sqrt(np.diag(c)),ch,ndf)
 return r.x,c,ch,ndf
ms=[1.01946,1.67245]
pars,cov,ch,ndf=fit([phi,omega],ms)
# Compare previous low-momentum restriction; fit only high pT if full fit fails diagnostic.
sub=fit([phi[phi[:,0]>=1],omega[omega[:,0]>=1]],ms)
sp=fit([phi],[ms[0]]);so=fit([omega],[ms[1]])
T,n=pars[:2]
out=dict(T=float(T),n=float(n),errors=np.sqrt(np.diag(cov)).tolist(),cov=cov.tolist(),chi2=ch,ndf=ndf,pars=pars.tolist(),restricted_fit=[*sub[0][:2],sub[2],sub[3]],n_phi=len(phi),n_omega=len(omega))
(p/'results.json').write_text(json.dumps(out,indent=2))
plt.rcParams.update({'font.size':11,'axes.linewidth':1.0,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
fig,ax=plt.subplots(2,2,figsize=(10,5.8),sharex='col',gridspec_kw={'height_ratios':[3,1]});fig.subplots_adjust(top=.82,wspace=.28,hspace=.05,left=.10,right=.97,bottom=.12)
fig.suptitle(r'ALICE pp $\sqrt{s}=13.6$ TeV, $|y|<0.5$ (digitized figures)'+'\n'+fr'Common Lévy–Tsallis fit: $T={T*1000:.1f}$ MeV, $n={n:.2f}$, $\chi^2$/NDF = {ch:.2f}/{ndf}',y=.98)
for i,(v,m,sep,title,lab) in enumerate(zip([phi,omega],ms,[sp[0],so[0]],[r'$\phi(1020)$, INEL$>0$',r'$\Omega^-+\overline{\Omega}^+$, 0–100% FT0M'],['Digitized preliminary','Digitized work in progress'])):
 b=v[:,:2];xc=b.mean(1);ex=np.diff(b,axis=1).ravel()/2;er=v[:,3];f=np.exp(pars[2+i])*avg(b,m,T,n);q=np.linspace(b.min(),b.max(),400)
 shape=lambda q,T,n:q*(1+(np.sqrt(q*q+m*m)-m)/(n*T))**(-n)
 ax[0,i].errorbar(xc,v[:,2],xerr=ex,yerr=er,fmt='o',ms=3.8,color='black',capsize=2,label=lab)
 ax[0,i].plot(q,np.exp(pars[2+i])*shape(q,T,n),color='tab:blue',label='Common fit');ax[0,i].plot(q,np.exp(sep[2])*shape(q,*sep[:2]),'--',color='tab:red',label='Separate fit');ax[0,i].set_yscale('log');ax[0,i].set_title(title,fontsize=10.5);ax[0,i].legend(frameon=False,fontsize=8);ax[0,i].set_ylabel(r'$1/N_{\rm ev}\,d^2N/(dp_{\rm T}dy)$ [(GeV/$c$)$^{-1}$]')
 np.savetxt(p/(['phi_fit_points.csv','omega_fit_points.csv'][i]),np.column_stack([b,v[:,2],er,f,np.exp(sep[2])*avg(b,m,*sep[:2]),v[:,2]/f]),delimiter=',',header='pt_low,pt_high,data,data_error,common_fit,separate_fit,data_over_common',comments='')
 ax[1,i].errorbar(xc,v[:,2]/f,xerr=ex,yerr=er/f,fmt='o',ms=4,color='black',capsize=2);ax[1,i].axhline(1,color='gray',ls='--');ax[1,i].set_ylim(.6,1.4);ax[1,i].set_ylabel('Data / fit');ax[1,i].set_xlabel(r'$p_{\rm T}$ (GeV/$c$)')
fig.savefig(p/'phi_omega_136_fit.pdf');plt.close(fig)
