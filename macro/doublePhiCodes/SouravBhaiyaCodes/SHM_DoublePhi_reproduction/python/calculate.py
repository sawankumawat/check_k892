from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from scipy.special import kv

p=Path(__file__).resolve().parent
inp=p.parent/'input'
g=np.loadtxt(inp/'mc_generated.csv',delimiter=',',skiprows=1)
edges=np.r_[g[:,0],g[-1,1]]
ng=g[:,2]
r=np.loadtxt(inp/'mc_response.csv',delimiter=',',skiprows=1)
R=np.zeros((len(ng),len(ng)))
np.add.at(R,(r[:,0].astype(int),r[:,1].astype(int)),r[:,2])
raw=R.sum(1)
valid=ng>0
acc=np.divide(raw,ng,out=np.zeros_like(ng),where=valid)
err=np.sqrt(np.divide(acc*(1-acc),ng,out=np.zeros_like(ng),where=valid))
P=np.divide(R,ng[:,None],out=np.zeros_like(R),where=ng[:,None]>0)
meta=json.loads((inp/'mc_extraction.json').read_text())
M=meta['mass'];medges=np.array(meta['mass_window']);mbin=0;circle=meta['mass_circle_check'];v=np.array([meta['response_total']])
# inclusively conditional on one selected vertex; compare to prior SHM normalization.
fpars=json.loads((p/'results.json').read_text())
T,n=fpars['T'],fpars['n']; cov=np.array(fpars['cov'])[:2,:2]; gamma=1-.25*np.exp(-7.1/59)
Tch=(176-2.6*np.log(7.1))/1000;vol=2.4*7.1;hbar=.19732698
density=5*vol*M*M*Tch*kv(2,M/Tch)/(2*np.pi**2*hbar**3)
ct=28*65.8*1e9*density*1.6*.49**2
def tail(pt,T,n):
    a=n*T;u=1+(np.sqrt(np.asarray(pt)**2+M*M)-M)/a
    return a*a*u**(2-n)/(n-2)+a*(M-a)*u**(1-n)/(n-1)
def frac(lo,hi,T,n):
    return (tail(lo,T,n)-tail(hi,T,n))/tail(0,T,n)
bins=np.array([[9,10],[10,12],[12,100]],float)
G=np.stack([(edges[:-1]>=a)&(edges[1:]<=b) for a,b in bins],axis=1)
# Include generated pT outside the three target intervals for migrations into them.
probs=P@G.astype(float)
def predict(T,n):
    weights=ct*frac(edges[:-1],edges[1:],T,n)
    return weights@probs
y=predict(T,n); gen=ct*frac(bins[:,0],bins[:,1],T,n)
# MC response statistical covariance: multinomial outcomes in reco bins, including missed outside selected bins.
weights=ct*frac(edges[:-1],edges[1:],T,n)
mc_cov=np.zeros((3,3))
for i in np.where(valid)[0]:
    q=probs[i];mc_cov+=weights[i]**2*(np.diag(q)-np.outer(q,q))/ng[i]
d=np.stack([(predict(T+1e-5,n)-predict(T-1e-5,n))/(2e-5),(predict(T,n+1e-5)-predict(T,n-1e-5))/(2e-5)],axis=1)
fit_cov=d@cov@d.T; total_cov=mc_cov+fit_cov
# Nonlinear propagation of the joint fitted T_LT,n covariance.
# Each draw normalizes the continuous spectrum over [0,infinity) and
# then folds the same sampled shape with the actual MC response.
rng=np.random.default_rng(2685)
draws=rng.multivariate_normal([T,n],cov,100000)
draws=draws[(draws[:,0]>0)&(draws[:,1]>2)]
Ts=draws[:,0,None]; ns=draws[:,1,None]
source=ct*frac(edges[None,:-1],edges[None,1:],Ts,ns)
rec_draw=source@probs
# MC counting covariance is evaluated at the best-fit spectral shape.
mc_noise=rng.multivariate_normal(np.zeros(3),mc_cov,size=len(draws))
joint=rec_draw+mc_noise
def quant(a):
    return np.quantile(np.column_stack((a,a.sum(1))),[.16,.5,.84],axis=0)
spectral_quant=quant(rec_draw)
total_quant=quant(joint)
nominal=np.r_[y,y.sum()]
print('Accepted covariance draws:',len(draws))
print('Spectrum-only 16,50,84 percentiles',spectral_quant)
print('Combined 16,50,84 percentiles',total_quant)
print('Density',density,'counts prior efficiency',gen)
print('RECO bins',y,'gamma finite',y*gamma**4,'fit err',np.sqrt(fit_cov.diagonal()),'MC err',np.sqrt(mc_cov.diagonal()),'total err',np.sqrt(total_cov.diagonal()))
print('SUM',y.sum(),y.sum()*gamma**4,'err',np.sqrt(total_cov.sum()),'MC',np.sqrt(mc_cov.sum()),'eff',y.sum()/gen.sum())
print('Effective reco efficiencies',y/gen)
print('Gen weighted diagonal efficiencies',[(weights[valid & G[:,j]]@acc[valid & G[:,j]])/gen[j] for j in range(3)])
print('Source gen pT >50 contribution upper limit (100% eff)',ct*frac(50,100,T,n))
print('MC y window supported yields',y/1.6)
# exact gen pT efficiency available as count ratio; the high bin combines 12-50 coverage.
counts=[]
for j,(a,b) in enumerate(bins):
    mask=G[:,j];dn=ng[mask].sum();rn=raw[mask].sum();e=rn/dn; eerr=np.sqrt(e*(1-e)/dn)
    weights_j=weights[mask];e_weight=weights_j@acc[mask]/weights_j.sum(); e_weight_err=np.sqrt(np.sum((weights_j*err[mask])**2))/weights_j.sum()
    counts.append(dict(bin=[a,b],Ngen=int(dn),Nrec=int(rn),efficiency=e,stat=eerr,weighted_efficiency=e_weight,weighted_efficiency_stat=e_weight_err,effective_reco_eff=float(y[j]/gen[j]),expected=float(y[j]),expected_finite=float(y[j]*gamma**4),mc_stat=float(np.sqrt(mc_cov[j,j])),fit_stat=float(np.sqrt(fit_cov[j,j])),combined_stat=float(np.sqrt(total_cov[j,j]))))
print(json.dumps(counts,indent=2))
res=dict(mass=M,mass_bin=medges[mbin:mbin+2].tolist(),n_gen=int(ng.sum()),n_rec=int(raw.sum()),circle_check=circle,circle_true_total=float(v.sum()),counts=counts,density=density,fit_cov=fit_cov.tolist(),mc_cov=mc_cov.tolist(),total_cov=total_cov.tolist(),sum_y=float(y.sum()),sum_finite=float(y.sum()*gamma**4),sumerr=float(np.sqrt(total_cov.sum())),sum_mc_err=float(np.sqrt(mc_cov.sum())),sum_fit_err=float(np.sqrt(fit_cov.sum())),eff_integrated=float(y.sum()/gen.sum()),gen_binstot=gen.tolist(),pt_gt50_upper=float(ct*frac(50,100,T,n)),spectral_quant=spectral_quant.tolist(),total_quant=total_quant.tolist(),sample_cov=np.cov(rec_draw.T).tolist(),draws=len(draws),gamma=float(gamma))
(p/'efficiency_results.json').write_text(json.dumps(res,indent=2))
np.savetxt(p/'DoublePhiEfficiency.csv',np.column_stack([edges[:-1][valid],edges[1:][valid],ng[valid],raw[valid],acc[valid],err[valid]]),delimiter=',',header='pt_low,pt_high,Ngen,Nrec,eff,stat',comments='')
# Single plot: measured acceptance times efficiency and differential/absolute yield comparison.
plt.rcParams.update({'font.size':12,'axes.linewidth':1.1,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
# Continuous predicted X spectrum with a pointwise 68% interval.
pt=np.linspace(.04,50,350)
def shape(pt,T,n):
    return pt*(1+(np.sqrt(pt**2+M**2)-M)/(n*T))**(-n)/tail(0,T,n)
F=shape(pt,T,n)
# Work in chunks over pT to limit memory use.
fq=np.empty((3,pt.size))
for j in range(0,pt.size,35):
    z=shape(pt[None,j:j+35],Ts,ns)
    fq[:,j:j+35]=np.quantile(z,[.16,.5,.84],axis=0)
np.savetxt(p/'predicted_spectrum.csv',np.column_stack([pt,density*F,density*fq[0],density*fq[2],density*gamma**4*F,density*gamma**4*fq[0],density*gamma**4*fq[2]]),delimiter=',',header='pt,gamma1,gamma1_q16,gamma1_q84,gammaFinite,gammaFinite_q16,gammaFinite_q84',comments='')
fig,ax=plt.subplots(1,2,figsize=(10.6,4.7))
fig.subplots_adjust(left=.105,right=.975,bottom=.16,top=.80,wspace=.33)
fig.text(.105,.955,r'Predicted $X\to\phi\phi$ spectrum, pp INEL$>0$, $\sqrt{s}=13.6$ TeV',fontsize=13)
fig.text(.105,.90,r'$m_X=2.685$ GeV/$c^2$, $J=2$; common $\phi$ and $\Omega$ spectral fit, SHM normalization',fontsize=11)
for g,col,lab in [(1.,'#2468a2',r'$\gamma_s=1$'),(gamma**4,'#ca3b31',r'$\gamma_s=0.778345$')]:
    ax[0].fill_between(pt,density*g*fq[0],density*g*fq[2],color=col,alpha=.22,linewidth=0)
    ax[0].plot(pt,density*g*F,color=col,lw=1.6,label=lab)
ax[0].set_yscale('log');ax[0].set_ylim(1e-16,3e-5);ax[0].set_ylabel(r'$\mathrm{d}^2N_X/(\mathrm{d}p_{\rm T}\,\mathrm{d}y)$ [(GeV/$c$)$^{-1}$]')
ax[0].legend(loc='upper right',frameon=False,fontsize=10)
ax[1].fill_between(pt,(fq[0]/F-1)*100,(fq[2]/F-1)*100,color='#2468a2',alpha=.24,linewidth=0,label='68% spectral interval')
ax[1].axhline(0,color='0.45',ls='--',lw=1);ax[1].set_ylabel('Spectral variation (%)');ax[1].legend(frameon=False,fontsize=10,loc='upper left')
for a,lab in zip(ax,['(a)','(b)']):
    a.set_xlim(0,50);a.axvline(9,color='0.4',ls=':',lw=1);a.set_xlabel(r'$p_{\rm T,X}$ (GeV/$c$)');a.text(.96,.94,lab,ha='right',va='top',transform=a.transAxes,fontsize=11,fontweight='bold')
fig.savefig(p/'DoublePhiPredictedSpectrum_2685.pdf');plt.close(fig)
# Common normalization preserves the efficiency loss and the migration.
fig, axs = plt.subplots(1,2,figsize=(10,4.1));fig.subplots_adjust(left=.11,right=.98,bottom=.18,top=.80,wspace=.29)
fig.suptitle(r'$X→\phi\phi→4K$, $m_X=2.685$ GeV/$c^2$; nominal MC response',fontsize=13)
widths=np.diff(edges)
f_i=frac(edges[:-1],edges[1:],T,n)
w_i=np.divide(f_i,ng,out=np.zeros_like(ng),where=valid)
np.savetxt(p/'weighted_spectra.csv',np.column_stack([edges[:-1],edges[1:],ng/ng.sum()/widths,R.sum(0)/ng.sum()/widths,f_i*valid/widths,(w_i@R)/widths]),delimiter=',',header='pt_low,pt_high,gen_unweighted,rec_unweighted,gen_weighted,rec_weighted',comments='')
for ax,gg,rr,title in [(axs[0],ng/ng.sum(),R.sum(0)/ng.sum(),'Unweighted MC'),(axs[1],f_i*valid,w_i@R,'Lévy–Tsallis weighted MC')]:
    ax.stairs(np.where(gg>0,gg/widths,np.nan),edges,linewidth=1.6,color='#2468a2',label='Generated')
    ax.stairs(np.where(rr>0,rr/widths,np.nan),edges,linewidth=1.5,color='#ca3b31',label='Matched reconstructed')
    ax.set_yscale('log');ax.set_xlim(0,50);ax.set_xlabel(r'$p_{\rm T,4K}$ (GeV/$c$)');ax.set_ylabel(r'$(1/N_{\rm gen})\,dN/dp_{\rm T}$');ax.set_title(title);ax.legend(frameon=False,fontsize=9);ax.axvline(9,color='0.5',ls='--',lw=.9)
fig.savefig(p/'DoublePhiSpectralWeighting_2685.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5.2));fig.subplots_adjust(left=.14,right=.96,top=.77,bottom=.19)
fig.text(.14,.955,r'ALICE simulation: $X\to\phi\phi\to 4K$',fontsize=14)
fig.text(.14,.91,r'$2.68<M_{4K}^{\rm gen}<2.69$ GeV/$c^2$, $|y_{4K}^{\rm gen}|<0.5$',fontsize=11)
fig.text(.14,.865,r'After $\Delta M_\phi<5$ MeV/$c^2$; denominator: generated decay in selected events',fontsize=10)
xx=(edges[:-1]+edges[1:])/2; dx=np.diff(edges)/2
ax.errorbar(xx[valid],100*acc[valid],xerr=dx[valid],yerr=100*err[valid],fmt='o',color='black',ms=4.6,capsize=2,label='MC (binomial stat.)')
ax.set_xlabel(r'$p_{\rm T,4K}^{\rm gen}$ (GeV/$c$)');ax.set_ylabel(r'$A\times\varepsilon$ (%)');ax.set_xlim(0,50);ax.set_ylim(0,max(15,110*acc.max()));ax.yaxis.set_minor_locator(AutoMinorLocator(2));ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.legend(frameon=False,loc='upper right')
ax.axvline(9,ls='--',lw=1,color='gray');ax.text(9.4,1.0,r'$p_{\rm T}=9$ GeV/$c$',fontsize=10)
fig.savefig(p/'DoublePhiEfficiency_2685.pdf');fig.savefig(p/'DoublePhiEfficiency_2685.png',dpi=180);plt.close(fig)
data_in=np.loadtxt(inp/'data_signal_yields.csv',delimiter=',',skiprows=1);data=data_in[:,2];de=data_in[:,3];width=np.diff(bins,axis=1).ravel();xpos=np.arange(3);yerr=np.sqrt(mc_cov.diagonal()); spectral=np.sqrt(fit_cov.diagonal())
np.savetxt(p/'yield_comparison.csv',np.column_stack([np.r_[bins[:,0],9],np.r_[bins[:,1],100],np.r_[data,data.sum()],np.r_[de,np.linalg.norm(de)],nominal,total_quant[0],total_quant[2],nominal*gamma**4,total_quant[0]*gamma**4,total_quant[2]*gamma**4]),delimiter=',',header='pt_low,pt_high,data,data_error,gamma1,gamma1_q16,gamma1_q84,gammaFinite,gammaFinite_q16,gammaFinite_q84',comments='')
fig,ax=plt.subplots(1,2,figsize=(11.2,5.2),gridspec_kw={'wspace':.36});fig.subplots_adjust(left=.095,right=.975,top=.75,bottom=.19)
fig.text(.095,.965,r'pp $\sqrt{s}=13.6$ TeV, $m_X=2.685$ GeV/$c^2$, $\Delta M_\phi<5$ MeV/$c^2$',fontsize=12.5)
fig.text(.095,.915,r'SHM INEL$>0$; $\mathcal{L}=28$ pb$^{-1}$, $\mathcal{B}(X\to\phi\phi)=1$; MC response folded in $p_{\rm T}$',fontsize=11)
fig.text(.095,.87,r'$|y_X|<0.8$ benchmark: efficiency from MC $|y_{4K}|<0.5$ extrapolated to $|y_X|<0.8$',fontsize=10.2)
for i,a in enumerate(ax):
    norm=np.ones(3) if i==0 else width
    for off,yy,ee,col,label in [(-.20,y,yerr,'#2468a2',r'SHM $\gamma_s=1$'),(.20,y*gamma**4,yerr*gamma**4,'#ca3b31',r'SHM $\gamma_s=0.7783$')]:
        if i==0:a.bar(xpos+off,yy/norm,.22,facecolor=col,edgecolor=col,alpha=.18,zorder=1)
        fac=1. if off<0 else gamma**4
        asym=np.vstack([y-total_quant[0,:3],total_quant[2,:3]-y])*fac/norm
        a.errorbar(xpos+off,yy/norm,yerr=asym,color=col,fmt='none',elinewidth=2,alpha=.55,capsize=4,zorder=2)
        a.errorbar(xpos+off,yy/norm,yerr=ee/norm,color=col,fmt='s',mfc='white',mew=1.5,ms=6,capsize=3,label=label,zorder=3)
    a.errorbar(xpos,data/norm,yerr=de/norm,fmt='o',color='black',ms=6,capsize=3,label='Data LHC26',zorder=4)
    a.set_xticks(xpos,['9–10','10–12','12–100']);a.set_xlim(-.55,2.55);a.set_xlabel(r'$p_{\rm T,\phi\phi}$ interval (GeV/$c$)')
    a.set_ylabel('Reconstructed signal count' if i==0 else r'Bin-averaged $N/\Delta p_{\rm T}$ [(GeV/$c$)$^{-1}$]')
    a.text(.96,.96,'(a)' if i==0 else '(b)',transform=a.transAxes,ha='right',va='top',fontsize=12,fontweight='bold')
    if i==0:a.set_ylim(0,1.18*max(np.max(total_quant[2,:3]),np.max(data+de)));a.yaxis.set_minor_locator(AutoMinorLocator(2))
    else:a.set_yscale('log');a.set_ylim(.5,1.8*max(np.max(total_quant[2,:3]/width),np.max((data+de)/width)))
handles,labels=ax[0].get_legend_handles_labels();fig.legend([handles[2],handles[0],handles[1]],[labels[2],labels[0],labels[1]],loc='upper center',bbox_to_anchor=(.53,.842),ncol=3,frameon=False,fontsize=11)
fig.savefig(p/'SHM_Data_MCeff_2685.pdf');fig.savefig(p/'SHM_Data_MCeff_2685.png',dpi=180);plt.close(fig)
