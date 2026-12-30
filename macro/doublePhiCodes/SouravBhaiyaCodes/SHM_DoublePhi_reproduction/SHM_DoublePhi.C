// Reproduce the common Levy-Tsallis fit and SHM four-kaon response folding.
// ROOT: root -l -b -q 'SHM_DoublePhi.C("input","output")'
// Standalone: g++ -O2 -std=c++17 -DSHM_STANDALONE SHM_DoublePhi.C -o shm
//             ./shm input output
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifndef SHM_STANDALONE
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TGraphAsymmErrors.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TPad.h>
#endif

namespace shm {
using Vec = std::vector<double>;
using Mat = std::vector<Vec>;
const double M=2.685, pi=3.14159265358979323846;
const std::array<double,2> mass{1.01946,1.67245};
const std::array<double,3> lo{9,10,12}, hi{10,12,100};

double sum(const Vec& v) { return std::accumulate(v.begin(),v.end(),0.); }
Mat zeros(size_t n,size_t m) { return Mat(n,Vec(m,0.)); }
Mat read(const std::string& name) {
  std::ifstream f(name); if(!f) throw std::runtime_error("Cannot open "+name);
  std::string line,field; std::getline(f,line); Mat a;
  while(std::getline(f,line)) { if(line.empty()) continue; std::stringstream ss(line); Vec row;
    while(std::getline(ss,field,',')) row.push_back(std::stod(field));
    if(!row.empty()) a.push_back(row);
  }
  if(a.empty()) throw std::runtime_error("Empty file: "+name);
  return a;
}
std::ofstream file(const std::string& path,const std::string& header) {
  std::ofstream f(path); if(!f) throw std::runtime_error("Cannot write "+path);
  f<<std::setprecision(16)<<header<<"\n"; return f;
}
void row(std::ostream& f,const Vec& v) {
  for(size_t i=0;i<v.size();++i) {if(i) f<<',';f<<v[i];} f<<'\n';
}
Vec solve(Mat a,Vec b) {
  size_t n=b.size();
  for(size_t i=0;i<n;++i) {
    size_t p=i; for(size_t j=i+1;j<n;++j) if(std::abs(a[j][i])>std::abs(a[p][i])) p=j;
    if(std::abs(a[p][i])<1e-20) throw std::runtime_error("Singular matrix");
    std::swap(a[i],a[p]);std::swap(b[i],b[p]); double d=a[i][i];
    for(size_t j=i;j<n;++j) { a[i][j]/=d; }
    b[i]/=d;
    for(size_t j=0;j<n;++j) if(j!=i){double t=a[j][i];for(size_t k=i;k<n;++k)a[j][k]-=t*a[i][k];b[j]-=t*b[i];}
  }
  return b;
}
Mat inverse(const Mat& a) {
  size_t n=a.size();Mat r=zeros(n,n);for(size_t j=0;j<n;++j){Vec e(n);e[j]=1.;auto v=solve(a,e);for(size_t i=0;i<n;++i)r[i][j]=v[i];}return r;
}
Mat chol(const Mat& a) {
  size_t n=a.size();Mat l=zeros(n,n);for(size_t i=0;i<n;++i)for(size_t j=0;j<=i;++j){
    double x=a[i][j];for(size_t k=0;k<j;++k)x-=l[i][k]*l[j][k];
    if(i==j){if(x<=0.)throw std::runtime_error("Non-positive covariance");l[i][j]=std::sqrt(x);}else l[i][j]=x/l[j][j];
  }return l;
}
double tail(double pt,double m,double T,double n) {
  const double a=n*T, u=1+(std::hypot(pt,m)-m)/a;
  return a*a*std::pow(u,2-n)/(n-2)+a*(m-a)*std::pow(u,1-n)/(n-1);
}
double shape(double pt,double m,double T,double n) {
  return pt*std::pow(1+(std::hypot(pt,m)-m)/(n*T),-n);
}
double avg(double a,double b,double m,double T,double n) {return (tail(a,m,T,n)-tail(b,m,T,n))/(b-a);}
double frac(double a,double b,double T,double n) {return (tail(a,M,T,n)-tail(b,M,T,n))/tail(0,M,T,n);}
struct Point {int species;double l,h,y,e;};
struct Fit {Vec p;Mat cov;double chi2;int ndf;};
Vec residual(const std::vector<Point>& d,const Vec& p) {
  Vec r;for(const auto& v:d)r.push_back((std::exp(p.at(2+v.species))*avg(v.l,v.h,mass[v.species],p[0],p[1])-v.y)/v.e);return r;
}
double norm2(const Vec& a){return std::inner_product(a.begin(),a.end(),a.begin(),0.);}
void derivatives(const std::vector<Point>& d,const Vec& p,Mat& H,Vec& g) {
  Vec r=residual(d,p);size_t n=p.size();Mat J=zeros(r.size(),n);
  for(size_t j=0;j<n;++j){double h=1e-5*std::max(1.,std::abs(p[j]));Vec a=p,b=p;a[j]+=h;b[j]-=h;auto u=residual(d,a),v=residual(d,b);for(size_t i=0;i<r.size();++i)J[i][j]=(u[i]-v[i])/(2*h);}
  H=zeros(n,n);g=Vec(n);
  for(size_t i=0;i<r.size();++i)for(size_t j=0;j<n;++j){g[j]+=J[i][j]*r[i];for(size_t k=0;k<n;++k)H[j][k]+=J[i][j]*J[i][k];}
}
Fit fit(const std::vector<Point>& d) {
  Vec p{.4,9.,-3.,-3.};double lam=1e-3,c=norm2(residual(d,p));bool converged=false;Mat h;Vec g;
  for(int it=0;it<1000;++it){derivatives(d,p,h,g);Mat damp=h;for(size_t j=0;j<p.size();++j)damp[j][j]+=lam*h[j][j];
    Vec rhs=g;for(auto& v:rhs)v=-v;Vec step=solve(damp,rhs),q=p;for(size_t j=0;j<p.size();++j)q[j]+=step[j];
    if(q[0]<=.03||q[0]>=2||q[1]<=2.001||q[1]>=100||std::abs(q[2])>30||std::abs(q[3])>30){lam*=10;continue;}
    double cc=norm2(residual(d,q));
    if(cc<c){double delta=c-cc;p=q;c=cc;lam=std::max(1e-12,lam/3);if(delta<1e-12||norm2(step)<1e-16){converged=true;break;}}
    else {if(norm2(step)<1e-16){converged=true;break;}lam*=10;}
    if(lam>1e16)break;
  }
  if(!converged) { throw std::runtime_error("Common fit failed to converge"); }
  derivatives(d,p,h,g);
  return {p,inverse(h),c,static_cast<int>(d.size()-p.size())};
}
double quantile(Vec& a,double q){std::sort(a.begin(),a.end());double t=q*(a.size()-1);size_t i=static_cast<size_t>(t),j=std::min(i+1,a.size()-1);return a[i]+(t-i)*(a[j]-a[i]);}
Vec qtile(Vec a){return {quantile(a,.16),quantile(a,.5),quantile(a,.84)};}
struct Response {Vec a,b,ng,raw;Mat R,prob;};
Response response(const std::string& in) {
  auto g=read(in+"/mc_generated.csv"),r=read(in+"/mc_response.csv");Response x;size_t n=g.size();x.R=zeros(n,n);x.prob=zeros(n,3);x.raw=Vec(n);
  for(auto& v:g){x.a.push_back(v.at(0));x.b.push_back(v.at(1));x.ng.push_back(v.at(2));}
  for(auto& v:r){auto i=static_cast<size_t>(v.at(0)),j=static_cast<size_t>(v.at(1));x.R.at(i).at(j)+=v.at(2);}
  for(size_t i=0;i<n;++i){x.raw[i]=sum(x.R[i]);if(x.raw[i]>x.ng[i])throw std::runtime_error("Invalid response");
    if(x.ng[i]<=0) { continue; }
    for(size_t j=0;j<n;++j)for(size_t k=0;k<3;++k)if(x.a[j]>=lo[k]&&x.b[j]<=hi[k])x.prob[i][k]+=x.R[i][j]/x.ng[i];
  }
  return x;
}
Vec predict(const Response& x,double T,double n,double norm) {
  Vec y(3);for(size_t i=0;i<x.ng.size();++i){double w=norm*frac(x.a[i],x.b[i],T,n);for(size_t j=0;j<3;++j)y[j]+=w*x.prob[i][j];}return y;
}
Vec randomVector(const Mat& L,std::mt19937_64& rng,std::normal_distribution<double>& normal) {
  Vec z(L.size()),r(L.size());for(auto& v:z)v=normal(rng);for(size_t i=0;i<z.size();++i)for(size_t j=0;j<=i;++j)r[i]+=L[i][j]*z[j];return r;
}
void run(const std::string& in,const std::string& out,int nDraw) {
  if(nDraw<100)throw std::runtime_error("Use at least 100 draws");
  std::filesystem::create_directories(out);
  Vec data,dataErr;
  auto dr=read(in+"/data_signal_yields.csv");
  if(dr.size()!=3)throw std::runtime_error("Expected three data intervals");
  for(size_t j=0;j<3;++j){if(dr[j].at(0)!=lo[j]||dr[j].at(1)!=hi[j])throw std::runtime_error("Data interval mismatch");data.push_back(dr[j].at(2));dataErr.push_back(dr[j].at(3));}
  std::vector<Point> points;for(int k=0;k<2;++k)for(auto& v:read(in+(k==0?"/phi_digitized.csv":"/omega_digitized.csv")))points.push_back({k,v.at(0),v.at(1),v.at(2),v.at(3)});
  auto f=fit(points);const double T=f.p[0],n=f.p[1],gamma=1-.25*std::exp(-7.1/59.),g4=std::pow(gamma,4);
  auto fp=file(out+"/fit_parameters.csv","T_GeV,T_error,n,n_error,lnC_phi,lnC_omega,chi2,ndf");row(fp,{T,std::sqrt(f.cov[0][0]),n,std::sqrt(f.cov[1][1]),f.p[2],f.p[3],f.chi2,double(f.ndf)});
  auto fc=file(out+"/fit_covariance.csv","T,n,lnC_phi,lnC_omega");for(auto& v:f.cov)row(fc,v);
  auto pf=file(out+"/phi_fit_points.csv","pt_low,pt_high,data,error,fit,ratio"),of=file(out+"/omega_fit_points.csv","pt_low,pt_high,data,error,fit,ratio");
  for(auto& p:points){double v=std::exp(f.p[2+p.species])*avg(p.l,p.h,mass[p.species],T,n);row(p.species==0?pf:of,{p.l,p.h,p.y,p.e,v,p.y/v});}
  const double Tch=(176-2.6*std::log(7.1))/1000.,vol=2.4*7.1,hbar=.19732698;
  const double density=5*vol*M*M*Tch*std::cyl_bessel_k(2.,M/Tch)/(2*pi*pi*std::pow(hbar,3));
  const double norm=28*65.8*1e9*density*1.6*.49*.49;
  auto xf=response(in);auto y=predict(xf,T,n,norm);size_t N=xf.ng.size();
  Mat mc=zeros(3,3);Vec gen(3),weightedRec(N),rec(N),source(N);
  auto eff=file(out+"/efficiency.csv","pt_low,pt_high,Ngen,Nrec,eff,stat");
  for(size_t i=0;i<N;++i){source[i]=frac(xf.a[i],xf.b[i],T,n);double w=norm*source[i];
    if(xf.ng[i]<=0) { continue; }
    double e=xf.raw[i]/xf.ng[i];row(eff,{xf.a[i],xf.b[i],xf.ng[i],xf.raw[i],e,std::sqrt(e*(1-e)/xf.ng[i])});
    for(size_t j=0;j<3;++j)for(size_t k=0;k<3;++k)mc[j][k]+=w*w*((j==k?xf.prob[i][j]:0)-xf.prob[i][j]*xf.prob[i][k])/xf.ng[i];
    for(size_t j=0;j<N;++j){rec[j]+=xf.R[i][j];weightedRec[j]+=source[i]*xf.R[i][j]/xf.ng[i];}
  }
  auto wf=file(out+"/weighted_spectra.csv","pt_low,pt_high,gen_unweighted,rec_unweighted,gen_weighted,rec_weighted");
  for(size_t i=0;i<N;++i){double width=xf.b[i]-xf.a[i];row(wf,{xf.a[i],xf.b[i],xf.ng[i]/sum(xf.ng)/width,rec[i]/sum(xf.ng)/width,xf.ng[i]>0?source[i]/width:0,weightedRec[i]/width});}
  auto ec=file(out+"/efficiency_intervals.csv","pt_low,pt_high,raw_eff,raw_stat,weighted_eff,weighted_stat,effective_rec_eff");
  for(size_t j=0;j<3;++j){gen[j]=norm*frac(lo[j],hi[j],T,n);double gg=0,rr=0,ws=0,we=0,var=0;
    for(size_t i=0;i<N;++i)if(xf.a[i]>=lo[j]&&xf.b[i]<=hi[j]&&xf.ng[i]>0){double e=xf.raw[i]/xf.ng[i],w=source[i];gg+=xf.ng[i];rr+=xf.raw[i];ws+=w;we+=w*e;var+=w*w*e*(1-e)/xf.ng[i];}
    double e=rr/gg;row(ec,{lo[j],hi[j],e,std::sqrt(e*(1-e)/gg),we/ws,std::sqrt(var)/ws,y[j]/gen[j]});
  }
  auto mcf=file(out+"/mc_covariance.csv","bin9_10,bin10_12,bin12_100");for(auto& v:mc)row(mcf,v);
  Mat l=chol({{f.cov[0][0],f.cov[0][1]},{f.cov[1][0],f.cov[1][1]}}),lm=chol(mc);
  std::mt19937_64 rng(2685);std::normal_distribution<double> normal;std::vector<Vec> par;Mat sampled(4),joint(4);
  while(static_cast<int>(par.size())<nDraw){auto d=randomVector(l,rng,normal);double td=T+d[0],nd=n+d[1];if(td<=0||nd<=2)continue;par.push_back({td,nd});
    auto v=predict(xf,td,nd,norm),noise=randomVector(lm,rng,normal);for(size_t j=0;j<3;++j){sampled[j].push_back(v[j]);joint[j].push_back(v[j]+noise[j]);}sampled[3].push_back(sum(v));joint[3].push_back(sum(v)+sum(noise));
  }
  auto outy=file(out+"/yield_comparison.csv","pt_low,pt_high,data,data_error,gamma1,gamma1_q16,gamma1_q84,gammaFinite,gammaFinite_q16,gammaFinite_q84,mc_error,spectrum_q16,spectrum_q84,effective_eff");
  for(size_t j=0;j<4;++j){bool all=j==3;auto qt=qtile(joint[j]),qs=qtile(sampled[j]);double central=all?sum(y):y[j],mcv=0;if(all){for(auto& v:mc)mcv+=sum(v);}else mcv=mc[j][j];
    row(outy,{all?9:lo[j],all?100:hi[j],all?sum(data):data[j],all?std::sqrt(norm2(dataErr)):dataErr[j],central,qt[0],qt[2],central*g4,qt[0]*g4,qt[2]*g4,std::sqrt(mcv),qs[0],qs[2],central/(all?sum(gen):gen[j])});
    std::cout<<(all?"9-100":std::to_string(lo[j])+"-"+std::to_string(hi[j]))<<": "<<central<<" -"<<central-qt[0]<<" +"<<qt[2]-central<<" ; finite "<<central*g4<<'\n';
  }
  auto ps=file(out+"/predicted_spectrum.csv","pt,gamma1,gamma1_q16,gamma1_q84,gammaFinite,gammaFinite_q16,gammaFinite_q84");
  for(int j=0;j<350;++j){double pt=.04+(50.-.04)*j/349.,F=density*shape(pt,M,T,n)/tail(0,M,T,n);Vec v;v.reserve(par.size());
    for(auto& k:par)v.push_back(density*shape(pt,M,k[0],k[1])/tail(0,M,k[0],k[1]));
    auto q=qtile(std::move(v));row(ps,{pt,F,q[0],q[2],g4*F,g4*q[0],g4*q[2]});
  }
  auto th=file(out+"/thermal_parameters.csv","mass,J,Tch_GeV,V_fm3,gamma_s,dNdy_gamma1,dNdy_gammaFinite,lumi_pb,inelgt0_mb,dy,BR_X,BR_phi");
  row(th,{M,2,Tch,vol,gamma,density,density*g4,28,65.8,1.6,1,.49});
  std::cout<<std::setprecision(10)<<"T="<<T<<" n="<<n<<" chi2/ndf="<<f.chi2<<"/"<<f.ndf<<" MC="<<sum(xf.ng)<<","<<sum(xf.raw)<<" gamma="<<gamma<<"\n";
}
#ifndef SHM_STANDALONE
void plots(const std::string& out) {
  gStyle->SetOptStat(0);gStyle->SetPadTickX(1);gStyle->SetPadTickY(1);
  TFile f((out+"/SHM_outputs.root").c_str(),"RECREATE");
  TCanvas c("cFit","spectral fit",1100,550); c.Divide(2,1);
  std::array<TGraphErrors,2> gd;std::array<TGraph,2> gf;
  for(int k=0;k<2;++k){auto a=read(out+(k==0?"/phi_fit_points.csv":"/omega_fit_points.csv"));c.cd(k+1)->SetLogy();for(size_t i=0;i<a.size();++i){auto& v=a[i];double pt=(v[0]+v[1])/2;gd[k].SetPoint(i,pt,v[2]);gd[k].SetPointError(i,(v[1]-v[0])/2,v[3]);gf[k].SetPoint(i,pt,v[4]);}
    gd[k].SetName(k==0?"phi_data":"omega_data");gf[k].SetName(k==0?"phi_fit":"omega_fit");
    gd[k].SetTitle(k==0?"#phi INEL>0;p_{T} (GeV/c);1/N_{ev} d^{2}N/(dp_{T}dy)":"#Omega^{-}+#bar{#Omega}^{+};p_{T} (GeV/c);1/N_{ev} d^{2}N/(dp_{T}dy)");gd[k].SetMarkerStyle(20);gd[k].Draw("AP");gf[k].SetLineColor(kBlue+1);gf[k].Draw("L SAME");gd[k].Write();gf[k].Write();}
  c.SaveAs((out+"/common_fit.pdf").c_str());c.Write();
  TCanvas e("cEff","efficiency",750,600);auto ae=read(out+"/efficiency.csv");TGraphErrors ge;for(size_t i=0;i<ae.size();++i){auto& v=ae[i];ge.SetPoint(i,(v[0]+v[1])/2,100*v[4]);ge.SetPointError(i,(v[1]-v[0])/2,100*v[5]);}ge.SetName("efficiency");ge.SetTitle(";p_{T}^{gen} (GeV/c);A #times #varepsilon (%)");ge.SetMarkerStyle(20);ge.Draw("AP");e.SaveAs((out+"/efficiency.pdf").c_str());ge.Write();e.Write();
  TCanvas s("cSpectrum","predicted spectrum",800,600);s.SetLogy();auto a=read(out+"/predicted_spectrum.csv");TGraphAsymmErrors s1,s2;for(size_t i=0;i<a.size();++i){auto& v=a[i];s1.SetPoint(i,v[0],v[1]);s1.SetPointError(i,0,0,v[1]-v[2],v[3]-v[1]);s2.SetPoint(i,v[0],v[4]);s2.SetPointError(i,0,0,v[4]-v[5],v[6]-v[4]);}
  s1.SetName("gamma1_spectrum");s2.SetName("finite_gamma_spectrum");s1.SetTitle(";p_{T} (GeV/c);d^{2}N/(dp_{T}dy)");s1.SetFillColorAlpha(kBlue,.2);s2.SetFillColorAlpha(kRed,.2);s1.SetLineColor(kBlue);s2.SetLineColor(kRed);s1.Draw("A3L");s2.Draw("3L SAME");TLegend l(.57,.72,.88,.88);l.AddEntry(&s1,"#gamma_{s}=1","lf");l.AddEntry(&s2,"#gamma_{s}=0.7783","lf");l.Draw();s.SaveAs((out+"/predicted_spectrum.pdf").c_str());s1.Write();s2.Write();s.Write();
  TCanvas w("cWeights","weighted spectra",1100,550);w.Divide(2,1);auto v=read(out+"/weighted_spectra.csv");std::array<TGraph,4> wg;for(int k=0;k<2;++k){w.cd(k+1)->SetLogy();for(size_t i=0;i<v.size();++i){double center=(v[i][0]+v[i][1])/2;for(int j=0;j<2;++j)wg[2*k+j].SetPoint(i,center,v[i][2+2*k+j]);}wg[2*k].SetTitle(k==0?"Unweighted;p_{T} (GeV/c);(1/N_{gen}) dN/dp_{T}":"Weighted;p_{T} (GeV/c);(1/N_{gen}) dN/dp_{T}");wg[2*k].SetLineColor(kBlue);wg[2*k+1].SetLineColor(kRed);wg[2*k].Draw("AL");wg[2*k+1].Draw("L SAME");}w.SaveAs((out+"/weighted_spectra.pdf").c_str());w.Write();
  TCanvas yy("cYields","reconstructed yields",1100,550);yy.Divide(2,1);auto b=read(out+"/yield_comparison.csv");std::array<TMultiGraph,2> mg;
  for(int k=0;k<2;++k){yy.cd(k+1);if(k)gPad->SetLogy();for(int j=0;j<3;++j){auto* q=new TGraphAsymmErrors;for(size_t i=0;i<3;++i){auto& v=b[i];double scale=k?v[1]-v[0]:1.;double val=j==0?v[2]:j==1?v[4]:v[7],down=j==0?v[3]:j==1?v[4]-v[5]:v[7]-v[8],up=j==0?v[3]:j==1?v[6]-v[4]:v[9]-v[7];q->SetPoint(i,i+1+(j-1)*.17,val/scale);q->SetPointError(i,0,0,down/scale,up/scale);}q->SetMarkerStyle(j==0?20:25);q->SetMarkerColor(j==0?kBlack:j==1?kBlue:kRed);q->SetLineColor(q->GetMarkerColor());mg[k].Add(q,"P");}mg[k].SetTitle(k==0?";p_{T} bin;Reconstructed count":";p_{T} bin;N/#Delta p_{T}");mg[k].Draw("A");for(int i=1;i<=3;++i)mg[k].GetXaxis()->SetBinLabel(mg[k].GetXaxis()->FindBin(i),i==1?"9-10":i==2?"10-12":"12-100");}
  yy.SaveAs((out+"/yield_comparison.pdf").c_str());yy.Write();f.Close();yy.Clear();w.Clear();s.Clear();e.Clear();c.Clear();
}
#endif
} // namespace shm
void SHM_DoublePhi(const char* input="input",const char* output="output",int draws=100000) {
  shm::run(input,output,draws);
#ifndef SHM_STANDALONE
  shm::plots(output);
#endif
}
#ifdef SHM_STANDALONE
int main(int argc,char** argv) {try{SHM_DoublePhi(argc>1?argv[1]:"input",argc>2?argv[2]:"output",argc>3?std::stoi(argv[3]):100000);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
#endif
