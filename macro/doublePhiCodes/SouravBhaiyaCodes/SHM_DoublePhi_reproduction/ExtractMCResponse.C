// Optional ROOT extractor; the ZIP already contains the extracted input files.
// root -l -b -q 'ExtractMCResponse.C("AnalysisResults_MCstage2.root","input")'
#include <TFile.h>
#include <TH2.h>
#include <THnSparse.h>
#include <TAxis.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <string>
void ExtractMCResponse(const char* mc, const char* output="input", double mass=2.685)
{
  TFile f(mc,"READ");
  if(f.IsZombie()) throw std::runtime_error("Cannot open MC file");
  const std::string base="phimassshiftstudy/DoublePhi/Response/";
  auto* gen=dynamic_cast<TH2*>(f.Get((base+"hGen4KForResponse").c_str()));
  auto* h=dynamic_cast<THnSparse*>(f.Get((base+"Raw/hMassResponse").c_str()));
  auto* cc=dynamic_cast<THnSparse*>(f.Get((base+"Raw/hPhiMassCorrelation").c_str()));
  if(!gen||!h||!cc||h->GetNdimensions()<4||cc->GetNdimensions()<2)throw std::runtime_error("Missing or incompatible MC histograms");
  const int mb=gen->GetXaxis()->FindFixBin(mass),n=gen->GetYaxis()->GetNbins();
  if(mb<1||mb>gen->GetNbinsX()||h->GetAxis(0)->GetNbins()!=gen->GetNbinsX()||h->GetAxis(1)->GetNbins()!=n||h->GetAxis(3)->GetNbins()!=n)throw std::runtime_error("Incompatible response axes");
  // Verify the axes are identical before reusing the generated bin indices.
  for(int b=1;b<=n+1;++b)for(int k:{1,3})if(std::abs(h->GetAxis(k)->GetBinLowEdge(b)-gen->GetYaxis()->GetBinLowEdge(b))>1e-6)throw std::runtime_error("Momentum-axis mismatch");
  for(int b=1;b<=gen->GetNbinsX()+1;++b)if(std::abs(h->GetAxis(0)->GetBinLowEdge(b)-gen->GetXaxis()->GetBinLowEdge(b))>1e-6)throw std::runtime_error("Mass-axis mismatch");
  std::vector<std::vector<double>> R(n,std::vector<double>(n));
  std::vector<double> G(n);
  std::vector<int> coord(h->GetNdimensions());
  double total=0,selectedFlow=0;
  for(Long64_t k=0;k<h->GetNbins();++k){
    double v=h->GetBinContent(k,coord.data());total+=v;
    if(coord[0]!=mb)continue;
    if(coord[1]<1||coord[1]>n||coord[3]<1||coord[3]>n){selectedFlow+=v;continue;}
    R[coord[1]-1][coord[3]-1]+=v;
  }
  if(selectedFlow!=0)throw std::runtime_error("Selected mass bin contains momentum flow; inspect before using");
  std::filesystem::create_directories(output);
  std::ofstream gg(std::string(output)+"/mc_generated.csv"),rr(std::string(output)+"/mc_response.csv"),jj(std::string(output)+"/mc_extraction.json");
  if(!gg||!rr||!jj)throw std::runtime_error("Cannot write extracted response");
  gg<<std::setprecision(17)<<"pt_low,pt_high,Ngen\n";rr<<std::setprecision(17)<<"gen_bin,rec_bin,Nmatched\n";
  double num=0,den=0;
  for(int i=0;i<n;++i){
    G[i]=gen->GetBinContent(mb,i+1);den+=G[i];double r=std::accumulate(R[i].begin(),R[i].end(),0.);
    if(r>G[i])throw std::runtime_error("Matched yield exceeds generated yield");
    num+=r;gg<<gen->GetYaxis()->GetBinLowEdge(i+1)<<','<<gen->GetYaxis()->GetBinUpEdge(i+1)<<','<<G[i]<<'\n';
    for(int j=0;j<n;++j)rr<<i<<','<<j<<','<<R[i][j]<<'\n';
  }
  std::vector<int> c(cc->GetNdimensions());double circle=0;
  for(Long64_t k=0;k<cc->GetNbins();++k){double v=cc->GetBinContent(k,c.data());double a=cc->GetAxis(0)->GetBinCenter(c[0])-1.01946,b=cc->GetAxis(1)->GetBinCenter(c[1])-1.01946;if(std::hypot(a,b)<.005)circle+=v;}
  jj<<std::setprecision(17)<<"{\n  \"mass_window\": ["<<gen->GetXaxis()->GetBinLowEdge(mb)<<", "<<gen->GetXaxis()->GetBinUpEdge(mb)<<"],\n  \"mass\": "<<mass<<",\n  \"n_gen\": "<<den<<",\n  \"n_rec\": "<<num<<",\n  \"mass_circle_check\": "<<circle<<",\n  \"response_total\": "<<total<<"\n}\n";
  std::cout<<"Ngen = "<<den<<", Nrec = "<<num<<", circle QA = "<<circle<<", response total = "<<total<<'\n';
}
