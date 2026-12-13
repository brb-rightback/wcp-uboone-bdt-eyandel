// The blockwise result of measurements unfolded separately (wiener_example): the rotations (covRotation) and additional
// smearing matrices (Ac) of the measurements put block diagonally, the unfolded spectrum covRotation * hmeas and every
// covariance component of wiener.root (convert_wiener_blockwise) rotated to the truth bins, covRotation * cov * covRotation^T:
// the uncertainties of each measurement and the covariance between them. Based on print_xs_sim.C (wcp-uboone-bdt-eyandel/blockwise),
// with the blocks, bin names and components read from the files instead of hard coded.
//
//   ./print_xs_blockwise -i<input list> -o<output file>
//
// input list (lines starting with # are comments):
//   full <wiener.root>                                    every measurement (convert_wiener_blockwise)
//   meas <output k file> <xs_real_bin.txt> [<truth merge_xs.root>]   each measurement, in the order of the blocks: the output
//                                                         of wiener_example, its truth bin names and, optionally, the merge_xs.root
//                                                         of the true signal of a fake-data sample (closure: unfolded vs Ac * truth)
//
// Units: the cross sections are those of vec_signal of merge_xs.root, i.e. flux averaged, per argon, 1e-36 cm^2 and differential
// in the bin widths (the flux constants of xs_real_bin.txt, at the data POT), nothing is rescaled here.
//
// Printed: every truth bin (name, unfolded cross section, total and fractional uncertainty of every component, Ac * model and,
// with a truth, Ac * truth); chi2 of Ac * model and Ac * truth against the unfolded result, per measurement, per group of bins
// of a measurement (0p, Np, ... from the bin names) and for every measurement together (the full covariance).
// Output file: unf (the unfolded spectrum, all blocks), cov_<component> and cov_tot (rotated), cor_tot, smear (Ac), covRotation,
// model and Ac_model (and truth, Ac_truth), vec_block_true; per measurement hunf_<k> (total uncertainty as the errors, bin names
// as labels) and hAc_model_<k> (hAc_truth_<k>).

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <algorithm>

#include "WCPLEEANA/cmd_options.h"

#include "TROOT.h"
#include "TMath.h"
#include "TFile.h"
#include "TKey.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TVectorD.h"
#include "TMatrixD.h"
#include "TDecompSVD.h"

using namespace std;

void histo_to_matrix(const TH2D* histo, TMatrixD& mat)
{
  for (Int_t i=0; i<histo->GetNbinsX(); i++){
    for (Int_t j=0; j<histo->GetNbinsY(); j++){
      mat(i, j) = histo->GetBinContent(i+1, j+1);
    }
  }
}

// chi2 = d^T V^-1 d of the bins idx (pseudo-inverse: singular values below 1e-12 of the largest dropped)
double chi2(const TVectorD& d, const TMatrixD& V, const std::vector<int>& idx){
  int n = idx.size();
  if (n == 0) return 0;
  TMatrixD Vs(n, n);
  TVectorD ds(n);
  for (int i=0;i!=n;i++){
    ds(i) = d(idx.at(i));
    for (int j=0;j!=n;j++) Vs(i,j) = V(idx.at(i), idx.at(j));
  }
  TDecompSVD svd(Vs);
  TMatrixD U = svd.GetU();
  TMatrixD Vv = svd.GetV();
  TVectorD sig = svd.GetSig();
  double smax = sig.GetNrows() ? sig(0) : 0;
  double val = 0;
  for (int k=0;k!=sig.GetNrows();k++){
    if (sig(k) <= 1e-12*smax) continue;
    double a = 0, b = 0;
    for (int i=0;i!=n;i++){
      a += U(i,k) * ds(i);
      b += Vv(i,k) * ds(i);
    }
    val += a*b/sig(k);
  }
  return val;
}

// the truth bin names of an xs_real_bin.txt (bin, cut_file, name, constant, pot_err, target_err; ends with -1)
std::vector<TString> read_bin_names(TString filename){
  std::vector<TString> names;
  std::ifstream infile(filename);
  std::string line;
  while(std::getline(infile, line)){
    std::istringstream ss(line);
    std::vector<std::string> t;
    std::string tok;
    while(ss >> tok) t.push_back(tok);
    if (t.size() < 3 || t[0][0] == '#') continue;
    if (t[0] == "-1") break;
    names.push_back(t[2].c_str());
  }
  return names;
}

// the group of a bin name: the token after "numuCC." (0p, Np, 1p, ...), else "all"
TString bin_group(TString name){
  if (!name.BeginsWith("numuCC.")) return "all";
  TString rest = name(7, name.Length());
  Ssiz_t pos = rest.Index(".");
  return pos == kNPOS ? rest : TString(rest(0, pos));
}

int main( int argc, char** argv )
{
  TString input_filename = "./blockwise_print.txt";
  TString output_filename = "./results.root";

  if (argc < 2){
    std::cout << "./print_xs_blockwise -i[input list] -o[output file]" << std::endl;
    return 1;
  }
  argc = LEEana::join_option_values(argc, argv, 1); // also take "-x VALUE" for "-xVALUE"
  for (Int_t i=1;i!=argc;i++){
    switch(argv[i][1]){
    case 'i':
      input_filename = &argv[i][2];
      break;
    case 'o':
      output_filename = &argv[i][2];
      break;
    }
  }

  TString wiener_filename = "";
  std::vector<TString> output_files, real_bin_files, truth_files;
  std::ifstream infile(input_filename);
  if (!infile.good()){
    std::cout << "ERROR: cannot read " << input_filename << std::endl;
    return 1;
  }
  std::string line;
  while(std::getline(infile, line)){
    std::istringstream ss(line);
    std::vector<std::string> t;
    std::string tok;
    while(ss >> tok) t.push_back(tok);
    if (t.empty() || t[0][0] == '#') continue;
    if (t[0] == "full" && t.size() == 2) wiener_filename = t[1];
    else if (t[0] == "meas" && (t.size() == 3 || t.size() == 4)){
      output_files.push_back(t[1]);
      real_bin_files.push_back(t[2]);
      truth_files.push_back(t.size() == 4 ? t[3] : "");
    }else{
      std::cout << "ERROR: cannot read the line \"" << line << "\" of " << input_filename << std::endl;
      return 1;
    }
  }
  int n_xs = output_files.size();
  if (wiener_filename == "" || n_xs == 0){
    std::cout << "ERROR: " << input_filename << " needs a full line and at least one meas line" << std::endl;
    return 1;
  }

  // the rotations and Ac of every measurement
  std::vector<TMatrixD*> covRotation_lst;
  std::vector<TH2D*> smear_lst;
  std::vector<int> n_lst, m_lst;
  int n = 0;  // reco
  int m = 0;  // true
  for (int xs=0; xs<n_xs; xs++){
    TFile* file_output = new TFile(output_files.at(xs));
    TMatrixD *rot = (TMatrixD*)file_output->Get("covRotation");
    TH2D *sm = (TH2D*)file_output->Get("smear");
    if (rot == 0 || sm == 0){
      std::cout << "ERROR: no covRotation or smear in " << output_files.at(xs) << std::endl;
      return 1;
    }
    covRotation_lst.push_back(rot);
    smear_lst.push_back(sm);
    n_lst.push_back(rot->GetNcols());
    m_lst.push_back(rot->GetNrows());
    n += rot->GetNcols();
    m += rot->GetNrows();
  }

  TFile *file_wiener = new TFile(wiener_filename);
  TH1D *hmeas = (TH1D*)file_wiener->Get("full_hmeas");
  TH1D *htrue_signal = (TH1D*)file_wiener->Get("htrue_full_signal");
  if (hmeas == 0 || htrue_signal == 0 || hmeas->GetNbinsX() != n || htrue_signal->GetNbinsX() != m){
    std::cout << "ERROR: " << wiener_filename << ": full_hmeas / htrue_full_signal missing or not " << n << " / " << m
              << " bins (the sum of the blocks of the outputs)" << std::endl;
    return 1;
  }

  // block diagonal covRotation and Ac
  TMatrixD covRotation(m,n);
  TMatrixD smear(m,m);
  covRotation.Zero();
  smear.Zero();
  std::vector<int> index_m, index_n;
  int indexm = 0, indexn = 0;
  for (int xs=0; xs<n_xs; xs++){
    index_m.push_back(indexm);
    index_n.push_back(indexn);
    for (int i=0; i<m_lst.at(xs); i++){
      for (int j=0; j<n_lst.at(xs); j++) covRotation(i+indexm,j+indexn) = (*covRotation_lst.at(xs))(i,j);
      for (int j=0; j<m_lst.at(xs); j++) smear(i+indexm,j+indexm) = smear_lst.at(xs)->GetBinContent(i+1,j+1);
    }
    indexn += n_lst.at(xs);
    indexm += m_lst.at(xs);
  }
  TMatrixD covRotation_t(TMatrixD::kTransposed, covRotation);

  TVectorD meas(n), model(m);
  for (int i=0; i<n; i++) meas(i) = hmeas->GetBinContent(i+1);
  for (int i=0; i<m; i++) model(i) = htrue_signal->GetBinContent(i+1);
  TVectorD unf = covRotation*meas;
  TVectorD Ac_model = smear*model;

  // every covariance component of wiener.root (hcov_full_<component>), rotated
  std::vector<TString> comp_names;
  std::map<TString, TMatrixD> map_comp_rot;
  TIter next(file_wiener->GetListOfKeys());
  TKey *key;
  while ((key = (TKey*)next())){
    TString name = key->GetName();
    if (!name.BeginsWith("hcov_full_")) continue;
    TString comp = name(10, name.Length());
    if (std::find(comp_names.begin(), comp_names.end(), comp) != comp_names.end()) continue;
    TH2D *h = (TH2D*)file_wiener->Get(name);
    TMatrixD mat(n,n);
    histo_to_matrix(h, mat);
    map_comp_rot[comp].ResizeTo(m,m);
    map_comp_rot[comp] = covRotation * mat * covRotation_t;
    comp_names.push_back(comp);
  }
  if (map_comp_rot.find("tot") == map_comp_rot.end()){
    std::cout << "ERROR: no hcov_full_tot in " << wiener_filename << std::endl;
    return 1;
  }
  TMatrixD& cov_tot = map_comp_rot["tot"];

  // the truth of a fake-data sample (vec_signal of its merge_xs.root), if every measurement has one
  bool flag_truth = true;
  TVectorD truth(m);
  for (int xs=0; xs<n_xs; xs++){
    if (truth_files.at(xs) == ""){ flag_truth = false; continue; }
    TFile tfile(truth_files.at(xs));
    TVectorD *vec = (TVectorD*)tfile.Get("vec_signal");
    if (vec == 0 || vec->GetNrows() != m_lst.at(xs)){
      std::cout << "ERROR: no vec_signal with " << m_lst.at(xs) << " bins in " << truth_files.at(xs) << std::endl;
      return 1;
    }
    for (int i=0; i<m_lst.at(xs); i++) truth(index_m.at(xs)+i) = (*vec)(i);
  }
  TVectorD Ac_truth = smear*truth;

  // bin names and groups
  std::vector<TString> bin_names(m);
  for (int xs=0; xs<n_xs; xs++){
    std::vector<TString> names = read_bin_names(real_bin_files.at(xs));
    if ((int)names.size() != m_lst.at(xs)){
      std::cout << "ERROR: " << real_bin_files.at(xs) << " has " << names.size() << " bins, the unfolding " << m_lst.at(xs) << std::endl;
      return 1;
    }
    for (int i=0; i<m_lst.at(xs); i++) bin_names.at(index_m.at(xs)+i) = names.at(i);
  }

  // print every bin
  std::cout << "Unfolded cross sections [1e-36 cm^2 / Ar / bin width], fractional uncertainties" << std::endl;
  std::cout << "block bin name unf tot_err";
  for (size_t c=0; c!=comp_names.size(); c++) if (comp_names.at(c) != "tot") std::cout << " " << comp_names.at(c);
  std::cout << " Ac_model" << (flag_truth ? " Ac_truth" : "") << std::endl;
  for (int xs=0; xs<n_xs; xs++){
    for (int i=0; i<m_lst.at(xs); i++){
      int ii = index_m.at(xs)+i;
      double content = unf(ii);
      std::cout << xs+1 << " " << i+1 << " " << bin_names.at(ii) << " " << content << " " << TMath::Sqrt(cov_tot(ii,ii));
      for (size_t c=0; c!=comp_names.size(); c++){
        if (comp_names.at(c) == "tot") continue;
        double v = map_comp_rot[comp_names.at(c)](ii,ii);
        std::cout << " " << (content != 0 ? TMath::Sqrt(TMath::Abs(v))/TMath::Abs(content) : 0);
      }
      std::cout << " " << Ac_model(ii);
      if (flag_truth) std::cout << " " << Ac_truth(ii);
      std::cout << std::endl;
    }
  }

  // chi2 per measurement, per group of bins and for every measurement together
  TVectorD d_model = unf - Ac_model;
  TVectorD d_truth = unf - Ac_truth;
  std::cout << std::endl << "chi2 / ndf against the unfolded result (total rotated covariance)" << std::endl;
  std::vector<int> all;
  std::map<TString, std::vector<int> > all_groups;
  for (int xs=0; xs<n_xs; xs++){
    std::vector<int> idx;
    std::map<TString, std::vector<int> > groups;
    for (int i=0; i<m_lst.at(xs); i++){
      int ii = index_m.at(xs)+i;
      idx.push_back(ii);
      all.push_back(ii);
      groups[bin_group(bin_names.at(ii))].push_back(ii);
      all_groups[bin_group(bin_names.at(ii))].push_back(ii);
    }
    std::cout << "  measurement " << xs+1 << " (" << output_files.at(xs) << "): Ac*model " << chi2(d_model, cov_tot, idx) << " / " << idx.size();
    if (flag_truth) std::cout << ", Ac*truth " << chi2(d_truth, cov_tot, idx) << " / " << idx.size();
    std::cout << std::endl;
    if (groups.size() > 1){
      for (auto it = groups.begin(); it != groups.end(); it++){
        std::cout << "    " << it->first << ": Ac*model " << chi2(d_model, cov_tot, it->second) << " / " << it->second.size();
        if (flag_truth) std::cout << ", Ac*truth " << chi2(d_truth, cov_tot, it->second) << " / " << it->second.size();
        std::cout << std::endl;
      }
    }
  }
  if (n_xs > 1){
    std::cout << "  all measurements: Ac*model " << chi2(d_model, cov_tot, all) << " / " << all.size();
    if (flag_truth) std::cout << ", Ac*truth " << chi2(d_truth, cov_tot, all) << " / " << all.size();
    std::cout << std::endl;
    if (all_groups.size() > 1){
      for (auto it = all_groups.begin(); it != all_groups.end(); it++){
        std::cout << "    " << it->first << ", all measurements: Ac*model " << chi2(d_model, cov_tot, it->second) << " / " << it->second.size();
        if (flag_truth) std::cout << ", Ac*truth " << chi2(d_truth, cov_tot, it->second) << " / " << it->second.size();
        std::cout << std::endl;
      }
    }
  }

  // correlation matrix
  TMatrixD cor_tot(m,m);
  for (int i=0; i<m; i++){
    for (int j=0; j<m; j++){
      double ii = cov_tot(i,i), jj = cov_tot(j,j);
      cor_tot(i,j) = (ii > 0 && jj > 0) ? cov_tot(i,j)/TMath::Sqrt(ii*jj) : 0;
    }
  }

  TFile *outfile = new TFile(output_filename, "RECREATE");
  unf.Write("unf");
  model.Write("model");
  Ac_model.Write("Ac_model");
  if (flag_truth){
    truth.Write("truth");
    Ac_truth.Write("Ac_truth");
  }
  smear.Write("smear");
  covRotation.Write("covRotation");
  cor_tot.Write("cor_tot");
  for (size_t c=0; c!=comp_names.size(); c++) map_comp_rot[comp_names.at(c)].Write("cov_" + comp_names.at(c));
  TVectorD vec_block_true(n_xs);
  for (int xs=0; xs<n_xs; xs++){
    vec_block_true(xs) = m_lst.at(xs);
    int mm = m_lst.at(xs);
    TH1D *hunf = new TH1D(Form("hunf_%d", xs+1), Form("unfolded cross section, measurement %d", xs+1), mm, 0.5, mm+0.5);
    TH1D *hAc_model = new TH1D(Form("hAc_model_%d", xs+1), Form("Ac * model, measurement %d", xs+1), mm, 0.5, mm+0.5);
    TH1D *hAc_truth = flag_truth ? new TH1D(Form("hAc_truth_%d", xs+1), Form("Ac * truth, measurement %d", xs+1), mm, 0.5, mm+0.5) : 0;
    for (int i=0; i<mm; i++){
      int ii = index_m.at(xs)+i;
      hunf->SetBinContent(i+1, unf(ii));
      hunf->SetBinError(i+1, TMath::Sqrt(cov_tot(ii,ii)));
      hunf->GetXaxis()->SetBinLabel(i+1, bin_names.at(ii));
      hAc_model->SetBinContent(i+1, Ac_model(ii));
      if (hAc_truth) hAc_truth->SetBinContent(i+1, Ac_truth(ii));
    }
    hunf->Write();
    hAc_model->Write();
    if (hAc_truth) hAc_truth->Write();
  }
  vec_block_true.Write("vec_block_true");
  outfile->Close();
  std::cout << std::endl << "saved " << output_filename << std::endl;
  return 0;
}
