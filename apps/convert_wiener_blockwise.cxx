// The inputs of the Wiener-SVD unfolding (wiener_example) of several measurements with their blockwise covariance: one
// wiener<k>.root per measurement (its block, unfolded separately) and wiener.root (every measurement, with the covariance
// between them). Based on convert_wiener_sim.C (wcp-uboone-bdt-eyandel/blockwise), with the channel layout read from each
// measurement's configuration instead of hard coded, and the systematics from an input list.
//
//   ./convert_wiener_blockwise -i<input list> [-o<output directory>]
//
// input list (lines starting with # are comments):
//   meas <work directory>             a measurement, in the order of the blocks: <dir>/merge_xs.root (merge_hist_xs -e1),
//                                     <dir>/mcstat/xs_tot.log (merge_hist_xs -e2), <dir>/configurations/cov_input.txt and xs_ch.txt
//   pred_stat <file>                  bootstrapped MC statistics of the blockwise configuration (stat_pred_cov_matrix, frac_full_cov_mat_0):
//                                     the correlation of the MC statistics between the measurements
//   data_stat <file>                  bootstrapped data statistics of the blockwise configuration (stat_cov_matrix, cov_mat_0): the
//                                     correlation of the data statistics between the measurements
//   frac <component> <file> <matrix>  a fractional covariance matrix in the bins of every measurement's histograms, one after the
//                                     other (make_cov_blockwise, or xf_cov_matrix / det_cov_matrix on the blockwise configuration);
//                                     rows with the same component are added
//   block <component> <k> <file> <matrix>  the fractional covariance matrix of measurement k (from 1) alone, e.g. the standard
//                                     output of xs_cov_matrix: no covariance between the measurements (a check of the blockwise one)
//   add <component>                   the additional (dirt) uncertainty of every merge_xs.root (cov_mat_add), its diagonal only
//
// Within a measurement the data and MC statistics are diagonal (CNP data variance, MC statistics of xs_tot.log), as
// convert_wiener_sim.C; between the measurements their bootstrapped correlations. The measured spectrum is the data minus every
// covariance channel that is not a signal channel of xs_ch.txt (background, dirt, EXT). Total = statistics + every component.
//
// output: wiener<k>.root (hmeas, hpred, htrue_signal, hR, hcov_tot, hcov_stat, hcov_mcstat, hcov_<component>) and wiener.root
// (full_hmeas, full_hpred, htrue_full_signal, hR_full, hcov_full_tot, hcov_full_stat, hcov_full_mcstat, hcov_full_<component>,
// vec_block_meas and vec_block_true: the bins of each block)

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <algorithm>

#include "WCPLEEANA/cmd_options.h"

#include "TROOT.h"
#include "TMath.h"
#include "TFile.h"
#include "TH1F.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TVectorD.h"
#include "TMatrixD.h"

using namespace std;

// one measurement: its histogram (covariance channel) and collapsed (observation channel) bins
struct Measurement {
  TString dir;
  int nbin_hist = 0;                 // histogram bins (every covariance channel, with its overflow bin)
  int nbin_meas = 0;                 // collapsed bins (every observation channel, with its overflow bin)
  int nbin_true = 0;                 // truth bins
  std::vector<int> covchs;           // covariance channels (increasing), their bins and whether they are signal
  std::map<int, int> covch_nbin;
  std::set<int> signal_covchs;
  std::vector<int> obschs;           // observation channels (increasing) and their bins
  std::map<int, int> obsch_nbin;
  TMatrixD* mat_collapse = 0;        // histogram bins x collapsed bins
  TMatrixD* mat_R = 0;               // histogram bins x truth bins
  TVectorD* vec_signal = 0;          // truth
  TMatrixD* cov_mat_add = 0;         // additional (dirt) covariance, histogram bins
  TVectorD vec_nominal;              // the prediction of every histogram bin (histo_<covch>)
  TVectorD vec_data;                 // data, MC prediction, background of every collapsed bin
  TVectorD vec_pred;
  TVectorD vec_bkg;
  TVectorD vec_mcstat;               // MC statistics (xs_tot.log)
};

// the rows of a cov_input.txt (name, #bin, #obs, #cov_sec)
bool read_measurement(Measurement& m){
  std::ifstream infile(m.dir + "/configurations/xs_ch.txt");
  std::set<TString> signal_names;
  TString temp;
  while(infile >> temp){
    if (temp == "End") break;
    signal_names.insert(temp);
  }
  std::ifstream infile1(m.dir + "/configurations/cov_input.txt");
  if (!infile1.good()){
    std::cout << "ERROR: cannot read " << m.dir << "/configurations/cov_input.txt" << std::endl;
    return false;
  }
  std::string line;
  while(std::getline(infile1, line)){
    std::istringstream ss(line);
    std::vector<std::string> t;
    std::string tok;
    while(ss >> tok) t.push_back(tok);
    if (t.size() < 13 || t[0][0] == '#' || t[0] == "Name:") continue;
    if (t[0] == "End") break;
    int nbin = atoi(t[2].c_str());
    int obsch = atoi(t[5].c_str());
    int covch = atoi(t[10].c_str());
    if (obsch > 0) m.obsch_nbin[obsch] = nbin;
    if (covch > 0){
      m.covch_nbin[covch] = nbin;
      if (signal_names.find(t[0]) != signal_names.end()) m.signal_covchs.insert(covch);
    }
  }
  for (auto it = m.covch_nbin.begin(); it != m.covch_nbin.end(); it++){
    m.covchs.push_back(it->first);
    m.nbin_hist += it->second + 1;
  }
  for (auto it = m.obsch_nbin.begin(); it != m.obsch_nbin.end(); it++){
    m.obschs.push_back(it->first);
    m.nbin_meas += it->second + 1;
  }
  if (m.signal_covchs.size() != signal_names.size()){
    std::cout << "ERROR: " << m.dir << ": " << signal_names.size() << " channels in xs_ch.txt, " << m.signal_covchs.size()
              << " of them in cov_input.txt" << std::endl;
    return false;
  }

  TFile *file = new TFile(m.dir + "/merge_xs.root");
  if (file->IsZombie()){
    std::cout << "ERROR: cannot open " << m.dir << "/merge_xs.root" << std::endl;
    return false;
  }
  m.mat_collapse = (TMatrixD*)file->Get("mat_collapse");
  m.mat_R = (TMatrixD*)file->Get("mat_R");
  m.vec_signal = (TVectorD*)file->Get("vec_signal");
  m.cov_mat_add = (TMatrixD*)file->Get("cov_mat_add");
  if (m.mat_collapse == 0 || m.mat_R == 0 || m.vec_signal == 0 || m.cov_mat_add == 0){
    std::cout << "ERROR: " << m.dir << "/merge_xs.root: no mat_collapse, mat_R, vec_signal or cov_mat_add" << std::endl;
    return false;
  }
  if (m.mat_collapse->GetNrows() != m.nbin_hist || m.mat_collapse->GetNcols() != m.nbin_meas){
    std::cout << "ERROR: " << m.dir << ": mat_collapse is " << m.mat_collapse->GetNrows() << " x " << m.mat_collapse->GetNcols()
              << ", cov_input.txt has " << m.nbin_hist << " histogram and " << m.nbin_meas << " collapsed bins" << std::endl;
    return false;
  }
  m.nbin_true = m.vec_signal->GetNrows();

  // the prediction of every histogram bin (with the overflow bin), and the background (not signal) part
  m.vec_nominal.ResizeTo(m.nbin_hist);
  TVectorD vec_bkg_hist(m.nbin_hist);
  int index = 0;
  for (size_t c=0; c!=m.covchs.size(); c++){
    int covch = m.covchs.at(c);
    TH1F *histo = (TH1F*)file->Get(Form("histo_%d", covch));
    if (histo == 0 || histo->GetNbinsX() != m.covch_nbin[covch]){
      std::cout << "ERROR: " << m.dir << "/merge_xs.root: no histo_" << covch << " with " << m.covch_nbin[covch] << " bins" << std::endl;
      return false;
    }
    bool is_signal = m.signal_covchs.find(covch) != m.signal_covchs.end();
    for (int j=0; j!=m.covch_nbin[covch]+1; j++){
      m.vec_nominal(index) = histo->GetBinContent(j+1);
      vec_bkg_hist(index) = is_signal ? 0 : histo->GetBinContent(j+1);
      index++;
    }
  }
  TMatrixD mat_collapse_T(TMatrixD::kTransposed, *m.mat_collapse);
  m.vec_bkg.ResizeTo(m.nbin_meas);
  m.vec_bkg = mat_collapse_T * vec_bkg_hist;

  // data and MC prediction of every collapsed bin
  m.vec_data.ResizeTo(m.nbin_meas);
  m.vec_pred.ResizeTo(m.nbin_meas);
  index = 0;
  for (size_t o=0; o!=m.obschs.size(); o++){
    int obsch = m.obschs.at(o);
    TH1F *hdata = (TH1F*)file->Get(Form("hdata_obsch_%d", obsch));
    TH1F *hmc = (TH1F*)file->Get(Form("hmc_obsch_%d", obsch));
    if (hdata == 0 || hmc == 0){
      std::cout << "ERROR: " << m.dir << "/merge_xs.root: no hdata_obsch_" << obsch << " or hmc_obsch_" << obsch << std::endl;
      return false;
    }
    for (int j=0; j!=m.obsch_nbin[obsch]+1; j++){
      m.vec_data(index) = hdata->GetBinContent(j+1);
      m.vec_pred(index) = hmc->GetBinContent(j+1);
      index++;
    }
  }

  // MC statistics: merge_hist_xs -e2 (first line: LEE strength, run; then obsch, bin, prediction, err2, ... per collapsed bin)
  m.vec_mcstat.ResizeTo(m.nbin_meas);
  std::ifstream infile2(m.dir + "/mcstat/xs_tot.log");
  if (!infile2.good()){
    std::cout << "ERROR: cannot read " << m.dir << "/mcstat/xs_tot.log" << std::endl;
    return false;
  }
  double temp1, err2;
  infile2 >> temp1 >> temp1;
  for (int i=0; i!=m.nbin_meas; i++){
    if (!(infile2 >> temp1 >> temp1 >> temp1 >> err2 >> temp1)){
      std::cout << "ERROR: " << m.dir << "/mcstat/xs_tot.log: " << i << " bins, " << m.nbin_meas << " expected" << std::endl;
      return false;
    }
    m.vec_mcstat(i) = err2;
  }
  std::cout << m.dir << ": " << m.covchs.size() << " covariance channels (" << m.signal_covchs.size() << " signal), "
            << m.obschs.size() << " observation channels; " << m.nbin_hist << " histogram, " << m.nbin_meas << " collapsed, "
            << m.nbin_true << " truth bins" << std::endl;
  return true;
}

// a matrix as a TH2D (bins from 0.5)
TH2D* matrix_histo(TString name, const TMatrixD& mat){
  TH2D *h = new TH2D(name, name, mat.GetNrows(), 0.5, mat.GetNrows()+0.5, mat.GetNcols(), 0.5, mat.GetNcols()+0.5);
  for (Int_t i=0;i!=mat.GetNrows();i++){
    for (Int_t j=0;j!=mat.GetNcols();j++){
      h->SetBinContent(i+1, j+1, mat(i,j));
    }
  }
  return h;
}

TH1D* vector_histo(TString name, const TVectorD& vec){
  TH1D *h = new TH1D(name, name, vec.GetNrows(), 0.5, vec.GetNrows()+0.5);
  for (Int_t i=0;i!=vec.GetNrows();i++) h->SetBinContent(i+1, vec(i));
  return h;
}

int main( int argc, char** argv )
{
  TString input_filename = "./blockwise_input.txt";
  TString output_dir = ".";

  if (argc < 2){
    std::cout << "./convert_wiener_blockwise -i[input list] -o[output directory]" << std::endl;
    return 1;
  }
  argc = LEEana::join_option_values(argc, argv, 1); // also take "-x VALUE" for "-xVALUE"
  for (Int_t i=1;i!=argc;i++){
    switch(argv[i][1]){
    case 'i':
      input_filename = &argv[i][2];
      break;
    case 'o':
      output_dir = &argv[i][2];
      break;
    }
  }

  // the input list
  std::vector<Measurement> meas;
  TString pred_stat_file = "", data_stat_file = "";
  std::vector<TString> comp_names;                                          // the systematics, in the order of the list
  std::map<TString, std::vector<std::pair<TString, TString> > > map_comp_frac; // component -> fractional matrices (blockwise)
  std::map<TString, std::vector<std::tuple<int, TString, TString> > > map_comp_block; // component -> (k, file, matrix)
  std::set<TString> add_comps;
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
    TString comp = t.size() > 1 ? t[1].c_str() : "";
    if (t[0] == "meas" && t.size() == 2){
      Measurement m;
      m.dir = t[1];
      meas.push_back(m);
      continue;
    }else if (t[0] == "pred_stat" && t.size() == 2){
      pred_stat_file = t[1];
      continue;
    }else if (t[0] == "data_stat" && t.size() == 2){
      data_stat_file = t[1];
      continue;
    }else if (t[0] == "frac" && t.size() == 4){
      map_comp_frac[comp].push_back(std::make_pair(TString(t[2]), TString(t[3])));
    }else if (t[0] == "block" && t.size() == 5){
      map_comp_block[comp].push_back(std::make_tuple(atoi(t[2].c_str()), TString(t[3]), TString(t[4])));
    }else if (t[0] == "add" && t.size() == 2){
      add_comps.insert(comp);
    }else{
      std::cout << "ERROR: cannot read the line \"" << line << "\" of " << input_filename << std::endl;
      return 1;
    }
    if (std::find(comp_names.begin(), comp_names.end(), comp) == comp_names.end()) comp_names.push_back(comp);
  }
  int n_xs = meas.size();
  if (n_xs == 0){
    std::cout << "ERROR: no measurement in " << input_filename << std::endl;
    return 1;
  }

  // the measurements and the bins of all of them, one after the other
  int nbin_hist = 0, nbin_meas = 0, nbin_true = 0;
  std::vector<int> hist_index, meas_index, true_index;   // first bin of each block
  for (int xs=0; xs<n_xs; xs++){
    if (!read_measurement(meas.at(xs))) return 1;
    hist_index.push_back(nbin_hist);
    meas_index.push_back(nbin_meas);
    true_index.push_back(nbin_true);
    nbin_hist += meas.at(xs).nbin_hist;
    nbin_meas += meas.at(xs).nbin_meas;
    nbin_true += meas.at(xs).nbin_true;
  }
  std::cout << "Total: " << nbin_hist << " histogram, " << nbin_meas << " collapsed, " << nbin_true << " truth bins" << std::endl;

  // block-diagonal collapse and response, the nominal vector, measured spectrum, prediction, truth
  TMatrixD mat_collapse(nbin_hist, nbin_meas);
  TMatrixD mat_R_collapse(nbin_meas, nbin_true);
  TVectorD vec_nominal(nbin_hist);
  TVectorD vec_meas(nbin_meas), vec_pred(nbin_meas), vec_true(nbin_true);
  TMatrixD cov_stat(nbin_meas, nbin_meas), cov_mcstat(nbin_meas, nbin_meas);
  cov_stat.Zero();
  cov_mcstat.Zero();
  for (int xs=0; xs<n_xs; xs++){
    Measurement& m = meas.at(xs);
    for (int i=0;i!=m.nbin_hist;i++){
      vec_nominal(hist_index.at(xs)+i) = m.vec_nominal(i);
      for (int j=0;j!=m.nbin_meas;j++){
        mat_collapse(hist_index.at(xs)+i, meas_index.at(xs)+j) = (*m.mat_collapse)(i,j);
      }
    }
    TMatrixD mat_collapse_T(TMatrixD::kTransposed, *m.mat_collapse);
    TMatrixD mat_R_temp = mat_collapse_T * (*m.mat_R);
    for (int i=0;i!=m.nbin_meas;i++){
      for (int j=0;j!=m.nbin_true;j++){
        mat_R_collapse(meas_index.at(xs)+i, true_index.at(xs)+j) = mat_R_temp(i,j);
      }
      int ii = meas_index.at(xs)+i;
      vec_meas(ii) = m.vec_data(i) - m.vec_bkg(i);
      vec_pred(ii) = m.vec_pred(i);
      // CNP data statistics with the prediction (convert_wiener_sim.C)
      double meas_val = m.vec_data(i), pred_val = m.vec_pred(i), content = 0;
      if (pred_val != 0){
        if (meas_val == 0) content = pred_val/2.;
        else content = 3./(1./meas_val+2./pred_val);
      }
      cov_stat(ii, ii) = content;
      cov_mcstat(ii, ii) = m.vec_mcstat(i);
    }
    for (int j=0;j!=m.nbin_true;j++) vec_true(true_index.at(xs)+j) = (*m.vec_signal)(j);
  }
  TMatrixD mat_collapse_T(TMatrixD::kTransposed, mat_collapse);

  // block of a collapsed bin
  std::vector<int> block_of(nbin_meas);
  for (int xs=0; xs<n_xs; xs++){
    for (int i=0;i!=meas.at(xs).nbin_meas;i++) block_of.at(meas_index.at(xs)+i) = xs;
  }

  // statistics between the measurements: the bootstrapped correlations (convert_wiener_sim.C, "new version": data and MC
  // bootstrapped separately, nothing changed within a measurement)
  if (pred_stat_file != ""){
    TFile tmp_file(pred_stat_file);
    TMatrixD *frac_pred = (TMatrixD*)tmp_file.Get("frac_full_cov_mat_0");
    if (frac_pred == 0 || frac_pred->GetNrows() != nbin_hist){
      std::cout << "ERROR: no frac_full_cov_mat_0 with " << nbin_hist << " rows in " << pred_stat_file << std::endl;
      return 1;
    }
    TMatrixD mat_pred = *frac_pred;
    for (Int_t i=0;i!=nbin_hist;i++){
      for (Int_t j=0;j!=nbin_hist;j++){
        mat_pred(i,j) *= vec_nominal(i) * vec_nominal(j);
      }
    }
    TMatrixD mat_mcstatcor = mat_collapse_T * mat_pred * mat_collapse;
    for (Int_t i=0;i!=nbin_meas;i++){
      for (Int_t j=0;j!=nbin_meas;j++){
        if (block_of.at(i) == block_of.at(j)) continue;
        double ii = TMath::Sqrt(mat_mcstatcor(i,i));
        double jj = TMath::Sqrt(mat_mcstatcor(j,j));
        double covij = (ii==0 || jj==0) ? 0 : mat_mcstatcor(i,j)/ii/jj;
        cov_mcstat(i,j) = covij * TMath::Sqrt(cov_mcstat(i,i)) * TMath::Sqrt(cov_mcstat(j,j));
      }
    }
    std::cout << "Loaded the MC statistics correlations from " << pred_stat_file << std::endl;
  }
  if (data_stat_file != ""){
    TFile tmp_file(data_stat_file);
    TMatrixD *mat_statcor = (TMatrixD*)tmp_file.Get("cov_mat_0"); // No need to collapse the data
    if (mat_statcor == 0 || mat_statcor->GetNrows() != nbin_meas){
      std::cout << "ERROR: no cov_mat_0 with " << nbin_meas << " rows in " << data_stat_file << std::endl;
      return 1;
    }
    for (Int_t i=0;i!=nbin_meas;i++){
      for (Int_t j=0;j!=nbin_meas;j++){
        if (block_of.at(i) == block_of.at(j)) continue;
        double ii = TMath::Sqrt((*mat_statcor)(i,i));
        double jj = TMath::Sqrt((*mat_statcor)(j,j));
        double covij = (ii==0 || jj==0) ? 0 : (*mat_statcor)(i,j)/ii/jj;
        cov_stat(i,j) = covij * TMath::Sqrt(cov_stat(i,i)) * TMath::Sqrt(cov_stat(j,j));
      }
    }
    std::cout << "Loaded the data statistics correlations from " << data_stat_file << std::endl;
  }

  // the systematics: fractional matrices in the histogram bins, times the nominal vector, collapsed
  std::map<TString, TMatrixD> map_comp_cov;
  for (size_t c=0; c!=comp_names.size(); c++){
    TString comp = comp_names.at(c);
    TMatrixD frac(nbin_hist, nbin_hist);
    frac.Zero();
    for (auto it = map_comp_frac[comp].begin(); it != map_comp_frac[comp].end(); it++){
      TFile tmp_file(it->first);
      TMatrixD *tmp_matrix = (TMatrixD*)tmp_file.Get(it->second);
      if (tmp_matrix == 0 || tmp_matrix->GetNrows() != nbin_hist){
        std::cout << "ERROR: " << comp << ": no " << it->second << " with " << nbin_hist << " rows in " << it->first << std::endl;
        return 1;
      }
      frac += (*tmp_matrix);
      std::cout << comp << ": loaded " << it->second << " from " << it->first << std::endl;
    }
    for (auto it = map_comp_block[comp].begin(); it != map_comp_block[comp].end(); it++){
      int xs = std::get<0>(*it) - 1;
      if (xs < 0 || xs >= n_xs){
        std::cout << "ERROR: " << comp << ": no measurement " << std::get<0>(*it) << std::endl;
        return 1;
      }
      TFile tmp_file(std::get<1>(*it));
      TMatrixD *tmp_matrix = (TMatrixD*)tmp_file.Get(std::get<2>(*it));
      if (tmp_matrix == 0 || tmp_matrix->GetNrows() != meas.at(xs).nbin_hist){
        std::cout << "ERROR: " << comp << ": no " << std::get<2>(*it) << " with " << meas.at(xs).nbin_hist << " rows in " << std::get<1>(*it) << std::endl;
        return 1;
      }
      for (Int_t i=0;i!=meas.at(xs).nbin_hist;i++){
        for (Int_t j=0;j!=meas.at(xs).nbin_hist;j++){
          frac(hist_index.at(xs)+i, hist_index.at(xs)+j) += (*tmp_matrix)(i,j);
        }
      }
      std::cout << comp << ": loaded " << std::get<2>(*it) << " from " << std::get<1>(*it) << " (measurement " << xs+1 << ")" << std::endl;
    }
    for (Int_t i=0;i!=nbin_hist;i++){
      for (Int_t j=0;j!=nbin_hist;j++){
        frac(i,j) *= vec_nominal(i) * vec_nominal(j);
      }
    }
    TMatrixD mat = mat_collapse_T * frac * mat_collapse;
    // the additional (dirt) uncertainty: the diagonal of each measurement's collapsed cov_mat_add (convert_wiener_sim.C)
    if (add_comps.find(comp) != add_comps.end()){
      for (int xs=0; xs<n_xs; xs++){
        Measurement& m = meas.at(xs);
        TMatrixD m_collapse_T(TMatrixD::kTransposed, *m.mat_collapse);
        TMatrixD cov_add = m_collapse_T * (*m.cov_mat_add) * (*m.mat_collapse);
        for (Int_t i=0;i!=m.nbin_meas;i++) mat(meas_index.at(xs)+i, meas_index.at(xs)+i) += cov_add(i,i);
      }
      std::cout << comp << ": the diagonal of cov_mat_add of every merge_xs.root" << std::endl;
    }
    map_comp_cov[comp].ResizeTo(nbin_meas, nbin_meas);
    map_comp_cov[comp] = mat;
  }

  // Form the total covariance matrix
  TMatrixD cov_tot = cov_stat;
  cov_tot += cov_mcstat;
  for (size_t c=0; c!=comp_names.size(); c++) cov_tot += map_comp_cov[comp_names.at(c)];

  std::cout << std::endl << "bin, hpred, hmeas, fractional uncertainties: tot, stat, mcstat";
  for (size_t c=0; c!=comp_names.size(); c++) std::cout << ", " << comp_names.at(c);
  std::cout << std::endl;
  for (Int_t i=0;i!=nbin_meas;i++){
    double p = vec_pred(i);
    std::cout << i << " " << p << " " << vec_meas(i);
    std::cout << " " << (p != 0 ? sqrt(cov_tot(i,i))/p : 0) << " " << (p != 0 ? sqrt(cov_stat(i,i))/p : 0) << " " << (p != 0 ? sqrt(cov_mcstat(i,i))/p : 0);
    for (size_t c=0; c!=comp_names.size(); c++) std::cout << " " << (p != 0 ? sqrt(map_comp_cov[comp_names.at(c)](i,i))/p : 0);
    std::cout << std::endl;
  }

  // one file per measurement: its block, for the unfolding (wiener_example)
  for (int xs=0; xs<n_xs; xs++){
    int nm = meas.at(xs).nbin_meas, nt = meas.at(xs).nbin_true, im = meas_index.at(xs), it = true_index.at(xs);
    TString ifilename = output_dir + Form("/wiener%d.root", xs+1);
    TFile *ifile = new TFile(ifilename, "RECREATE");
    vector_histo("hmeas", vec_meas.GetSub(im, im+nm-1))->SetDirectory(ifile);
    vector_histo("hpred", vec_pred.GetSub(im, im+nm-1))->SetDirectory(ifile);
    vector_histo("htrue_signal", vec_true.GetSub(it, it+nt-1))->SetDirectory(ifile);
    TH2D *ihR = new TH2D("hR", "hR", nm, 0.5, nm+0.5, nt, 0.5, nt+0.5);
    for (int i=0;i!=nm;i++){
      for (int j=0;j!=nt;j++) ihR->SetBinContent(i+1, j+1, mat_R_collapse(im+i, it+j));
    }
    ihR->SetDirectory(ifile);
    matrix_histo("hcov_tot", cov_tot.GetSub(im, im+nm-1, im, im+nm-1))->SetDirectory(ifile);
    matrix_histo("hcov_stat", cov_stat.GetSub(im, im+nm-1, im, im+nm-1))->SetDirectory(ifile);
    matrix_histo("hcov_mcstat", cov_mcstat.GetSub(im, im+nm-1, im, im+nm-1))->SetDirectory(ifile);
    for (size_t c=0; c!=comp_names.size(); c++){
      matrix_histo("hcov_" + comp_names.at(c), map_comp_cov[comp_names.at(c)].GetSub(im, im+nm-1, im, im+nm-1))->SetDirectory(ifile);
    }
    ifile->Write();
    ifile->Close();
    std::cout << "saved " << ifilename << std::endl;
  }

  // every measurement together, with the covariance between them
  TString filename = output_dir + "/wiener.root";
  TFile *file = new TFile(filename, "RECREATE");
  vector_histo("full_hmeas", vec_meas)->SetDirectory(file);
  vector_histo("full_hpred", vec_pred)->SetDirectory(file);
  vector_histo("htrue_full_signal", vec_true)->SetDirectory(file);
  matrix_histo("hR_full", mat_R_collapse)->SetDirectory(file);
  matrix_histo("hcov_full_tot", cov_tot)->SetDirectory(file);
  matrix_histo("hcov_full_stat", cov_stat)->SetDirectory(file);
  matrix_histo("hcov_full_mcstat", cov_mcstat)->SetDirectory(file);
  for (size_t c=0; c!=comp_names.size(); c++){
    matrix_histo("hcov_full_" + comp_names.at(c), map_comp_cov[comp_names.at(c)])->SetDirectory(file);
  }
  TVectorD vec_block_meas(n_xs), vec_block_true(n_xs);
  for (int xs=0; xs<n_xs; xs++){
    vec_block_meas(xs) = meas.at(xs).nbin_meas;
    vec_block_true(xs) = meas.at(xs).nbin_true;
  }
  file->cd();
  vec_block_meas.Write("vec_block_meas");
  vec_block_true.Write("vec_block_true");
  file->Write();
  file->Close();
  std::cout << "saved " << filename << std::endl;
  return 0;
}
