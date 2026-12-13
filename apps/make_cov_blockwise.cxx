// Blockwise covariance matrix of one systematic from the universes saved by xs_cov_matrix -u<k> for several measurements
// (one file per measurement: XsVars*.root, rwVars*.root, rwcorVars*.root, gen<N>Vars*.root), universe by universe: the
// difference vectors of the measurements are put one after the other and cov = sum over universes of x x^T (normalized as
// gen_xs_cov_matrix: 1/sup_universes for the knobs with 2 universes, else 1/universes). Based on make_cov_xs_block_matrix.C
// (wcp-uboone-bdt-eyandel/blockwise), with the file names and the number of measurements from an input list.
//
//   ./make_cov_blockwise -i<input list> -o<output file>
//
// input list: one line per measurement, in the order of the blocks (lines starting with # are comments):
//   <universe file> [<standard covariance file> <its matrix name>]
// the optional standard covariance (the cov_xf_mat_<run> of the same xs_cov_matrix run, e.g. hist_rootfiles/XsFlux/cov_xs.root
// cov_xf_mat_17) is compared with the diagonal block of the measurement (knobs + POT + target): a check that the blockwise
// matrix is right, they should agree to rounding.
//
// output: cov_blockwise / frac_cov_blockwise (the knobs), cov_pot_blockwise / frac_cov_pot_blockwise and
// cov_target_blockwise / frac_cov_target_blockwise (the POT and target-nucleon terms, x_pot_err and x_ntarget_err of the
// files: fully correlated between the measurements), vec_mean (the CV of every bin), vec_block_bins (bins of each block)

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

#include "WCPLEEANA/cmd_options.h"

#include "TROOT.h"
#include "TMath.h"
#include "TFile.h"
#include "TTree.h"
#include "TVectorD.h"
#include "TMatrixD.h"

using namespace std;

// fractional covariance matrix, as make_cov_xs_block_matrix.C (0 where a CV is 0)
TMatrixD* frac_matrix(TMatrixD* cov, TVectorD& vec_mean){
  TMatrixD* frac = new TMatrixD(cov->GetNrows(), cov->GetNcols());
  for (Int_t i=0; i!= frac->GetNrows(); i++){
    double val_1 = vec_mean(i);
    for (Int_t j=0; j!=frac->GetNcols(); j++){
      double val_2 = vec_mean(j);
      if (val_1 == 0 || val_2 == 0) (*frac)(i,j) = 0;
      else (*frac)(i,j) = (*cov)(i,j)/val_1/val_2;
    }
  }
  return frac;
}

int main( int argc, char** argv )
{
  TString input_filename = "./blockwise_universes.txt";
  TString output_filename = "./cov_blockwise.root";

  if (argc < 2){
    std::cout << "./make_cov_blockwise -i[input list: <universe file> [<standard cov file> <matrix name>] per measurement] -o[output file]" << std::endl;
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

  // the measurements
  std::vector<TString> universe_files;
  std::vector<TString> std_files;
  std::vector<TString> std_names;
  std::ifstream infile(input_filename);
  if (!infile.good()){
    std::cout << "ERROR: cannot read " << input_filename << std::endl;
    return 1;
  }
  std::string line;
  while(std::getline(infile, line)){
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    std::string f1, f2, f3;
    ss >> f1 >> f2 >> f3;
    if (f1.empty()) continue;
    universe_files.push_back(f1);
    std_files.push_back(f2);
    std_names.push_back(f3);
  }
  int n_xs = universe_files.size();
  std::cout << "Measurements: " << n_xs << std::endl;
  if (n_xs == 0) return 1;

  // open every file once (make_cov_xs_block_matrix.C opened them for every universe)
  std::vector<TFile*> files;
  std::vector<int> reco_bins_lst;
  int reco_bins = 0;
  for (int xs=0;xs<n_xs;xs++){
    TFile *file = new TFile(universe_files.at(xs));
    if (file->IsZombie()){
      std::cout << "ERROR: cannot open " << universe_files.at(xs) << std::endl;
      return 1;
    }
    TVectorD *vec_mean_temp = (TVectorD*)file->Get("vec_mean");
    if (vec_mean_temp == 0){
      std::cout << "ERROR: no vec_mean in " << universe_files.at(xs) << " (not a file of xs_cov_matrix -u)" << std::endl;
      return 1;
    }
    files.push_back(file);
    reco_bins_lst.push_back(vec_mean_temp->GetNrows());
    reco_bins += vec_mean_temp->GetNrows();
    std::cout << "  " << universe_files.at(xs) << ": " << vec_mean_temp->GetNrows() << " bins" << std::endl;
  }

  // the knobs: the same in every measurement (the same events and universes)
  std::vector<int> knob_universes;
  std::vector<int> knob_sup_universes;
  for (int xs=0;xs<n_xs;xs++){
    TTree *t_knobs = (TTree*)files.at(xs)->Get("knobs");
    Int_t universes;
    Int_t sup_universes;
    t_knobs->SetBranchAddress("universes", &universes);
    t_knobs->SetBranchAddress("sup_universes", &sup_universes);
    if (xs == 0){
      for (int k=0;k!=t_knobs->GetEntries();k++){
        t_knobs->GetEntry(k);
        knob_universes.push_back(universes);
        knob_sup_universes.push_back(sup_universes);
      }
    }else{
      if (t_knobs->GetEntries() != (Long64_t)knob_universes.size()){
        std::cout << "ERROR: " << universe_files.at(xs) << " has " << t_knobs->GetEntries() << " knobs, " << universe_files.at(0)
                  << " " << knob_universes.size() << std::endl;
        return 1;
      }
      for (int k=0;k!=t_knobs->GetEntries();k++){
        t_knobs->GetEntry(k);
        if (universes != knob_universes.at(k) || sup_universes != knob_sup_universes.at(k)){
          std::cout << "ERROR: knob " << k << " has " << universes << " (" << sup_universes << ") universes in " << universe_files.at(xs)
                    << ", " << knob_universes.at(k) << " (" << knob_sup_universes.at(k) << ") in " << universe_files.at(0) << std::endl;
          return 1;
        }
      }
    }
  }
  int nknobs = knob_universes.size();
  std::cout << "knobs: " << nknobs << ", reco bins: " << reco_bins << std::endl;

  // the CV of all the measurements, one after the other
  TVectorD vec_mean(reco_bins);
  TVectorD vec_block_bins(n_xs);
  int reco_index = 0;
  for (int xs=0;xs<n_xs;xs++){
    TVectorD *vec_mean_temp = (TVectorD*)files.at(xs)->Get("vec_mean");
    for (int i=0;i<reco_bins_lst.at(xs);i++){
      vec_mean(reco_index) = (*vec_mean_temp)(i);
      reco_index++;
    }
    vec_block_bins(xs) = reco_bins_lst.at(xs);
  }

  TMatrixD* cov = new TMatrixD(reco_bins,reco_bins);
  cov->Zero();

  // Loop over all the knobs to get the contribution to the covarience matrix for each
  for (int k=0; k<nknobs; k++){
    int universes = knob_universes.at(k);
    // the difference vectors of every universe of this knob (rows), all the measurements one after the other (columns)
    TMatrixD X(universes, reco_bins);
    for (int n=0; n<universes; n++){
      reco_index = 0;
      for (int xs=0;xs<n_xs;xs++){
        TVectorD* x = (TVectorD*)files.at(xs)->Get(Form("knob%d_x%d", k, n));
        if (x == 0){
          std::cout << "ERROR: no knob" << k << "_x" << n << " in " << universe_files.at(xs) << std::endl;
          return 1;
        }
        for (int i=0; i<reco_bins_lst.at(xs); i++){
          X(n, reco_index) = (*x)(i);
          reco_index++;
        }
        delete x;
      }
    }
    // the contribution of this knob: sum over its universes of x x^T
    TMatrixD cov_temp(X, TMatrixD::kTransposeMult, X);     // X^T X
    // Normalize to the number of universes
    if (universes==2) cov_temp *= 1./knob_sup_universes.at(k);
    else cov_temp *= 1./universes;
    (*cov) += cov_temp;
  }//k

  // the POT and target terms (in every file of xs_cov_matrix -u; fully correlated between the measurements)
  TMatrixD* cov_pot = new TMatrixD(reco_bins,reco_bins);
  TMatrixD* cov_target = new TMatrixD(reco_bins,reco_bins);
  cov_pot->Zero();
  cov_target->Zero();
  TVectorD x_pot(reco_bins);
  TVectorD x_target(reco_bins);
  reco_index = 0;
  for (int xs=0;xs<n_xs;xs++){
    TVectorD *x_pot_temp = (TVectorD*)files.at(xs)->Get("x_pot_err");
    TVectorD *x_target_temp = (TVectorD*)files.at(xs)->Get("x_ntarget_err");
    for (int i=0;i<reco_bins_lst.at(xs);i++){
      x_pot(reco_index) = x_pot_temp ? (*x_pot_temp)(i) : 0;
      x_target(reco_index) = x_target_temp ? (*x_target_temp)(i) : 0;
      reco_index++;
    }
  }
  for (int i=0; i<reco_bins; i++){
    for (int j=0; j<reco_bins; j++){
      (*cov_pot)(i,j) = x_pot(i) * x_pot(j);
      (*cov_target)(i,j) = x_target(i) * x_target(j);
    }
  }

  // check against the standard covariance matrix of each measurement (knobs + POT + target, as xs_cov_matrix writes it)
  int start = 0;
  for (int xs=0;xs<n_xs;xs++){
    int nb = reco_bins_lst.at(xs);
    if (std_files.at(xs) != ""){
      TFile *std_file = new TFile(std_files.at(xs));
      TMatrixD *std_mat = (TMatrixD*)std_file->Get(std_names.at(xs));
      if (std_mat == 0 || std_mat->GetNrows() != nb){
        std::cout << "Check " << universe_files.at(xs) << ": no matrix " << std_names.at(xs) << " with " << nb << " rows in " << std_files.at(xs) << std::endl;
      }else{
        double max_diag = 0, max_diff = 0, max_rel_diag = 0;
        for (int i=0;i<nb;i++){
          max_diag = TMath::Max(max_diag, TMath::Abs((*std_mat)(i,i)));
        }
        for (int i=0;i<nb;i++){
          for (int j=0;j<nb;j++){
            double val = (*cov)(start+i,start+j) + (*cov_pot)(start+i,start+j) + (*cov_target)(start+i,start+j);
            max_diff = TMath::Max(max_diff, TMath::Abs(val - (*std_mat)(i,j)));
            if (i == j && (*std_mat)(i,i) != 0) max_rel_diag = TMath::Max(max_rel_diag, TMath::Abs(val/(*std_mat)(i,i) - 1));
          }
        }
        std::cout << "Check " << universe_files.at(xs) << " against " << std_files.at(xs) << " " << std_names.at(xs)
                  << ": max |difference| / max diagonal " << (max_diag > 0 ? max_diff/max_diag : 0)
                  << ", max relative difference on the diagonal " << max_rel_diag << std::endl;
      }
      std_file->Close();
    }
    start += nb;
  }

  // Build the fractionsl covarience matrices
  TMatrixD* frac_cov = frac_matrix(cov, vec_mean);
  TMatrixD* frac_cov_pot = frac_matrix(cov_pot, vec_mean);
  TMatrixD* frac_cov_target = frac_matrix(cov_target, vec_mean);

  TFile *outfile = new TFile(output_filename,"RECREATE");
  cov->Write("cov_blockwise");
  frac_cov->Write("frac_cov_blockwise");
  cov_pot->Write("cov_pot_blockwise");
  frac_cov_pot->Write("frac_cov_pot_blockwise");
  cov_target->Write("cov_target_blockwise");
  frac_cov_target->Write("frac_cov_target_blockwise");
  vec_mean.Write("vec_mean");
  vec_block_bins.Write("vec_block_bins");
  outfile->Close();
  std::cout << "saved " << output_filename << std::endl;

  for (int xs=0;xs<n_xs;xs++) files.at(xs)->Close();
  return 0;
}
