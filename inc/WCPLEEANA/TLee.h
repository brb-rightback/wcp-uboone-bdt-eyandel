#ifndef TLee_ana
#define TLee_ana

#include<iostream>
#include<fstream>
#include<sstream>
#include<cmath>
#include "stdlib.h"
using namespace std;

#include<map>
#include<set>
#include<vector>
#include<algorithm>

#include "TROOT.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TF1.h"
#include "TLine.h"
#include "TMath.h"
#include "TGraph.h"
#include "TGraph2D.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "THStack.h"

#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TBranch.h"

#include "TRandom3.h"
#include "TGaxis.h"
#include "TStyle.h"
#include "TPaveText.h"
#include "TText.h"
#include "TLatex.h"

#include "TCanvas.h"
#include "TVirtualPad.h"
#include "TPad.h"
#include "TLegend.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TColor.h"

#include "TPrincipal.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
#include "Math/QuantFuncMathCore.h"

/// minuit2
#include "Math/Functor.h"
#include "Minuit2/Minuit2Minimizer.h"

///Roostats
#include "RooStats/RooStatsUtils.h"
using namespace RooStats;

/////////////////////////////////////////////////////////////////////////////////////////////////////////

//#include "draw.icc"

///////////////////////////////////////////////////////////////////////////////////////////////////////// TLee

// x axis segment of the target bins of a goodness-of-fit test: bins index_low..index_hgh show the variable from value_low
// to value_high (the bin after index_hgh is the overflow bin of the channel), with a label (e.g. the channel); for a
// variable with categories (e.g. the proton multiplicity), bin_labels: one label per bin, overflow bin included,
// separated by commas (e.g. "1p,2p,#geq3p"), drawn instead of the value axis (empty if not given)
struct TLeeGoFAxisSegment {
  double index_low;
  double index_hgh;
  double value_low;
  double value_hgh;
  TString label;
  TString bin_labels;
};

// Plot settings of a goodness-of-fit test, chosen by the test index (TLee::Get_GoF_plot_style in src/PlotTLee.h)
struct TLeeGoFPlotStyle {
  // user x axes (bin index -> variable value) of up to two segments of the target bins, e.g. FC and PC
  bool flag_axis_userAA = 0;
  bool flag_axis_userAB = 0;
  TString title_axis_user = "E_{#nu}^{rec}";
  int axis_user_divisions = 508;
  double userAA_index_low = 0;
  double userAA_index_hgh = 16;
  double userAA_value_low = -1;
  double userAA_value_hgh = 1;
  double userAB_index_low = 0;
  double userAB_index_hgh = 16;
  double userAB_value_low = -1;
  double userAB_value_hgh = 1;
  // legend x range (< 0: default) of all plots, and of the total plot only
  double legend_x1 = -1;
  double legend_x2 = -1;
  double legend_total_x1 = -1;
  double legend_total_x2 = -1;
  // total plot: extra legend entry with the LEE strength (e.g. "LEEx"), x title of the bottom pad
  TString lee_legend = "";
  TString total_xtitle = "";
  // any number of x axis segments (one per target channel), with separators and labels; used for the validation tests
  // (src/PlotTLee_val.h), x title title_axis_user
  std::vector<TLeeGoFAxisSegment> segments;
  int segment_divisions = 505;
  // description of the test, written above the plots (e.g. "muon energy #rightarrow hadronic energy LFCHFC")
  TString description = "";
};

class TLee {
public:
  TLee() {
    rand = new TRandom3(0);
    flag_individual_cov_newworld = true;
    flag_Lee_minimization_after_constraint = false;

    flag_lookelsewhere = false;
    num_universes_p_global = 0;
    flag_syst_mc_stat_cor = false;
  }

  /////////////////////////////////////////////////////// data memeber

  TRandom3 *rand;

  double scaleF_POT;
  double scaleF_Lee;
  int moveleg;

  bool flag_syst_flux_Xs;
  bool flag_syst_detector;
  bool flag_syst_additional;
  bool flag_syst_mc_stat;
  bool flag_syst_mc_stat_cor;
  bool flag_syst_reweight;
  bool flag_syst_reweight_cor;
  bool one_rw;
  bool flag_split_geant;
  bool flag_split_pot_t;
  bool flag_use_xs_sys;
  //Erin
  bool flag_syst_time;
  //

  bool flag_lookelsewhere;
  long num_universes_p_global;// > 0: also the frequentist p_global of the chi2 decomposition, from this many pseudo-experiments

  TString spectra_file;
  //Erin 
  TString time_file;
  //
  TString flux_Xs_directory;
  TString detector_directory;
  TString mc_directory;

  int channels_observation;
  int syst_cov_flux_Xs_begin;
  int syst_cov_flux_Xs_end;

  // Additional covariance files ("Cov" rows of TLee_config.txt), any number: fractional matrices (as frac_cov_xf_mat_<N>)
  // in flux_Xs_directory, part of the flux/Xs systematics (flag_syst_flux_Xs). With replace_index r (syst_cov_flux_Xs_begin
  // ... syst_cov_flux_Xs_end) the matrix is used instead of cov_r.root (e.g. cov_xs.root for cov_17.root), in its place
  // (flux, Xs, reinteraction breakdown); otherwise it is added and shown on its own in the systematics plots (label).
  // Per-source matrices: matrix_sub_flux_geant4_Xs_*[r] for a replacement, [extra_cov_key0 + k] for extra_cov[k] otherwise.
  struct ExtraCov {
    TString file;
    TString matrix;
    int replace_index;
    TString label;
  };
  vector<ExtraCov> extra_cov;
  static const int extra_cov_key0 = 100;

  // flux / Xs files cov_<idx>.root to read ("XsFlux" row of TLee_config.txt, e.g. 17 for the GENIE XS knobs only); empty: all
  // of syst_cov_flux_Xs_begin ... syst_cov_flux_Xs_end
  set<int> flux_Xs_files;
  int syst_cov_mc_stat_begin;
  int syst_cov_mc_stat_end;

  /// bin index starts from 0, channel index from 1
  map<int, map<int, double> >map_input_spectrum_ch_bin;
  map<int, TString>map_input_spectrum_ch_str;
  map<int, double>map_input_spectrum_oldworld_bin;
  int bins_oldworld;
  int bins_newworld;

  map<int, int>map_Lee_ch;
  map<int, int>map_Lee_oldworld;

  map<int, map<int, double> >map_data_spectrum_ch_bin;
  map<int, double>map_data_spectrum_newworld_bin;
  TMatrixD matrix_data_newworld;

  TMatrixD matrix_input_cov_flux_Xs;
  TMatrixD matrix_input_cov_detector;
  TMatrixD matrix_input_cov_additional;
  TMatrixD matrix_input_cov_reweight;
  TMatrixD matrix_input_cov_reweight_cor;
  //Erin
  TMatrixD matrix_input_cov_time;
  //

  TMatrixD matrix_input_cov_flux;
  TMatrixD matrix_input_cov_Xs;
  TMatrixD matrix_input_cov_geant;
  map<int, TMatrixD>matrix_input_cov_detector_sub;

  map<int, TGraph*>gh_mc_stat_bin;

  TMatrixD matrix_transform;

  map<int, double>map_pred_spectrum_newworld_bin;
  TMatrixD matrix_pred_newworld;

  TMatrixD matrix_absolute_cov_oldworld;
  TMatrixD matrix_absolute_cov_newworld;

  bool flag_individual_cov_newworld;
  TMatrixD matrix_absolute_flux_cov_newworld;
  TMatrixD matrix_absolute_Xs_cov_newworld;
  TMatrixD matrix_absolute_geant_cov_newworld;
  TMatrixD matrix_absolute_detector_cov_newworld;
  map<int, TMatrixD>matrix_absolute_detector_sub_cov_newworld;
  TMatrixD matrix_absolute_mc_stat_cov_newworld;
  TMatrixD matrix_absolute_additional_cov_newworld;
  TMatrixD matrix_absolute_reweight_cov_newworld;
  TMatrixD matrix_absolute_reweight_cor_cov_newworld;
  //Erin
  TMatrixD matrix_absolute_time_cov_newworld;
  //

  map<int, TMatrixD>matrix_sub_flux_geant4_Xs_oldworld;
  map<int, TMatrixD>matrix_sub_flux_geant4_Xs_newworld;

  map<int, map<int, double> >map_toy_variation;

  map<int, double>map_fake_data;

  double val_GOF_noConstrain = 0;
  double val_GOF_wiConstrain = 0;
  int val_GOF_NDF = 0;

  int minimization_status;
  double minimization_chi2;
  double minimization_Lee_strength_val;
  double minimization_Lee_strength_err;
  int minimization_NDF;
  bool flag_Lee_minimization_after_constraint;

  TMatrixD matrix_data_MCstat_correlation; 
  TMatrixD matrix_pred_MCstat_correlation; 
  TMatrixD matrix_absolute_data_stat_cov;
  TMatrixD matrix_absolute_pred_stat_cov;

  TMatrixD matrix_pred_cov_reweight;
  TMatrixD matrix_pred_cov_reweight_cor;
  TMatrixD matrix_pred_cov_geant;

  /////////////////////////////////////////////////////// function member

  void Set_config_file_directory(TString spectra_file_, TString flux_Xs_directory_, TString detector_directory_, TString mc_directory_, TString time_file_);

  //
  void Set_Spectra_MatrixCov();
  void Set_POT_implement();
  void Set_TransformMatrix();

  //
  void Set_Collapse();

  //
  void Plotting_systematics();

  // Y constrained by X
  int Exe_Goodness_of_fit(int num_Y, int num_X, TMatrixD matrix_pred, TMatrixD matrix_data, TMatrixD matrix_syst, int index);

  // target channels are constrained by support channels
  int Exe_Goodness_of_fit(vector<int>vc_target_chs, vector<int>vc_support_chs, int index);

  // target detailed channels are constrained by supported detailed channels
  int Exe_Goodness_of_fit_detailed(vector<int>vc_target_detailed_chs, vector<int>vc_support_detailed_chs, int index);

  // plots of a goodness-of-fit test (src/PlotTLee.h): settings per test index, and the spectra before / after the
  // constraint (column vectors; without constraint, num_X = 0, the constrained ones are not used)
  TLeeGoFPlotStyle Get_GoF_plot_style(int index);
  // x axis segments of the test index (variable values per target channel) in the current pad, e.g. for the decomposition plots
  void Draw_GoF_segments(int index, bool flag_axis_labels, double tick_size, double label_size, bool flag_names);
  void Plotting_GoF(int index, int num_Y, int num_X, TMatrixD matrix_pred_Y, TMatrixD matrix_data_Y, TMatrixD matrix_YY,
                    double val_chi2_noConstraint, TMatrixD matrix_Y_under_X, TMatrixD matrix_YY_under_XX, double val_chi2_wiConstraint);

  // Significance corrected by look elsewhere effect
  double GetChi2(TMatrixD matrix_pred_temp, TMatrixD matrix_meas_temp, TMatrixD matrix_syst_abscov_temp);
  // statistical variance of a bin (Pearson, with the DocDB-32520 low-count protection)
  static double get_stat_variance(double val_pred, double val_meas);
  // chi2 decomposition: smallest local p-value of the k most extreme epsilon_i (any k), and its frequentist global p-value
  double calculate_p_local_min(std::vector<double> p_bins);
  double calculate_frequentist_p_global(const std::vector<double>& p_bins, long num_universes);
  void Plotting_singlecase(TMatrixD matrix_pred_temp, TMatrixD matrix_meas_temp, TMatrixD matrix_syst_abscov_temp, bool saveFIG, TString ffstr, int index);

  // produceing pseudo-experiments
  void Set_Variations(int num_toy);

  // set input sample in to the minimization procedure
  void Set_toy_Asimov();
  void Set_toy_Variation(int itoy);
  void Set_measured_data();
  void Set_fakedata(TMatrixD matrix_fakedata);// 1, bins

  // minimization
  void Minimization_Lee_strength_FullCov(double Lee_initial_value, bool flag_fixed);

  // Feldman-Cousins approach
  void Exe_Feldman_Cousins(double Lee_true_low, double Lee_true_hgh, double step, int num_toy, int ifile);
  void Exe_Fledman_Cousins_Asimov(double Lee_true_low, double Lee_true_hgh, double step);
  void Exe_Fiedman_Cousins_Data(TMatrixD matrix_fakedata, double Lee_true_low, double Lee_true_hgh, double step);
};

#endif
