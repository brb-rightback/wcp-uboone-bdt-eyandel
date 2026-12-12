#include <iostream>
#include <fstream>

#include "WCPLEEANA/master_cov_matrix.h"
#include "WCPLEEANA/bayes.h"
#include "WCPLEEANA/cmd_options.h"

#include "TROOT.h"
#include "TApplication.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h" 
#include "TAxis.h"
#include "TLegend.h"
#include "TMath.h"
#include "TH1F.h"
#include "TFile.h"
#include "TTree.h"
#include "TStyle.h"
#include "TVectorD.h"

using namespace std;
using namespace LEEana;

int main( int argc, char** argv )
{
  
  if (argc < 2){
    std::cout << "./xf_cov_matrix -r[#sys 1-14]" << std::endl;
  }
  int run = 1; // run 1 ..
  int flag_spec_weights = 0;
  bool flag_osc = false;
  TString rw_filename = "./configurations/rw_cv_input.txt"; // -w: reweighting functions (runs 18, 19)
  TString gen_filename = "./configurations/gen_unisim_input.txt"; // -g: alternative samples of a generator unisim (runs >= 20)
  TString gen_input_filename = "./configurations/gen_sys_input.txt"; // -i: input files of a generator unisim (runs >= 20)
  TString rw_tag = "";                                       // -t: name of the reweighting systematic (output file name)
  argc = LEEana::join_option_values(argc, argv, 1); // also take "-x VALUE" for "-xVALUE"
  for (Int_t i=1;i!=argc;i++){
    switch(argv[i][1]){
    case 'r':
      run = atoi(&argv[i][2]); // which run period
      break;
    case 's':
      flag_spec_weights = atoi(&argv[i][2]);
      break;
    case 'o':
      flag_osc = atoi(&argv[i][2]);
      break;
    case 'w':
      rw_filename = &argv[i][2];
      break;
    case 't':
      rw_tag = &argv[i][2];
      break;
    case 'g':
      gen_filename = &argv[i][2];
      break;
    case 'i':
      gen_input_filename = &argv[i][2];
      break;
    }
  }

  // reweighting systematics (18, 19): the files of rw_sys_input.txt, without it those of xf_input.txt (#period 18 / 19, or 0:
  // the files of all knobs). One systematic per reweighting configuration (-w); with -t <name> its own output file
  // (XsFlux/cov_<run>_<name>.root), so several of them can be added in TLee ("Cov" rows of TLee_config.txt)
  TString xf_input_config_file = "./configurations/xf_input.txt";
  if ((run==18 || run==19) && std::ifstream("./configurations/rw_sys_input.txt").good()) xf_input_config_file = "./configurations/rw_sys_input.txt";
  // generator unisims (run >= 20, add_gen_unisim_config): the CV files to replace and the alternative samples (-g) of #period run
  // in gen_sys_input.txt (-i), the alternative samples also in xf_file_ch.txt; output the #outfile of the files of #period run (else XsFlux/cov_<run>.root), with -t <name> XsFlux/cov_<run>_<name>.root
  if (run>=20) xf_input_config_file = gen_input_filename;
  if (rw_tag == "" && rw_filename != "./configurations/rw_cv_input.txt" && (run==18 || run==19)){
    std::cout << "ERROR: -w " << rw_filename << " without -t <name>: give the reweighting systematic a name for its output file" << std::endl;
    exit(EXIT_FAILURE);
  }
  if ((run==18 || run==19 || run==0) && !std::ifstream(rw_filename.Data()).good()){
    std::cout << "ERROR: no reweighting configuration " << rw_filename << std::endl;
    exit(EXIT_FAILURE);
  }
  std::cout << "Reweighting configuration: " << rw_filename << (rw_tag != "" ? ", systematic " + rw_tag : TString("")) << std::endl;

  CovMatrix cov("./configurations/cov_input.txt", xf_input_config_file, "./configurations/xf_file_ch.txt", rw_filename);
  // cov.add_disabled_ch_name("BG_nueCC_FC_overlay");
  // cov.add_disabled_ch_name("BG_nueCC_PC_overlay");
  // cov.add_disabled_ch_name("BG_nueCC_FC_dirt");
  // cov.add_disabled_ch_name("BG_nueCC_PC_dirt");
  if (flag_osc) cov.add_osc_config();
  
  // special weights ...
  if (flag_spec_weights)    cov.init_spec_weights(2000,1000,0.2);
  
  if(run==18 || run==19) cov.add_rw_config(run);
  if(run>=20) cov.add_gen_unisim_config(gen_filename, run);
  cov.print_rw(cov.get_rw_info());

  // Get the file based on runno ...
  std::map<TString, std::tuple<int, int, TString, float, int, double, int> > map_inputfile_info = cov.get_map_inputfile_info();
  // Construct the histogram ...

  // outfilename ...
  TString outfile_name;

  TH1F *htemp;
  std::map<TString, TH1F*> map_histoname_hist;
  std::map<int, TH1F*> map_covch_hist;
  for (auto it = map_inputfile_info.begin(); it!=map_inputfile_info.end(); it++){
    TString input_filename = it->first;
    int filetype = std::get<0>(it->second);
    int period = std::get<1>(it->second);
    TString out_filename = std::get<2>(it->second);
    int file_no = std::get<4>(it->second);

    
    if (cov.use_xf_file(period, run)){
      // output: the #outfile_name of the file of this systematic number; for the files of all knobs (#period 0) the
      // XsFlux/cov_<run>.root read by TLee
      if (period == run) outfile_name = out_filename;
      else if (outfile_name == "") outfile_name = Form("./hist_rootfiles/XsFlux/cov_%d.root", run);
      std::vector< std::tuple<TString,  int, float, float, TString, TString, TString, TString > > histo_infos = cov.get_histograms(input_filename, 0);
      
      for (auto it1 = histo_infos.begin(); it1 != histo_infos.end(); it1++){
	TString histoname = std::get<0>(*it1);
	Int_t nbin = std::get<1>(*it1);
	float llimit = std::get<2>(*it1);
	float hlimit = std::get<3>(*it1);
	TString var_name = std::get<4>(*it1);
	TString ch_name = std::get<5>(*it1);
	TString add_cut = std::get<6>(*it1);
	TString weight = std::get<7>(*it1);
	
	//	std::cout << std::get<0>(*it1)  << " " << std::get<1>(*it1) << " " << std::get<4>(*it1) << " " << std::get<5>(*it1) << " " << std::get<6>(*it1) << " " << std::get<7>(*it1) << std::endl;
	htemp = new TH1F(histoname, histoname, nbin, llimit, hlimit);
	map_histoname_hist[histoname] = htemp;

	int covch = cov.get_covch_name(ch_name);
	if (map_covch_hist.find(covch) == map_covch_hist.end()){
	  TH1F *htemp1 = (TH1F*)htemp->Clone(Form("pred_covch_%d",covch));
	  map_covch_hist[covch] = htemp1;
	}
      }
      //  std::cout << input_filename << " " << filetype << " " << out_filename << std::endl; 
    }
  }
  if ((run==18 || run==19 || run>=20) && rw_tag != "") outfile_name = Form("./hist_rootfiles/XsFlux/cov_%d_%s.root", run, rw_tag.Data());
  std::cout << outfile_name << std::endl;
  TMatrixD* cov_add_mat = cov.get_add_cov_matrix();
  // create a covariance matrix for bootstrapping ...
  TMatrixD* cov_xf_mat = new TMatrixD(cov_add_mat->GetNrows(), cov_add_mat->GetNcols());
  TVectorD* vec_mean = new TVectorD(cov_add_mat->GetNrows());

  //std::cout << "test: " << std::endl;

  cov.gen_xf_cov_matrix(run, map_covch_hist, map_histoname_hist, vec_mean, cov_xf_mat);
  
  TMatrixD* frac_cov_xf_mat = new TMatrixD(cov_add_mat->GetNrows(), cov_add_mat->GetNcols());
  for (size_t i=0; i!= frac_cov_xf_mat->GetNrows(); i++){
    double val_1 = (*vec_mean)(i);
    for (size_t j=0; j!=frac_cov_xf_mat->GetNrows();j++){
      double val_2 = (*vec_mean)(j);
      double val = (*cov_xf_mat)(i,j);
      if (val_1 ==0 && val_2 == 0){
	(*frac_cov_xf_mat)(i,j) = 0;
      }else if (val_1 ==0 || val_2 ==0){
	if (val !=0){
	  if (i==j){
	    (*frac_cov_xf_mat)(i,j) = 0.;
	  }else{
	    (*frac_cov_xf_mat)(i,j) = 0;
	  }
	}else{
	  (*frac_cov_xf_mat)(i,j) = 0;
	}
      }else{
	(*frac_cov_xf_mat)(i,j) = val/val_1/val_2;
      }
    }
  }

  TFile *file = new TFile(outfile_name,"RECREATE");
  vec_mean->Write(Form("vec_mean_%d",run));
  cov_xf_mat->Write(Form("cov_xf_mat_%d",run));
  frac_cov_xf_mat->Write(Form("frac_cov_xf_mat_%d",run));
  
  // save central ... results ...
  // for (auto it = map_histoname_hist.begin(); it != map_histoname_hist.end(); it++){
  //  ((TH1F*)it->second)->SetDirectory(file);
  // }
  
  for (auto it = map_covch_hist.begin(); it != map_covch_hist.end(); it++){
    ((TH1F*)it->second)->SetDirectory(file);
  }
  
  file->Write();
  file->Close();
  
  return 0;
}
