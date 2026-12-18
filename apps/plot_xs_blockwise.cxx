// Plots of a blockwise unfolding result (print_xs_blockwise): for every measurement, the unfolded cross section (total and
// statistical uncertainties) with the predictions of every generator smeared with the measurement's Ac (GENIE, the unfolding
// model, and the true cross sections of other samples, e.g. the fake-data generators), with the chi2/ndf of each against the
// result (total rotated covariance); combined and per group of bins (0p, Np, ... from the bin names). Also Ac, the covariance and
// correlation matrices (each measurement and all of them together, with the covariance between them) and the fractional
// uncertainty of each bin broken down into categories (statistics, MC statistics, GENIE XS, POT and targets, each reweighting
// systematic, generator unisims, flux, reinteraction, detector, dirt: whichever the result has).
//
//   ./plot_xs_blockwise -i<input list>
//
// input list (lines starting with # are comments):
//   results <results file>             the output of print_xs_blockwise (unf, cov_<component>, cor_tot, smear, model, hunf_<k>)
//   fakedata <label> | data <label>    the sample unfolded, for the legend: fake data of a generator (e.g. fakedata NuWro;
//                                      its own prediction is marked as the fake-data truth) or data (e.g. data Open data);
//                                      without it: data, "Data"
//   title <text>                       a line of text on every plot (e.g. the regularization)
//   meas <k> <name>                    the name of measurement k (from 1), for the file names (e.g. KEmuon_1d)
//   pred <label> <k> <merge_xs.root>   the true cross section of a sample for measurement k (vec_signal of its merge_xs.root),
//                                      smeared with Ac; GENIE (the unfolding model, "model" of the results) is always shown
//   out <directory>                    the plots: xs_<k>_<name>[_<group>].png, ac_*.png, cov_*.png, cor_*.png, unc_<k>_<name>.png,
//                                      plots.pdf (all of them) and chi2_summary.txt
// Units: those of the result (flux averaged, per argon, 1e-36 cm^2, differential in the bin widths).

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <algorithm>

#include "WCPLEEANA/cmd_options.h"
#include "WCPLEEANA/blockwise_tools.h"

#include "TROOT.h"
#include "TMath.h"
#include "TFile.h"
#include "TKey.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphAsymmErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TColor.h"
#include "TVectorD.h"
#include "TMatrixD.h"
#include "TDecompSVD.h"
#include "TSystem.h"
#include "TObjArray.h"
#include "TObjString.h"

using namespace std;

using namespace blockwise;   // chi2, read_input_list, bin_group, bin_dims, bin_var, bin_label, var_short, var_title

// the x axis label of bin i (from 0) of a measurement: its range for 1D bins, the bin number for multi-dimensional measurements
// (the slice plots show the ranges)
TString axis_label(TString name, int i, bool multi){
  return multi ? TString(Form("%d", i+1)) : bin_label(name);
}

// the category of a covariance component (the uncertainty breakdown)
TString category(TString comp){
  if (comp == "stat") return "Data statistics";
  if (comp == "mcstat") return "MC statistics";
  if (comp == "xs") return "GENIE cross section";
  if (comp == "pot" || comp == "target") return "POT and targets";
  if (comp.BeginsWith("rw_") || comp.BeginsWith("rwcor_")){
    TString tag = comp(comp.Index("_") + 1, comp.Length());
    if (tag == "pke") return "Proton KE reweighting";
    if (tag == "muon") return "Muon reweighting";
    if (tag == "eavail") return "Eavail reweighting";
    return "Reweighting " + tag;
  }
  if (comp == "gen20") return "GiBUU unisim";
  if (comp.BeginsWith("gen")) return "Generator unisim " + comp;
  if (comp == "flux") return "Flux";
  if (comp == "geant") return "Reinteraction";
  if (comp == "det") return "Detector";
  if (comp == "dirt") return "Dirt";
  return comp;
}

// a matrix as a TH2D over the bins idx (bin labels when given)
TH2D* matrix_histo(TString name, const TMatrixD& mat, const std::vector<int>& idx){
  int n = idx.size();
  TH2D *h = new TH2D(name, "", n, 0, n, n, 0, n);
  for (int i=0;i!=n;i++){
    for (int j=0;j!=n;j++) h->SetBinContent(i+1, j+1, mat(idx.at(i), idx.at(j)));
  }
  h->SetStats(0);
  return h;
}

void draw_text(TString title, TString sub){
  TLatex lt;
  lt.SetNDC();
  lt.SetTextSize(0.035);
  lt.DrawLatex(0.12, 0.955, title);
  lt.SetTextSize(0.028);
  lt.SetTextAlign(31);
  lt.DrawLatex(0.95, 0.955, sub);
}

int main( int argc, char** argv )
{
  TString input_filename = "./plot_input.txt";
  if (argc < 2){
    std::cout << "./plot_xs_blockwise -i[input list]" << std::endl;
    return 1;
  }
  argc = LEEana::join_option_values(argc, argv, 1); // also take "-x VALUE" for "-xVALUE"
  for (Int_t i=1;i!=argc;i++){
    switch(argv[i][1]){
    case 'i':
      input_filename = &argv[i][2];
      break;
    }
  }

  // the input list
  TString results_filename = "", title = "", out_dir = "./plots";
  bool is_fakedata = false;                                          // fake data (a generator) or data
  TString sample_label = "Data";
  std::map<int, TString> meas_names;
  std::vector<TString> pred_labels;                                  // in the order of the list
  std::map<TString, std::map<int, TString> > pred_files;             // label -> k -> merge_xs.root
  std::vector<std::vector<std::string> > input_lines;
  if (!read_input_list(input_filename, input_lines)) return 1;
  for (size_t l=0; l!=input_lines.size(); l++){
    const std::vector<std::string>& t = input_lines.at(l);
    std::vector<std::string> rest(t.begin() + 1, t.end());           // everything after the key
    if (t[0] == "results" && t.size() == 2) results_filename = t[1];
    else if ((t[0] == "fakedata" || t[0] == "data") && t.size() >= 2){
      is_fakedata = (t[0] == "fakedata");
      sample_label = join_tokens(rest);
    }
    else if (t[0] == "title") title = join_tokens(rest);
    else if (t[0] == "meas" && t.size() == 3) meas_names[atoi(t[1].c_str())] = t[2];
    else if (t[0] == "pred" && t.size() == 4){
      TString lab = t[1];
      if (std::find(pred_labels.begin(), pred_labels.end(), lab) == pred_labels.end()) pred_labels.push_back(lab);
      pred_files[lab][atoi(t[2].c_str())] = t[3];
    }
    else if (t[0] == "out" && t.size() == 2) out_dir = t[1];
    else{
      std::cout << "ERROR: cannot read the line \"" << join_tokens(t) << "\" of " << input_filename << std::endl;
      return 1;
    }
  }
  // the legend entry of the unfolded result
  TString result_label = is_fakedata ? "Fake data: " + sample_label : sample_label;

  // the result
  TFile *file = new TFile(results_filename);
  if (file->IsZombie()){
    std::cout << "ERROR: cannot open " << results_filename << std::endl;
    return 1;
  }
  TVectorD *unf = (TVectorD*)file->Get("unf");
  TVectorD *Ac_model = (TVectorD*)file->Get("Ac_model");
  TMatrixD *smear = (TMatrixD*)file->Get("smear");
  TMatrixD *cor_tot = (TMatrixD*)file->Get("cor_tot");
  TVectorD *vec_block_true = (TVectorD*)file->Get("vec_block_true");
  if (unf == 0 || Ac_model == 0 || smear == 0 || cor_tot == 0 || vec_block_true == 0){
    std::cout << "ERROR: " << results_filename << " is not an output of print_xs_blockwise" << std::endl;
    return 1;
  }
  int m = unf->GetNrows();
  int n_xs = vec_block_true->GetNrows();
  std::map<TString, TMatrixD*> map_cov;
  std::vector<TString> comp_names;
  TIter next(file->GetListOfKeys());
  TKey *key;
  while ((key = (TKey*)next())){
    TString name = key->GetName();
    if (!name.BeginsWith("cov_")) continue;
    TString comp = name(4, name.Length());
    if (map_cov.find(comp) != map_cov.end()) continue;
    map_cov[comp] = (TMatrixD*)file->Get(name);
    comp_names.push_back(comp);
  }
  if (map_cov.find("tot") == map_cov.end()){
    std::cout << "ERROR: no cov_tot in " << results_filename << std::endl;
    return 1;
  }
  TMatrixD &cov_tot = *map_cov["tot"];

  // blocks, bin names (the labels of hunf_<k>)
  std::vector<int> block_start, block_size;
  std::vector<TString> bin_names(m);
  int start = 0;
  for (int xs=0; xs<n_xs; xs++){
    int nb = (int)(*vec_block_true)(xs);
    block_start.push_back(start);
    block_size.push_back(nb);
    TH1D *h = (TH1D*)file->Get(Form("hunf_%d", xs+1));
    for (int i=0; i<nb; i++) bin_names.at(start+i) = h ? TString(h->GetXaxis()->GetBinLabel(i+1)) : TString(Form("bin %d", i+1));
    if (meas_names.find(xs+1) == meas_names.end()) meas_names[xs+1] = Form("meas%d", xs+1);
    start += nb;
  }

  // predictions: GENIE (the unfolding model, already smeared), the others smeared with Ac
  std::vector<TString> labels;
  std::map<TString, TVectorD> map_pred;
  labels.push_back("GENIE (MC)");
  map_pred["GENIE (MC)"].ResizeTo(m);
  map_pred["GENIE (MC)"] = *Ac_model;
  for (size_t p=0; p!=pred_labels.size(); p++){
    TString lab = pred_labels.at(p);
    TVectorD truth(m);
    bool complete = true;
    for (int xs=0; xs<n_xs; xs++){
      auto it = pred_files[lab].find(xs+1);
      if (it == pred_files[lab].end()){ complete = false; continue; }
      TFile tfile(it->second);
      TVectorD *vec = (TVectorD*)tfile.Get("vec_signal");
      if (vec == 0 || vec->GetNrows() != block_size.at(xs)){
        std::cout << "WARNING: no vec_signal with " << block_size.at(xs) << " bins in " << it->second << ", " << lab << " left out" << std::endl;
        complete = false;
        continue;
      }
      for (int i=0; i<block_size.at(xs); i++) truth(block_start.at(xs)+i) = (*vec)(i);
    }
    if (!complete) continue;
    TString l = (is_fakedata && lab == sample_label) ? lab + " (fake-data truth)" : lab;
    labels.push_back(l);
    map_pred[l].ResizeTo(m);
    map_pred[l] = (*smear) * truth;
  }
  int colors[8] = {kRed+1, kAzure+2, kGreen+2, kOrange+7, kMagenta+1, kCyan+2, kGray+2, kYellow+2};

  gSystem->mkdir(out_dir, kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetPaintTextFormat(".2f");
  TCanvas *c = new TCanvas("c", "c", 900, 700);
  TString pdf = out_dir + "/plots.pdf";
  c->Print(pdf + "[");
  std::ofstream summary(out_dir + "/chi2_summary.txt");
  summary << "chi2 / ndf of each prediction (smeared with Ac) against the unfolded " << result_label << " (total rotated covariance)";
  if (title != "") summary << ", " << title;
  summary << std::endl;

  // ---- cross sections: each measurement, combined and per group
  for (int xs=0; xs<n_xs; xs++){
    std::map<TString, std::vector<int> > groups;
    std::vector<TString> group_order;
    std::vector<int> all;
    for (int i=0; i<block_size.at(xs); i++){
      int ii = block_start.at(xs)+i;
      all.push_back(ii);
      TString g = bin_group(bin_names.at(ii));
      if (groups.find(g) == groups.end()) group_order.push_back(g);
      groups[g].push_back(ii);
    }
    std::vector<std::pair<TString, std::vector<int> > > scopes;
    scopes.push_back(std::make_pair(TString("all"), all));
    if (groups.size() > 1){
      for (size_t g=0; g!=group_order.size(); g++) scopes.push_back(std::make_pair(group_order.at(g), groups[group_order.at(g)]));
    }
    TString var = "";
    for (int i=0; i<block_size.at(xs) && var == ""; i++) var = bin_var(bin_names.at(block_start.at(xs)+i));
    // multi-dimensional measurement: the variables of its first bin of several variables (bins numbered on the combined plots,
    // lines between the slices of the first variable; the slice plots below)
    std::vector<TString> mvars;
    for (int i=0; i<block_size.at(xs) && mvars.size() == 0; i++){
      std::vector<std::pair<TString, TString> > dm = bin_dims(bin_names.at(block_start.at(xs)+i));
      if (dm.size() > 1) for (size_t d=0; d!=dm.size(); d++) mvars.push_back(dm.at(d).first);
    }
    bool multi = mvars.size() > 1;
    TString mtitle = "";
    if (multi){
      mtitle = "bin: " + var_short(mvars.at(0));
      for (size_t d=1; d<mvars.size(); d++) mtitle += " #times " + var_short(mvars.at(d));
    }

    for (size_t s=0; s!=scopes.size(); s++){
      const std::vector<int>& idx = scopes.at(s).second;
      TString scope = scopes.at(s).first;
      int n = idx.size();
      c->Clear();
      c->SetLeftMargin(0.12); c->SetRightMargin(0.05); c->SetBottomMargin(0.16); c->SetTopMargin(0.07);
      c->SetLogz(0);
      double ymax = 0;
      for (int i=0;i!=n;i++){
        int ii = idx.at(i);
        ymax = TMath::Max(ymax, (*unf)(ii) + TMath::Sqrt(TMath::Max(cov_tot(ii,ii), 0.)));
        for (size_t p=0; p!=labels.size(); p++) ymax = TMath::Max(ymax, map_pred[labels.at(p)](ii));
      }
      TH1D *frame = new TH1D(Form("frame_%d_%s", xs, scope.Data()), "", n, 0, n);
      for (int i=0;i!=n;i++) frame->GetXaxis()->SetBinLabel(i+1, (scope == "all" && !multi ? bin_group(bin_names.at(idx.at(i))) + " " : TString(""))
                                                           + axis_label(bin_names.at(idx.at(i)), idx.at(i) - block_start.at(xs), multi));
      frame->SetMaximum(ymax * 1.55);
      frame->SetMinimum(0);
      frame->GetYaxis()->SetTitle("#sigma per bin width [10^{-36} cm^{2} / Ar / unit]");
      frame->GetXaxis()->SetTitle((multi ? "true " + mtitle : var_title(var)) + (scope == "all" ? "" : " (" + scope + ")"));
      frame->GetXaxis()->SetTitleOffset(1.6);
      frame->GetXaxis()->SetLabelSize(n > 20 ? 0.025 : 0.035);
      frame->Draw();
      if (multi){                                     // dashed lines between the slices of the first variable (and the groups)
        TLine sl;
        sl.SetLineStyle(2);
        sl.SetLineColor(kGray+1);
        for (int i=1;i<n;i++){
          std::vector<std::pair<TString, TString> > a = bin_dims(bin_names.at(idx.at(i-1))), b = bin_dims(bin_names.at(idx.at(i)));
          if (bin_group(bin_names.at(idx.at(i-1))) != bin_group(bin_names.at(idx.at(i))) || a.size() == 0 || b.size() == 0
              || a.at(0).second != b.at(0).second) sl.DrawLine(i, 0, i, ymax * 1.2);
        }
      }
      TLegend *lg = new TLegend(0.14, 0.62, 0.94, 0.91);
      lg->SetBorderSize(0);
      lg->SetFillStyle(0);
      lg->SetTextSize(0.028);
      lg->SetNColumns(1);
      summary << meas_names[xs+1] << " " << scope << ":";
      for (size_t p=0; p!=labels.size(); p++){
        TH1D *h = new TH1D(Form("pred_%d_%s_%d", xs, scope.Data(), (int)p), "", n, 0, n);
        for (int i=0;i!=n;i++) h->SetBinContent(i+1, map_pred[labels.at(p)](idx.at(i)));
        h->SetLineColor(colors[p % 8]);
        h->SetLineWidth(2);
        h->SetLineStyle(labels.at(p).Contains("fake-data truth") ? 2 : 1);
        h->Draw("hist same");
        TVectorD d = *unf - map_pred[labels.at(p)];
        double x2 = chi2(d, cov_tot, idx);
        lg->AddEntry(h, Form("%s (Ac), #chi^{2}/ndf = %.1f/%d", labels.at(p).Data(), x2, n), "l");
        summary << "  " << labels.at(p) << " " << Form("%.2f/%d", x2, n);
      }
      summary << std::endl;
      // the unfolded result: total (outer) and statistical (inner) uncertainties
      TGraphAsymmErrors *gr = new TGraphAsymmErrors(n);
      TGraphAsymmErrors *gr_stat = new TGraphAsymmErrors(n);
      for (int i=0;i!=n;i++){
        int ii = idx.at(i);
        double et = TMath::Sqrt(TMath::Max(cov_tot(ii,ii), 0.));
        double es = map_cov.find("stat") != map_cov.end() ? TMath::Sqrt(TMath::Max((*map_cov["stat"])(ii,ii), 0.)) : 0;
        gr->SetPoint(i, i+0.5, (*unf)(ii));
        gr->SetPointError(i, 0, 0, et, et);
        gr_stat->SetPoint(i, i+0.5, (*unf)(ii));
        gr_stat->SetPointError(i, 0.15, 0.15, es, es);
      }
      gr->SetMarkerStyle(20); gr->SetMarkerSize(0.9); gr->SetLineWidth(2);
      gr_stat->SetLineWidth(2); gr_stat->SetFillStyle(0); gr_stat->SetLineColor(kBlack);
      gr->Draw("P same");
      gr_stat->Draw("[] same");
      lg->AddEntry(gr, result_label + ", unfolded (stat. #oplus syst.; [ ] stat.)", "pe");
      lg->Draw();
      draw_text(meas_names[xs+1] + (scope == "all" ? "" : ", " + scope), title);
      TString f = out_dir + Form("/xs_%d_", xs+1) + meas_names[xs+1] + (scope == "all" ? "" : "_" + scope);
      c->SaveAs(f + ".png");
      c->Print(pdf);
    }

    // multi-dimensional measurement: each group (0p, Np, ...) in slices of the first variable, one pad per slice with the last
    // variable on the x axis and the chi2/ndf of each prediction in the slice (its diagonal block of the covariance); the last pad:
    // the legend and the chi2/ndf of the group -> xs_<k>_<name>_<group>_slices.png
    if (multi){
      for (size_t g=0; g!=group_order.size(); g++){
        const std::vector<int>& gidx = groups[group_order.at(g)];
        std::vector<TString> slice_order;
        std::map<TString, std::vector<int> > slices;
        TString v1 = "", v2 = "";
        for (size_t i=0;i!=gidx.size();i++){
          std::vector<std::pair<TString, TString> > dm = bin_dims(bin_names.at(gidx.at(i)));
          if (dm.size() < 2) continue;                // e.g. the one 0p bin of the proton measurements
          v1 = dm.front().first; v2 = dm.back().first;
          if (slices.find(dm.front().second) == slices.end()) slice_order.push_back(dm.front().second);
          slices[dm.front().second].push_back(gidx.at(i));
        }
        int ns = slice_order.size();
        if (ns == 0) continue;
        int ncol = (int)TMath::Ceil(TMath::Sqrt(ns + 1.)), nrow = (ns + 1 + ncol - 1) / ncol;
        c->Clear();
        c->SetLeftMargin(0.12); c->SetRightMargin(0.05); c->SetBottomMargin(0.16); c->SetTopMargin(0.07);
        c->Divide(ncol, nrow, 0.002, 0.002);
        std::vector<TH1D*> hleg(labels.size(), (TH1D*)0);
        TGraphAsymmErrors *gleg = 0;
        for (int s=0; s<ns; s++){
          const std::vector<int>& idx = slices[slice_order.at(s)];
          int n = idx.size();
          TVirtualPad *pad = c->cd(s+1);
          pad->SetLeftMargin(0.17); pad->SetRightMargin(0.03); pad->SetBottomMargin(0.22); pad->SetTopMargin(0.11);
          double ymax = 0;
          for (int i=0;i!=n;i++){
            int ii = idx.at(i);
            ymax = TMath::Max(ymax, (*unf)(ii) + TMath::Sqrt(TMath::Max(cov_tot(ii,ii), 0.)));
            for (size_t p=0; p!=labels.size(); p++) ymax = TMath::Max(ymax, map_pred[labels.at(p)](ii));
          }
          TH1D *frame = new TH1D(Form("sframe_%d_%d_%d", xs, (int)g, s), "", n, 0, n);
          for (int i=0;i!=n;i++) frame->GetXaxis()->SetBinLabel(i+1, bin_dims(bin_names.at(idx.at(i))).back().second);
          frame->SetMaximum(ymax * (1.15 + 0.09 * labels.size()));
          frame->SetMinimum(0);
          frame->GetXaxis()->SetTitle(var_title(v2));
          frame->GetXaxis()->SetTitleSize(0.065);
          frame->GetXaxis()->SetTitleOffset(1.35);
          frame->GetXaxis()->SetLabelSize(n > 8 ? 0.06 : 0.075);
          frame->GetYaxis()->SetLabelSize(0.06);
          frame->Draw();
          TLatex lt;
          lt.SetNDC();
          lt.SetTextSize(0.07);
          lt.DrawLatex(0.19, 0.91, var_short(v1) + " " + slice_order.at(s));
          lt.SetTextAlign(33);
          lt.SetTextSize(0.06);
          summary << meas_names[xs+1] << " " << group_order.at(g) << " " << v1 << " " << slice_order.at(s) << ":";
          for (size_t p=0; p!=labels.size(); p++){
            TH1D *h = new TH1D(Form("spred_%d_%d_%d_%d", xs, (int)g, s, (int)p), "", n, 0, n);
            for (int i=0;i!=n;i++) h->SetBinContent(i+1, map_pred[labels.at(p)](idx.at(i)));
            h->SetLineColor(colors[p % 8]);
            h->SetLineWidth(2);
            h->SetLineStyle(labels.at(p).Contains("fake-data truth") ? 2 : 1);
            h->Draw("hist same");
            hleg.at(p) = h;
            TVectorD d = *unf - map_pred[labels.at(p)];
            double x2 = chi2(d, cov_tot, idx);
            lt.SetTextColor(colors[p % 8]);
            lt.DrawLatex(0.96, 0.87 - 0.075 * p, Form("%.1f/%d", x2, n));
            summary << "  " << labels.at(p) << " " << Form("%.2f/%d", x2, n);
          }
          summary << std::endl;
          TGraphAsymmErrors *gr = new TGraphAsymmErrors(n);
          TGraphAsymmErrors *gr_stat = new TGraphAsymmErrors(n);
          for (int i=0;i!=n;i++){
            int ii = idx.at(i);
            double et = TMath::Sqrt(TMath::Max(cov_tot(ii,ii), 0.));
            double es = map_cov.find("stat") != map_cov.end() ? TMath::Sqrt(TMath::Max((*map_cov["stat"])(ii,ii), 0.)) : 0;
            gr->SetPoint(i, i+0.5, (*unf)(ii));
            gr->SetPointError(i, 0, 0, et, et);
            gr_stat->SetPoint(i, i+0.5, (*unf)(ii));
            gr_stat->SetPointError(i, 0.15, 0.15, es, es);
          }
          gr->SetMarkerStyle(20); gr->SetMarkerSize(0.7); gr->SetLineWidth(2);
          gr_stat->SetLineWidth(2); gr_stat->SetFillStyle(0); gr_stat->SetLineColor(kBlack);
          gr->Draw("P same");
          gr_stat->Draw("[] same");
          gleg = gr;
        }
        // the legend pad: the predictions with the chi2/ndf of the whole group
        c->cd(ns+1);
        TLegend *lg = new TLegend(0.03, 0.05, 0.97, 0.80);
        lg->SetBorderSize(0);
        lg->SetFillStyle(0);
        lg->SetTextSize(0.055);
        for (size_t p=0; p!=labels.size(); p++){
          TVectorD d = *unf - map_pred[labels.at(p)];
          lg->AddEntry(hleg.at(p), Form("%s (Ac), %s #chi^{2}/ndf = %.1f/%d", labels.at(p).Data(), group_order.at(g).Data(),
                                        chi2(d, cov_tot, gidx), (int)gidx.size()), "l");
        }
        lg->AddEntry(gleg, result_label + " (stat. #oplus syst.; [ ] stat.)", "pe");
        lg->Draw();
        TLatex lt;
        lt.SetNDC();
        lt.SetTextSize(0.065);
        lt.DrawLatex(0.04, 0.90, meas_names[xs+1] + ", " + group_order.at(g) + ", slices of " + var_short(v1));
        lt.SetTextSize(0.05);
        lt.DrawLatex(0.04, 0.83, title + " (numbers: #chi^{2}/ndf in the slice)");
        TString f = out_dir + Form("/xs_%d_", xs+1) + meas_names[xs+1] + "_" + group_order.at(g) + "_slices";
        c->SaveAs(f + ".png");
        c->Print(pdf);
        c->Clear();
        c->cd();
      }
    }
  }
  // every measurement together
  {
    std::vector<int> all;
    for (int i=0;i!=m;i++) all.push_back(i);
    summary << "all measurements:";
    for (size_t p=0; p!=labels.size(); p++){
      TVectorD d = *unf - map_pred[labels.at(p)];
      summary << "  " << labels.at(p) << " " << Form("%.2f/%d", chi2(d, cov_tot, all), m);
    }
    summary << std::endl;
  }

  // ---- matrices: Ac, covariance, correlation; each measurement and all together (lines at the block boundaries)
  for (int xs=-1; xs<n_xs; xs++){
    std::vector<int> idx;
    if (xs < 0){ for (int i=0;i!=m;i++) idx.push_back(i); }
    else { for (int i=0;i!=block_size.at(xs);i++) idx.push_back(block_start.at(xs)+i); }
    TString tag = xs < 0 ? TString("all") : Form("%d_", xs+1) + meas_names[xs+1];
    TString ttl = xs < 0 ? TString("all measurements") : meas_names[xs+1];
    const char* what[3] = {"ac", "cov", "cor"};
    for (int w=0; w<3; w++){
      if (w == 0 && xs < 0) continue;                 // Ac is block diagonal: per measurement
      TMatrixD& mat = (w == 0) ? *smear : (w == 1) ? cov_tot : *cor_tot;
      TH2D *h = matrix_histo(Form("h_%s_%s", what[w], tag.Data()), mat, idx);
      c->Clear();
      c->SetLeftMargin(0.12); c->SetRightMargin(0.15); c->SetBottomMargin(0.12); c->SetTopMargin(0.07);
      if (w == 2){ gStyle->SetPalette(kLightTemperature); h->SetMinimum(-1); h->SetMaximum(1); }
      else gStyle->SetPalette(kBird);
      h->GetXaxis()->SetTitle("truth bin");
      h->GetYaxis()->SetTitle("truth bin");
      h->Draw("colz");
      if (xs < 0){
        TLine l;
        l.SetLineColor(kBlack);
        l.SetLineWidth(2);
        for (int b=1; b<n_xs; b++){
          l.DrawLine(block_start.at(b), 0, block_start.at(b), m);
          l.DrawLine(0, block_start.at(b), m, block_start.at(b));
        }
      }
      draw_text(TString(w == 0 ? "A_{c}" : w == 1 ? "Covariance [(10^{-36} cm^{2}/Ar/unit)^{2}]" : "Correlation") + ", " + ttl, title);
      c->SaveAs(out_dir + "/" + what[w] + "_" + tag + ".png");
      c->Print(pdf);
    }
  }

  // ---- fractional uncertainty of each bin, by category
  std::vector<TString> cats;
  std::map<TString, TMatrixD> map_cat;
  for (size_t k=0; k!=comp_names.size(); k++){
    if (comp_names.at(k) == "tot") continue;
    TString cat = category(comp_names.at(k));
    if (map_cat.find(cat) == map_cat.end()){
      cats.push_back(cat);
      map_cat[cat].ResizeTo(m, m);
      map_cat[cat].Zero();
    }
    map_cat[cat] += *map_cov[comp_names.at(k)];
  }
  gStyle->SetPalette(kBird);
  for (int xs=0; xs<n_xs; xs++){
    int n = block_size.at(xs);
    bool multi = false;                               // multi-dimensional measurement: numbered bins (as its cross-section plots)
    for (int i=0; i<n && !multi; i++) multi = bin_dims(bin_names.at(block_start.at(xs)+i)).size() > 1;
    c->Clear();
    c->SetLeftMargin(0.12); c->SetRightMargin(0.05); c->SetBottomMargin(0.16); c->SetTopMargin(0.07);
    TH1D *htot = new TH1D(Form("unc_tot_%d", xs), "", n, 0, n);
    for (int i=0;i!=n;i++){
      int ii = block_start.at(xs)+i;
      htot->SetBinContent(i+1, (*unf)(ii) != 0 ? TMath::Sqrt(TMath::Max(cov_tot(ii,ii), 0.))/TMath::Abs((*unf)(ii)) : 0);
      htot->GetXaxis()->SetBinLabel(i+1, multi ? axis_label(bin_names.at(ii), i, true) : bin_group(bin_names.at(ii)) + " " + bin_label(bin_names.at(ii)));
    }
    htot->SetLineColor(kBlack);
    htot->SetLineWidth(3);
    htot->SetMinimum(0);
    htot->SetMaximum(htot->GetMaximum() * 1.6);
    htot->GetYaxis()->SetTitle("fractional uncertainty");
    htot->GetXaxis()->SetLabelSize(n > 20 ? 0.025 : 0.035);
    htot->Draw("hist");
    TLegend *lg = new TLegend(0.14, 0.68, 0.94, 0.91);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.028);
    lg->SetNColumns(2);
    lg->AddEntry(htot, "Total", "l");
    for (size_t k=0; k!=cats.size(); k++){
      TH1D *h = new TH1D(Form("unc_%d_%d", xs, (int)k), "", n, 0, n);
      for (int i=0;i!=n;i++){
        int ii = block_start.at(xs)+i;
        h->SetBinContent(i+1, (*unf)(ii) != 0 ? TMath::Sqrt(TMath::Max(map_cat[cats.at(k)](ii,ii), 0.))/TMath::Abs((*unf)(ii)) : 0);
      }
      h->SetLineColor(colors[k % 8]);
      h->SetLineWidth(2);
      h->SetLineStyle(k < 8 ? 1 : 2);
      h->Draw("hist same");
      lg->AddEntry(h, cats.at(k), "l");
    }
    lg->Draw();
    draw_text("Fractional uncertainty, " + meas_names[xs+1] + " (" + result_label + ")", title);
    c->SaveAs(out_dir + Form("/unc_%d_", xs+1) + meas_names[xs+1] + ".png");
    c->Print(pdf);
  }

  c->Print(pdf + "]");
  summary.close();
  std::cout << "saved the plots in " << out_dir << " (plots.pdf, chi2_summary.txt)" << std::endl;
  return 0;
}
