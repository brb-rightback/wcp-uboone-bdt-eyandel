// Helpers shared by the blockwise unfolding apps (apps/make_cov_blockwise.cxx, convert_wiener_blockwise.cxx,
// print_xs_blockwise.cxx, plot_xs_blockwise.cxx): reading their input lists, the data statistical variance, chi2 with a
// pseudo-inverse, matrices <-> histograms, and the truth bin names of xs_real_bin.txt (groups, variables, ranges, labels).
// Header only.
#ifndef WCPLEEANA_BLOCKWISE_TOOLS_H
#define WCPLEEANA_BLOCKWISE_TOOLS_H

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TVectorD.h"
#include "TMatrixD.h"
#include "TDecompSVD.h"

namespace blockwise {

// ---------------------------------------------------------------------------------------------------------------------
// input lists: one entry per line, tokens separated by white space; empty lines and lines starting with # are skipped.
// Returns false (after a message) if the file cannot be read.
inline bool read_input_list(const TString& filename, std::vector<std::vector<std::string> >& lines)
{
  std::ifstream infile(filename.Data());
  if (!infile.good()){
    std::cout << "ERROR: cannot read " << filename << std::endl;
    return false;
  }
  std::string line;
  while (std::getline(infile, line)){
    std::istringstream ss(line);
    std::vector<std::string> tokens;
    std::string token;
    while (ss >> token) tokens.push_back(token);
    if (tokens.empty() || tokens[0][0] == '#') continue;
    lines.push_back(tokens);
  }
  return true;
}

// a line of an input list again as text (for error messages)
inline std::string join_tokens(const std::vector<std::string>& tokens)
{
  std::string out;
  for (size_t i = 0; i < tokens.size(); i++) out += (i ? " " : "") + tokens[i];
  return out;
}

// ---------------------------------------------------------------------------------------------------------------------
// data statistical variance of a bin with measurement meas and prediction pred, as TLee:
//   CNP, 3 / (1/meas + 2/pred) (pred/2 for meas = 0), the combined Neyman-Pearson variance of the Wiener-SVD inputs
//   (convert_wiener_sim.C);
//   with the low-count protection of TLee::get_stat_variance: for a measurement of 1-10 events and a prediction below
//   array_pred_protect[meas], the variance for which the chi2 equals the Poisson likelihood ratio (docDB 32520);
//   a prediction <= 0 has no CNP / Pearson variance: the measurement (1e-6 if it is 0 too), as TLee::get_stat_variance.
inline double data_stat_variance(double pred, double meas)
{
  static const double array_pred_protect[11] = {0, 0.461, 0.916, 1.382, 1.833, 2.298, 2.767, 3.225, 3.669, 4.141, 4.599};
  if (pred <= 0) return (meas > 0) ? meas : 1e-6;
  int int_meas = (int)(meas + 0.1);
  if (int_meas >= 1 && int_meas <= 10 && pred < array_pred_protect[int_meas]){
    double numerator = std::pow(pred - meas, 2);
    double denominator = 2 * (pred - meas + meas * std::log(meas / pred));
    return numerator / denominator;
  }
  if (meas == 0) return pred / 2.;
  return 3. / (1. / meas + 2. / pred);
}

// ---------------------------------------------------------------------------------------------------------------------
// chi2 = d^T V^-1 d of the bins idx, with the pseudo-inverse of V (singular values below 1e-12 of the largest dropped)
inline double chi2(const TVectorD& d, const TMatrixD& V, const std::vector<int>& idx)
{
  int n = idx.size();
  if (n == 0) return 0;
  TMatrixD Vs(n, n);
  TVectorD ds(n);
  for (int i = 0; i != n; i++){
    ds(i) = d(idx.at(i));
    for (int j = 0; j != n; j++) Vs(i, j) = V(idx.at(i), idx.at(j));
  }
  TDecompSVD svd(Vs);
  TMatrixD U = svd.GetU();
  TMatrixD Vv = svd.GetV();
  TVectorD sig = svd.GetSig();
  double smax = sig.GetNrows() ? sig(0) : 0;
  double val = 0;
  for (int k = 0; k != sig.GetNrows(); k++){
    if (sig(k) <= 1e-12 * smax) continue;
    double a = 0, b = 0;
    for (int i = 0; i != n; i++){
      a += U(i, k) * ds(i);
      b += Vv(i, k) * ds(i);
    }
    val += a * b / sig(k);
  }
  return val;
}

// ---------------------------------------------------------------------------------------------------------------------
// matrices and histograms
inline void histo_to_matrix(const TH2D* histo, TMatrixD& mat)
{
  for (Int_t i = 0; i < histo->GetNbinsX(); i++){
    for (Int_t j = 0; j < histo->GetNbinsY(); j++) mat(i, j) = histo->GetBinContent(i + 1, j + 1);
  }
}

// a matrix as a TH2D, bins 1 ... n centred on the integers (the convention of the wiener_example inputs)
inline TH2D* matrix_to_histo(const TString& name, const TMatrixD& mat)
{
  TH2D* h = new TH2D(name, name, mat.GetNrows(), 0.5, mat.GetNrows() + 0.5, mat.GetNcols(), 0.5, mat.GetNcols() + 0.5);
  for (Int_t i = 0; i != mat.GetNrows(); i++){
    for (Int_t j = 0; j != mat.GetNcols(); j++) h->SetBinContent(i + 1, j + 1, mat(i, j));
  }
  return h;
}

inline TH1D* vector_to_histo(const TString& name, const TVectorD& vec)
{
  TH1D* h = new TH1D(name, name, vec.GetNrows(), 0.5, vec.GetNrows() + 0.5);
  for (Int_t i = 0; i != vec.GetNrows(); i++) h->SetBinContent(i + 1, vec(i));
  return h;
}

// ---------------------------------------------------------------------------------------------------------------------
// truth bin names, e.g. numuCC.0p.inside.costheta.le.0.3.gt.0.Emu.le.250
// the truth bin names of an xs_real_bin.txt (bin, cut_file, name, constant, pot_err, target_err; ends with -1)
inline std::vector<TString> read_bin_names(const TString& filename)
{
  std::vector<TString> names;
  std::ifstream infile(filename.Data());
  std::string line;
  while (std::getline(infile, line)){
    std::istringstream ss(line);
    std::vector<std::string> t;
    std::string tok;
    while (ss >> tok) t.push_back(tok);
    if (t.size() < 3 || t[0][0] == '#') continue;
    if (t[0] == "-1") break;
    names.push_back(t[2].c_str());
  }
  return names;
}

// the group of a bin: the token after "numuCC." (0p, Np, 1p, ...), else "all"
inline TString bin_group(const TString& name)
{
  if (!name.BeginsWith("numuCC.")) return "all";
  TString rest = name(7, name.Length());
  Ssiz_t pos = rest.Index(".");
  return pos == kNPOS ? rest : TString(rest(0, pos));
}

// the part of a bin name after "numuCC.<group>.inside." ("" for a bin without a variable)
inline TString bin_rest(const TString& name)
{
  Ssiz_t pos = name.Index(".inside");
  if (pos == kNPOS) return name;
  TString rest = name(pos + 7, name.Length());
  if (rest.BeginsWith(".")) rest = rest(1, rest.Length());
  return rest;
}

// the variables of a bin name and the range of each: (variable, "(200, 250]" / "#leq200" / ">1600"), in the order of the
// name, e.g. two for costheta.le.0.3.gt.0.Emu.le.250. Edges may be decimal or negative: the name is split at the dots, a
// number is its token plus the next one if that is all digits; a token that is not le / gt / a number starts the next variable.
// None for a bin without a variable.
inline std::vector<std::pair<TString, TString> > bin_dims(const TString& name)
{
  std::vector<std::pair<TString, TString> > dims;
  TString rest = bin_rest(name);
  if (rest == "") return dims;
  TObjArray* tok = rest.Tokenize(".");
  std::vector<TString> t;
  for (int i = 0; i < tok->GetEntries(); i++) t.push_back(((TObjString*)tok->At(i))->GetString());
  delete tok;
  size_t i = 0;
  while (i < t.size()){
    TString var = t[i++];
    double le = 0, gt = 0;
    bool has_le = false, has_gt = false;
    while (i + 1 < t.size() && (t[i] == "le" || t[i] == "gt")){
      bool is_le = (t[i] == "le");
      TString num = t[i + 1];
      i += 2;
      if (i < t.size() && t[i].IsDigit()){ num += "." + t[i]; i++; }      // decimal edge, e.g. le.0.95
      if (is_le){ has_le = true; le = num.Atof(); }
      else { has_gt = true; gt = num.Atof(); }
    }
    TString lab = (has_le && has_gt) ? Form("(%g, %g]", gt, le) : has_le ? Form("#leq%g", le) : has_gt ? Form(">%g", gt) : "";
    dims.push_back(std::make_pair(var, lab));
  }
  return dims;
}

// the variable of a 1D bin name (e.g. Emu of Emu.le.250.gt.200), "" if none
inline TString bin_var(const TString& name)
{
  TString rest = bin_rest(name);
  Ssiz_t pos = rest.Index(".");
  return pos == kNPOS ? rest : TString(rest(0, pos));
}

// a short axis label of a bin: the range of a 1D bin, the group for a bin without a variable, the ranges of a bin of several
// variables separated by "|"
inline TString bin_label(const TString& name)
{
  std::vector<std::pair<TString, TString> > dims = bin_dims(name);
  if (dims.size() == 0) return bin_group(name);
  TString lab = dims.at(0).second;
  for (size_t d = 1; d < dims.size(); d++) lab += " | " + dims.at(d).second;
  return lab;
}

// short symbol of a variable (slice titles, multi-dimensional axis titles)
inline TString var_short(const TString& var)
{
  if (var == "Emu") return "E_{#mu}";
  if (var == "costheta") return "cos#theta_{#mu}";
  if (var == "pl") return "p_{L}^{#mu}";
  if (var == "pt") return "p_{T}^{#mu}";
  if (var == "Kp") return "K_{p}";
  if (var == "Ksum") return "#SigmaK_{p}";
  if (var == "costhetap") return "cos#theta_{p}";
  if (var == "costhetamup") return "cos#theta_{#mu p}";
  return var;
}

// x axis title of a variable
inline TString var_title(const TString& var)
{
  if (var == "Emu") return "true E_{#mu} [MeV]";
  if (var == "costheta") return "true cos#theta_{#mu}";
  if (var == "pl") return "true p_{L}^{#mu} [MeV/c]";
  if (var == "pt") return "true p_{T}^{#mu} [MeV/c]";
  if (var == "Kp") return "true leading proton KE [MeV]";
  if (var == "Ksum") return "true summed proton KE [MeV]";
  if (var == "costhetap") return "true cos#theta_{p}";
  if (var == "costhetamup") return "true cos#theta_{#mu p}";
  if (var == "") return "true 0p / Np";
  return "true " + var;
}

}  // namespace blockwise

#endif
