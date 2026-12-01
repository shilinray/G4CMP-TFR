//------------------------------------------------------------------
//
// PCE_Analysis_TFR.C
//
// Phonon collection efficiency (PCE) analysis of the TFR scans:
//   Mems_PCEStudy()        2D PCE map of the 2CM5G MEMS scan (run_mems.sh)
//   NumSensors_PCEStudy()  PCE vs number of sensors (and vs chip area) of
//                          the SQUAT and lQPD scans (run_numsensors.sh)
//   KID_PCEStudy()         PCE vs number of KIDs: OW11, 80KID, 140KID
//                          (run_pce_OW11.sh, run_pce_KID.sh)
//
// Metric:
//     PCE = (sum of the energy of the quasiparticles counted in the sensor
//           volumes) / (sum of the energy of all primaries)
// A quasiparticle (QP) is counted once (per track and event), the first time
// its energy is within 1% of the gap (E <= 1.01 * gap) while it is in a
// sensor ("shunt") volume; its energy at that moment is what is summed. This
// is written by QuasiparticleSteppingAction::RecordQPNearGap to
// QPHits_*.txt (hits-file format), next to the Hits_*.txt of the run. The
// phonon hits (Hits_*.txt) are not used for the PCE, and runs made before this
// file existed have to be repeated.
// The last column of QPHits_*.txt says whether the QP descends from a
// recombination phonon (a phonon created by qpRecombination, or anything
// descended from one). The studies also plot the PCE split into the part from
// QPs with a recombination in their ancestry ("recombination") and the rest
// ("no recombination"): *_RecombSplit_* files.
//
// Input: the QPHits_*.txt / Primary_*.txt files written by the runs (positions
// in mm, energies in eV). They are on the cluster under
//     /sdf/home/s/shilin/mycode/
// (not in git). Run this macro there, or copy the 261129_run_* folders to your
// computer and point the macro at the parent folder: the data folder is the
// first argument, else the environment variable G4CMP_DATA_DIR, else the
// cluster path above. Expected layout:
//   <data>/261129_run_mems_2CM5G/MEMS_2CM5G_SW|PF/QPHits_ix<i>_iy<j>.txt
//   <data>/261129_run_numsensors_TFR/SQUAT_Al_Nb_PF|lQPD_Al_Nb_PF/QPHits_Al200_ns<N>.txt
//   <data>/261129_run_pce/PCE_OW11/QPHits_OW11.txt
//   <data>/261129_run_pce/PCE_KID/QPHits_80KID.txt, QPHits_140KID.txt
// (each with the matching Primary_*.txt).
//
// All plots are saved as .jpg in the output folder (default PCE_plots).
//
// Usage (batch, from this folder):
//   root -l -b -q 'PCE_Analysis_TFR.C'                       // everything
//   root -l -b -q 'PCE_Analysis_TFR.C("/path/to/data")'
//   root -l -b -q 'PCE_Analysis_TFR.C+("", "PCE_plots", "mems")'  // one study:
//                                              // "mems", "numsensors" or "kids"
//
//------------------------------------------------------------------

//C++ includes
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

//ROOT includes
#include "TCanvas.h"
#include "TColor.h"
#include "TGraph.h"
#include "TH2F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

namespace PCEAnalysis {

//---------------------------------------------------------------------------------------
// Where the data is: argument, else $G4CMP_DATA_DIR, else the cluster folder
std::string ResolveDataRoot(const std::string& dataRoot)
{
  if (!dataRoot.empty()) return dataRoot;
  const char* env = std::getenv("G4CMP_DATA_DIR");
  if (env && std::string(env).size() > 0) return env;
  return "/sdf/home/s/shilin/mycode";
}

//---------------------------------------------------------------------------------------
// Result of one run (one Primary file + one QPHits file)
struct PCEResult
{
  bool ok = false;
  double pce = 0.;		// fraction (0..1)
  int nEvents = 0;
  int nHits = 0;
  double totalPrimaryEnergy_eV = 0.;
  double totalHitEnergy_eV = 0.;
  double totalRecombEnergy_eV = 0.;	// part of it from recombination lineage
  double pceRecomb = 0.;		// fractions (0..1) of the primary energy
  double pceOther = 0.;
  double primX_mm = 0.;		// position of the last primary (mems: all equal)
  double primY_mm = 0.;
};

//---------------------------------------------------------------------------------------
// The header lines of both files start with "Run"; all the other lines are
// whitespace separated numbers:
//   primary: runID eventID particle energy[eV] X Y Z T
//   QPHits:  runID eventID trackID particle startE startX startY startZ startT
//            eDep[eV] weight endX endY endZ endT fromRecombination(0/1)
PCEResult ComputePCE(const std::string& primaryFilename, const std::string& hitsFilename)
{
  PCEResult res;
  std::ifstream primFile(primaryFilename.c_str());
  std::ifstream hitFile(hitsFilename.c_str());
  if (!primFile.is_open() || !hitFile.is_open()) return res;

  typedef std::pair<int,int> EventKey;		// (runID, eventID)
  std::map<EventKey, double> primaryEnergy;	// eV
  std::map<EventKey, double> hitEnergy;		// eV

  std::string line;
  while (std::getline(primFile, line)) {
    if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
    if (line.find("Run") != std::string::npos) continue;
    std::istringstream iss(line);
    int run, event;
    std::string particle;
    double energy, x, y, z, t;
    if (!(iss >> run >> event >> particle >> energy >> x >> y >> z >> t)) continue;
    primaryEnergy[EventKey(run, event)] += energy;
    res.primX_mm = x;
    res.primY_mm = y;
  }

  while (std::getline(hitFile, line)) {
    if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
    if (line.find("Run") != std::string::npos) continue;
    std::istringstream iss(line);
    int run, event, track;
    std::string particle;
    double startE, sx, sy, sz, st, eDep, weight, ex, ey, ez, et;
    if (!(iss >> run >> event >> track >> particle >> startE >> sx >> sy >> sz >> st
              >> eDep >> weight >> ex >> ey >> ez >> et)) continue;
    int fromRecombination = 0;		// last column (missing in old files)
    iss >> fromRecombination;
    if (fromRecombination) res.totalRecombEnergy_eV += eDep;
    hitEnergy[EventKey(run, event)] += eDep;
    res.totalHitEnergy_eV += eDep;
    ++res.nHits;
  }

  res.nEvents = (int)primaryEnergy.size();
  for (std::map<EventKey,double>::const_iterator it = primaryEnergy.begin();
       it != primaryEnergy.end(); ++it) {
    res.totalPrimaryEnergy_eV += it->second;
  }
  if (res.nEvents == 0 || res.totalPrimaryEnergy_eV <= 0.) return res;

  res.pce = res.totalHitEnergy_eV / res.totalPrimaryEnergy_eV;
  res.pceRecomb = res.totalRecombEnergy_eV / res.totalPrimaryEnergy_eV;
  res.pceOther = res.pce - res.pceRecomb;

  res.ok = true;
  return res;
}

//---------------------------------------------------------------------------------------
void SaveJpg(TCanvas* canvas, const std::string& outDir, const std::string& name)
{
  gSystem->mkdir(outDir.c_str(), true);
  const std::string path = outDir + "/" + name + ".jpg";
  canvas->SaveAs(path.c_str());
  std::cout << "Saved " << path << std::endl;
}

void StyleGraph(TGraph* g, int color, int markerStyle = 20)
{
  g->SetLineColor(color);
  g->SetMarkerColor(color);
  g->SetLineWidth(2);
  g->SetMarkerStyle(markerStyle);
  g->SetMarkerSize(1.0);
}

// PCE [%] split into total / recombination lineage / no recombination, vs x
void SaveSplitPlot(const std::string& outDir, const std::string& name,
                   const std::string& title, const std::vector<double>& x,
                   const std::vector<double>& total, const std::vector<double>& recomb,
                   const std::vector<double>& other, bool logx = false)
{
  if (x.empty()) return;
  TMultiGraph* mg = new TMultiGraph(("mg_" + name).c_str(), title.c_str());
  TLegend* leg = new TLegend(0.55, 0.72, 0.88, 0.88);
  leg->SetBorderSize(1);
  leg->SetFillStyle(0);
  const std::vector<double>* ys[3] = {&total, &recomb, &other};
  const char* labels[3] = {"total", "from recombination", "no recombination"};
  const int colors[3] = {kBlack, kRed + 1, kBlue + 1};
  for (int i = 0; i < 3; ++i) {
    TGraph* g = new TGraph((int)x.size(), x.data(), ys[i]->data());
    StyleGraph(g, colors[i], 20 + i);
    mg->Add(g, "LP");
    leg->AddEntry(g, labels[i], "lp");
  }
  TCanvas* c = new TCanvas(("c_" + name).c_str(), title.c_str(), 900, 700);
  c->SetGrid();
  if (logx) c->SetLogx();
  mg->Draw("A");
  leg->Draw();
  SaveJpg(c, outDir, name);
  delete c;
}

} // namespace PCEAnalysis


//---------------------------------------------------------------------------------------
// 2D PCE map of the 2CM5G MEMS scan (run_mems.sh -> mems.sh -> memsStudy_2CM5G.mac):
// one run per point of a grid_size x grid_size grid over the 2.2 cm x 2.2 cm
// chip, with the primaries at that point. One map per loss configuration
// (SW loss and PF loss): x = X [mm], y = Y [mm], z = PCE [%]. Saves
// Mems_PCE_<config>.jpg and Mems_PCE_table_<config>.txt.
//---------------------------------------------------------------------------------------
void Mems_PCEStudy(std::string dataRoot = "", std::string outDir = "PCE_plots",
                   int grid_size = 25, double chipHalfWidth_mm = 11.0)
{
  using namespace PCEAnalysis;
  const std::string baseRunDir = ResolveDataRoot(dataRoot) + "/261129_run_mems_2CM5G";

  struct Config {
    std::string dirName;
    std::string label;
  };
  const std::vector<Config> configs = {
    {"MEMS_2CM5G_SW", "side-wall loss (0.02)"},
    {"MEMS_2CM5G_PF", "polished-face loss (0.0025)"},
  };

  gStyle->SetOptStat(0);
  gStyle->SetPalette(kViridis);

  for (size_t iCfg = 0; iCfg < configs.size(); ++iCfg) {
    const Config& cfg = configs[iCfg];
    const std::string baseDir = baseRunDir + "/" + cfg.dirName;

    TH2F* h_pce = new TH2F(
        TString::Format("h_pce_%s", cfg.dirName.c_str()),
        TString::Format("2CM5G PCE map, %s;X [mm];Y [mm];PCE [%%]", cfg.label.c_str()),
        grid_size, -chipHalfWidth_mm, chipHalfWidth_mm,
        grid_size, -chipHalfWidth_mm, chipHalfWidth_mm);
    h_pce->SetDirectory(nullptr);
    TH2F* h_frac = (TH2F*)h_pce->Clone(TString::Format("h_recombfrac_%s", cfg.dirName.c_str()));
    h_frac->SetDirectory(nullptr);
    h_frac->SetTitle(TString::Format(
        "2CM5G: share of the PCE from recombination lineage, %s;X [mm];Y [mm];[%% of PCE]",
        cfg.label.c_str()));

    gSystem->mkdir(outDir.c_str(), true);
    std::ofstream tableOut(TString::Format("%s/Mems_PCE_table_%s.txt", outDir.c_str(),
                                           cfg.dirName.c_str()).Data());
    tableOut << "ix\tiy\tX[mm]\tY[mm]\tnEvents\tPCE[%]\n";

    int nMissing = 0;
    double sumPCE = 0.;
    int nFilled = 0;
    for (int ix = 0; ix < grid_size; ++ix) {
      for (int iy = 0; iy < grid_size; ++iy) {
        const std::string tag = "ix" + std::to_string(ix) + "_iy" + std::to_string(iy);
        const PCEResult r = ComputePCE(baseDir + "/Primary_" + tag + ".txt",
                                       baseDir + "/QPHits_" + tag + ".txt");
        if (!r.ok) {
          ++nMissing;
          continue;
        }
        // All primaries of a run start at the same grid point
        h_pce->Fill(r.primX_mm, r.primY_mm, 100. * r.pce);
        if (r.pce > 0.) h_frac->Fill(r.primX_mm, r.primY_mm, 100. * r.pceRecomb / r.pce);
        tableOut << ix << "\t" << iy << "\t" << r.primX_mm << "\t" << r.primY_mm << "\t"
                 << r.nEvents << "\t" << 100. * r.pce << "\n";
        sumPCE += 100. * r.pce;
        ++nFilled;
      }
    }

    if (nFilled == 0) {
      std::cerr << "Mems_PCEStudy: no files found in " << baseDir << std::endl;
      delete h_pce;
      continue;
    }
    if (nMissing > 0) {
      std::cerr << "Mems_PCEStudy (" << cfg.dirName << "): " << nMissing << " of "
                << grid_size * grid_size << " grid points have no data (left blank)." << std::endl;
    }
    std::cout << "Mems_PCEStudy (" << cfg.dirName << "): mean PCE over " << nFilled
              << " grid points = " << sumPCE / nFilled << " %" << std::endl;

    TCanvas* c = new TCanvas(TString::Format("c_mems_%s", cfg.dirName.c_str()),
                             "2CM5G PCE map", 900, 750);
    c->SetRightMargin(0.18);
    h_pce->GetZaxis()->SetTitleOffset(1.3);
    h_pce->Draw("COLZ");
    SaveJpg(c, outDir, "Mems_PCE_" + cfg.dirName);
    h_frac->GetZaxis()->SetTitleOffset(1.3);
    h_frac->SetMinimum(0.);
    h_frac->SetMaximum(100.);
    h_frac->Draw("COLZ");
    SaveJpg(c, outDir, "Mems_RecombSplit_" + cfg.dirName);
    delete c;
    delete h_pce;
    delete h_frac;
  }
}


//---------------------------------------------------------------------------------------
// PCE vs number of sensors for the scan of run_numsensors.sh (the chip area is
// 1 cm^2 / numsensors). The SQUAT and lQPD builds write into different folders,
// so both are drawn here (a device with no data is skipped):
//   PCE_vs_NumSensors.jpg           PCE [%] vs number of sensors
//   PCE_vs_ChipArea.jpg             PCE [%] vs chip area [cm^2]
//   ResDeposited_<device>.jpg       resolution on the deposited energy vs number
//                                   of sensors for single-sensor absorbed-energy
//                                   resolutions of 100 to 900 meV:
//                                   res_deposited(N) = res_absorbed * sqrt(N) / PCE
//   PCE_table_<device>.txt          the numbers
//---------------------------------------------------------------------------------------
void NumSensors_PCEStudy(std::string dataRoot = "", std::string outDir = "PCE_plots")
{
  using namespace PCEAnalysis;
  const int al = 200;	// Al_z of run_numsensors.sh (part of the file names)
  const std::vector<int> numSensors = {1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100,
                                       125, 150, 175, 200, 225, 250, 275, 300, 330, 360, 390, 420};
  const std::string baseRunDir = ResolveDataRoot(dataRoot) + "/261129_run_numsensors_TFR";

  struct Config {
    std::string directory;
    std::string label;
    Color_t color;
    double patternArea_mm2;	// > 0: the split plot uses the surface coverage as x axis
  };
  // Footprint of the lQPD measured from the geometry code (feedline to the
  // bottom of the absorber, without the full-width ground plane strip):
  // 0.740 mm (x) x 0.992 mm (y)
  const double lQPDArea_mm2 = 0.740 * 0.992;
  const std::vector<Config> configs = {
    {"SQUAT_Al_Nb_PF", "SQUAT (polished-face loss)", kBlue + 1, 0.},
    {"SQUATprim_Al_Nb_PF", "SQUAT analytic (polished-face loss)", kGreen + 2, 0.},
    {"lQPD_Al_Nb_PF", "lQPD (polished-face loss)", kRed + 1, lQPDArea_mm2},
  };

  // Resolution on the energy absorbed by a single sensor [eV]: 100 meV to 1 eV in 200 meV steps
  std::vector<double> resAbsorbed_eV;
  for (double r = 0.1; r <= 1.0 + 1e-9; r += 0.2) resAbsorbed_eV.push_back(r);
  const int resColors[] = {kBlack, kRed, kBlue, kGreen + 2, kMagenta + 1,
                           kOrange + 7, kCyan + 2, kViolet, kPink + 7, kAzure + 2};

  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir.c_str(), true);

  TMultiGraph* mg_ns = new TMultiGraph(
      "mg_pce_vs_numSensors", "Phonon Collection Efficiency vs Number of Sensors;Number of sensors;PCE [%]");
  TMultiGraph* mg_area = new TMultiGraph(
      "mg_pce_vs_area", "Phonon Collection Efficiency vs Chip Area;Chip area [cm^{2}];PCE [%]");
  TLegend* leg_ns = new TLegend(0.60, 0.78, 0.88, 0.88);
  TLegend* leg_area = new TLegend(0.60, 0.78, 0.88, 0.88);
  for (TLegend* l : {leg_ns, leg_area}) {
    l->SetBorderSize(1);
    l->SetFillStyle(0);
  }

  int nDrawn = 0;
  for (const Config& config : configs) {
    std::vector<double> sensors, areas, pces, pcesRecomb, pcesOther;
    const std::string runDir = baseRunDir + "/" + config.directory;

    for (int ns : numSensors) {
      const std::string tag = "Al" + std::to_string(al) + "_ns" + std::to_string(ns);
      const PCEResult r = ComputePCE(runDir + "/Primary_" + tag + ".txt",
                                     runDir + "/QPHits_" + tag + ".txt");
      if (!r.ok) {
        std::cerr << "Skipping ns=" << ns << " for " << config.label
                  << ": missing or empty primary/hit file in " << runDir << std::endl;
        continue;
      }
      sensors.push_back(ns);
      areas.push_back(1.0 / ns);	// chip area [cm^2] = (2 * 0.5 cm / sqrt(ns))^2
      pces.push_back(100. * r.pce);
      pcesRecomb.push_back(100. * r.pceRecomb);
      pcesOther.push_back(100. * r.pceOther);
      std::cout << config.label << "  ns=" << ns << "  PCE=" << 100. * r.pce << " %" << std::endl;
    }
    if (sensors.empty()) continue;
    ++nDrawn;

    {
      std::ofstream tableOut(TString::Format("%s/PCE_table_%s.txt", outDir.c_str(),
                                             config.directory.c_str()).Data());
      tableOut << "NumSensors\tArea[cm2]\tPCE[%]\tPCE_recombination[%]\tPCE_no_recombination[%]\n";
      for (size_t i = 0; i < sensors.size(); ++i) {
        tableOut << (int)sensors[i] << "\t" << areas[i] << "\t" << pces[i] << "\t"
                 << pcesRecomb[i] << "\t" << pcesOther[i] << "\n";
      }
    }
    if (config.patternArea_mm2 > 0.) {
      // Surface coverage [%] = pattern area / chip area, chip area = 100 mm^2 / ns
      std::vector<double> coverage;
      for (double ns : sensors) coverage.push_back(100. * config.patternArea_mm2 * ns / 100.);
      SaveSplitPlot(outDir, "PCE_RecombSplit_" + config.directory,
                    "Energy Collection Efficiency for Large Absorber QPD"
                    ";Surface coverage [%];Energy Collection Efficiency [%]",
                    coverage, pces, pcesRecomb, pcesOther);
    } else {
      SaveSplitPlot(outDir, "PCE_RecombSplit_" + config.directory,
                    "PCE from recombination phonons vs the rest (" + config.label +
                    ");Number of sensors;PCE [%]",
                    sensors, pces, pcesRecomb, pcesOther);
    }

    TGraph* g_ns = new TGraph((int)sensors.size(), sensors.data(), pces.data());
    g_ns->SetName(TString::Format("g_pce_vs_ns_%s", config.directory.c_str()));
    StyleGraph(g_ns, config.color);
    mg_ns->Add(g_ns, "LP");
    leg_ns->AddEntry(g_ns, config.label.c_str(), "lp");

    TGraph* g_area = new TGraph((int)areas.size(), areas.data(), pces.data());
    g_area->SetName(TString::Format("g_pce_vs_area_%s", config.directory.c_str()));
    StyleGraph(g_area, config.color);
    mg_area->Add(g_area, "LP");
    leg_area->AddEntry(g_area, config.label.c_str(), "lp");

    // Resolution on the deposited energy vs number of sensors
    {
      TMultiGraph* mg_res = new TMultiGraph(
          TString::Format("mg_res_%s", config.directory.c_str()),
          TString::Format("Resolution on Deposited Energy (%s);Number of sensors;Resolution on deposited energy [eV]",
                          config.label.c_str()));
      TLegend* leg_res = new TLegend(0.76, 0.62, 0.88, 0.88);
      leg_res->SetBorderSize(1);
      leg_res->SetFillStyle(0);
      leg_res->SetTextSize(0.022);

      for (size_t iR = 0; iR < resAbsorbed_eV.size(); ++iR) {
        std::vector<double> yRes(sensors.size());
        for (size_t iN = 0; iN < sensors.size(); ++iN) {
          const double pceFraction = pces[iN] / 100.;
          yRes[iN] = (pceFraction > 0.) ? resAbsorbed_eV[iR] * std::sqrt(sensors[iN]) / pceFraction : 0.;
        }
        TGraph* g = new TGraph((int)sensors.size(), sensors.data(), yRes.data());
        StyleGraph(g, resColors[iR < 10 ? iR : 9]);
        mg_res->Add(g, "LP");
        leg_res->AddEntry(g, TString::Format("%.0f meV", resAbsorbed_eV[iR] * 1000.), "lp");

        // Highlight the lowest (best) resolution point of the line
        size_t minIdx = 0;
        for (size_t iN = 1; iN < yRes.size(); ++iN) {
          if (yRes[iN] > 0. && (yRes[minIdx] <= 0. || yRes[iN] < yRes[minIdx])) minIdx = iN;
        }
        TGraph* gMin = new TGraph(1, &sensors[minIdx], &yRes[minIdx]);
        gMin->SetMarkerStyle(29);
        gMin->SetMarkerSize(2.2);
        gMin->SetMarkerColor(resColors[iR < 10 ? iR : 9]);
        mg_res->Add(gMin, "P");
      }

      TCanvas* c_res = new TCanvas(TString::Format("c_res_%s", config.directory.c_str()),
                                   "Resolution on deposited energy", 900, 700);
      c_res->SetGrid();
      c_res->SetLogx();
      c_res->SetLogy();
      mg_res->Draw("A");
      leg_res->Draw();
      SaveJpg(c_res, outDir, "ResDeposited_" + config.directory);
      delete c_res;
    }
  }

  if (nDrawn == 0) {
    std::cerr << "NumSensors_PCEStudy: no valid files found in " << baseRunDir << std::endl;
    return;
  }

  TCanvas* c_ns = new TCanvas("c_pce_vs_numSensors", "PCE vs number of sensors", 900, 700);
  c_ns->SetGrid();
  mg_ns->Draw("A");
  leg_ns->Draw();
  SaveJpg(c_ns, outDir, "PCE_vs_NumSensors");
  delete c_ns;

  TCanvas* c_area = new TCanvas("c_pce_vs_area", "PCE vs chip area", 900, 700);
  c_area->SetGrid();
  mg_area->Draw("A");
  leg_area->Draw();
  SaveJpg(c_area, outDir, "PCE_vs_ChipArea");
  delete c_area;
}


//---------------------------------------------------------------------------------------
// PCE vs number of KIDs for the three KID devices of run_pce_OW11.sh and
// run_pce_KID.sh. Number of KIDs = the Al KID + the other KIDs in the STL files:
//   OW11:  11 (the default; the STL file OW200127_3.STL has 12 separate pieces
//          besides the Al sensor, so check this number)
//   80KID: 1 + 79 = 80,  140KID: 1 + 139 = 140
// (counted as the number of disconnected pieces of the STL files). Saves
// PCE_vs_NumKIDs.jpg and PCE_vs_NumKIDs_table.txt.
//---------------------------------------------------------------------------------------
void KID_PCEStudy(std::string dataRoot = "", std::string outDir = "PCE_plots",
                  int nKIDs_OW11 = 11, int nKIDs_80KID = 80, int nKIDs_140KID = 140)
{
  using namespace PCEAnalysis;
  const std::string baseRunDir = ResolveDataRoot(dataRoot) + "/261129_run_pce";

  struct Device {
    std::string name;
    std::string dir;
    int nKIDs;
    Color_t color;
  };
  const std::vector<Device> devices = {
    {"OW11", "PCE_OW11", nKIDs_OW11, kBlue + 1},
    {"80KID", "PCE_KID", nKIDs_80KID, kRed + 1},
    {"140KID", "PCE_KID", nKIDs_140KID, kGreen + 2},
  };

  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir.c_str(), true);

  std::vector<double> x, y, yRecomb, yOther;
  std::vector<std::string> names;
  std::ofstream tableOut(outDir + "/PCE_vs_NumKIDs_table.txt");
  tableOut << "Device\tNumKIDs\tnEvents\tPCE[%]\tPCE_recombination[%]\tPCE_no_recombination[%]\n";

  for (const Device& d : devices) {
    const std::string dir = baseRunDir + "/" + d.dir;
    const PCEResult r = ComputePCE(dir + "/Primary_" + d.name + ".txt",
                                   dir + "/QPHits_" + d.name + ".txt");
    if (!r.ok) {
      std::cerr << "KID_PCEStudy: no data for " << d.name << " in " << dir << std::endl;
      continue;
    }
    x.push_back(d.nKIDs);
    y.push_back(100. * r.pce);
    yRecomb.push_back(100. * r.pceRecomb);
    yOther.push_back(100. * r.pceOther);
    names.push_back(d.name);
    std::cout << d.name << "  nKIDs=" << d.nKIDs << "  events=" << r.nEvents
              << "  PCE=" << 100. * r.pce << " %" << std::endl;
    tableOut << d.name << "\t" << d.nKIDs << "\t" << r.nEvents << "\t"
             << 100. * r.pce << "\t" << 100. * r.pceRecomb << "\t"
             << 100. * r.pceOther << "\n";
  }
  if (x.empty()) return;
  SaveSplitPlot(outDir, "PCE_RecombSplit_NumKIDs",
                "PCE from recombination phonons vs the rest;Number of KIDs;PCE [%]",
                x, y, yRecomb, yOther);

  TGraph* g = new TGraph((int)x.size(), x.data(), y.data());
  g->SetName("g_pce_vs_numKIDs");
  g->SetTitle("Phonon Collection Efficiency vs Number of KIDs;Number of KIDs;PCE [%]");
  StyleGraph(g, kBlack);
  g->SetMarkerSize(1.4);

  const double xMax = *std::max_element(x.begin(), x.end());
  double yMax = 0.;
  for (size_t i = 0; i < y.size(); ++i) yMax = std::max(yMax, y[i]);

  TCanvas* c = new TCanvas("c_pce_vs_numKIDs", "PCE vs number of KIDs", 900, 700);
  c->SetGrid();
  g->Draw("AP");
  g->GetXaxis()->SetLimits(0., 1.15 * xMax);
  g->SetMinimum(0.);
  g->SetMaximum(1.3 * yMax);

  // Label every point with its device name
  TLatex label;
  label.SetTextSize(0.035);
  label.SetTextAlign(21);
  for (size_t i = 0; i < x.size(); ++i) {
    label.DrawLatex(x[i], y[i] + 0.03 * 1.3 * yMax, names[i].c_str());
  }
  SaveJpg(c, outDir, "PCE_vs_NumKIDs");
  delete c;
}


//---------------------------------------------------------------------------------------
// Entry point of  root -l -b -q PCE_Analysis_TFR.C : runs the studies.
// which = "all", "mems", "numsensors" or "kids".
void PCE_Analysis_TFR(std::string dataRoot = "", std::string outDir = "PCE_plots",
                      std::string which = "all")
{
  if (which == "all" || which == "mems") Mems_PCEStudy(dataRoot, outDir);
  if (which == "all" || which == "numsensors") NumSensors_PCEStudy(dataRoot, outDir);
  if (which == "all" || which == "kids") KID_PCEStudy(dataRoot, outDir);
}
