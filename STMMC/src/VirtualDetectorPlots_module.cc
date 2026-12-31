// Histograms the StepPointMCs in one virtual detector directly from art files, with no
// intermediate tree. Raw step quantities only, no VDResampler transform.
//
// For each requested pdgId, in its own directory pdg<id> (a minus sign written as 'm'):
//   h_x, h_y [mm], h_t [ns], h_log10t, h_px, h_py, h_pz, h_pTot [MeV/c], h_Ek [MeV],
//   h2_y_vs_x
// z is not plotted: each species' z extent, and how many steps fall outside the expected
// [ZMin, ZMax], is reported in the endJob summary instead.
// and, for photons only, a focused kinetic-energy histogram around each PhotonLines entry:
//   h_Ek_<line>keV over [line - PhotonLineHalfWidth, line + PhotonLineHalfWidth] keV
// Ek is the kinetic energy, as in VirtualDetectorTree; for photons it is the photon energy.
// Hit times span many orders of magnitude - prompt hits at ns, the 844 keV line from 27Mg
// decay (half-life ~9.5 min) at ~1e11 ns - so h_t shows the prompt window on a linear axis
// (later hits in its overflow) and h_log10t shows log10(t/ns) over the full span; t <= 0
// goes to h_log10t's underflow.
//
// Steps in other virtual detectors are skipped. Steps of other species are counted in the
// endJob summary but not plotted.
//
// With the optional Cylinder table, each downstream-going step (pz > 0) is also extended in a
// straight line, to see whether it enters a cylinder whose axis is along z. This is the study
// that rMax in VDResamplerTrainingPlan.fcl is chosen from. Two distances are used:
//   r : of the step itself, on the virtual detector, from (VDResampler::kX0, kY0). This is
//       the r that rMax cuts on. It is not extrapolated.
//   d : the smallest distance of the extended line from the cylinder axis, anywhere in the
//       cylinder's z range. The step enters the cylinder if d <= R.
// Per species, added to the directories above:
//   h_r          r of every downstream-going step
//   h_r_cyl      r of the entering ones; h_r_cyl / h_r is the fraction entering at each r
//   h2_d_vs_r    d against r, every downstream-going step. Counting only d <= R2 gives the
//                result for a cylinder of another radius R2 (same axis and z range).
//   h2_y_vs_x_cyl, h_Ek_cyl, h_log10t_cyl   entering steps only
// and, for photons only, the same for the signal photons of each Cylinder.SignalLines entry,
// those with |Ek - line| <= Cylinder.SignalHalfWidth. SignalLines lists only the lines the
// dataset was generated with, and is empty for one without a signal line:
//   h_r_<line>keV, h_r_cyl_<line>keV, h2_d_vs_r_<line>keV, h2_y_vs_x_cyl_<line>keV
// The histograms without a line in their name hold all photons, signal included.
// The endJob summary lists the rMax that keeps 90 to 99.9 % of the entering steps, for each
// species and for each line's signal photons. It covers one job: for hadded output, repeat it
// from the merged h_r* and h_r_cyl*.
// The straight line ignores scattering in air, walls and floor, so a particle that scatters
// into the cylinder is not counted as entering.
//
// Original author: Yongyi Wu

// stdlib includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

// art includes
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"

// exception handling
#include "cetlib_except/exception.h"

// fhicl includes
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/Sequence.h"

// message handling
#include "messagefacility/MessageLogger/MessageLogger.h"

// Offline includes
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/STMMC/inc/VDResamplerTransforms.hh" // kX0, kY0

// ROOT includes
#include "TH1D.h"
#include "TH2D.h"

namespace mu2e {
  class VirtualDetectorPlots : public art::EDAnalyzer {
    public:
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      struct CylinderConfig {
        fhicl::Atom<double> X{Name("X"), Comment("x of the cylinder axis (mm)")};
        fhicl::Atom<double> Y{Name("Y"), Comment("y of the cylinder axis (mm)")};
        fhicl::Atom<double> R{Name("R"), Comment("Cylinder radius (mm)")};
        fhicl::Atom<double> ZMin{Name("ZMin"), Comment("Upstream end of the cylinder (mm)")};
        fhicl::Atom<double> ZMax{Name("ZMax"), Comment("Downstream end of the cylinder (mm)")};
        fhicl::Sequence<double> SignalLines{Name("SignalLines"), Comment("Signal photon line energies of this dataset (keV), each also studied separately; empty if it has none")};
        fhicl::Atom<double> SignalHalfWidth{Name("SignalHalfWidth"), Comment("Photons within this of a SignalLines entry (keV) are that line's signal")};
      };
      struct Config {
        fhicl::Atom<art::InputTag> StepPointMCsTag{Name("StepPointMCsTag"), Comment("Tag identifying the StepPointMCs")};
        fhicl::Atom<art::InputTag> SimParticlemvTag{Name("SimParticlemvTag"), Comment("Tag identifying the SimParticlemv")};
        fhicl::Atom<unsigned long> VirtualDetectorId{Name("VirtualDetectorId"), Comment("Only steps in this virtual detector are plotted")};
        fhicl::Sequence<int> pdgIds{Name("pdgIds"), Comment("Species to plot, each in its own directory")};
        fhicl::Atom<double> XMin{Name("XMin"), Comment("x axis lower edge (mm)")};
        fhicl::Atom<double> XMax{Name("XMax"), Comment("x axis upper edge (mm), raised to a whole number of bins")};
        fhicl::Atom<double> YMin{Name("YMin"), Comment("y axis lower edge (mm)")};
        fhicl::Atom<double> YMax{Name("YMax"), Comment("y axis upper edge (mm), raised to a whole number of bins")};
        fhicl::Atom<double> XYBinWidth{Name("XYBinWidth"), Comment("x and y bin width (mm), for h_x, h_y and h2_y_vs_x")};
        fhicl::Atom<double> ZMin{Name("ZMin"), Comment("Expected lower bound of step z (mm); steps outside [ZMin, ZMax] are counted in the summary")};
        fhicl::Atom<double> ZMax{Name("ZMax"), Comment("Expected upper bound of step z (mm)")};
        fhicl::Sequence<double> PhotonLines{Name("PhotonLines"), Comment("Photon line energies (keV) to give a focused h_Ek_<line>keV")};
        fhicl::Atom<double> PhotonLineHalfWidth{Name("PhotonLineHalfWidth"), Comment("Half width of each focused window (keV)")};
        fhicl::Atom<double> PhotonLineBinWidth{Name("PhotonLineBinWidth"), Comment("Bin width of the focused windows (keV)")};
        fhicl::OptionalTable<CylinderConfig> Cylinder{Name("Cylinder"), Comment("If present, also plot which downstream-going steps enter this cylinder when extended in a straight line")};
      };
      using Parameters = art::EDAnalyzer::Table<Config>;
      explicit VirtualDetectorPlots(const Parameters& conf);
      void analyze(const art::Event& event) override;
      void endJob() override;
    private:
      // The cylinder study of one group of steps: a whole species, or one line's signal photons.
      struct CylinderHists {
        TH1D *r = nullptr, *rCyl = nullptr;
        TH2D *dr = nullptr, *yxCyl = nullptr;
        long nDownstream = 0;     // pz > 0
        long nEnter = 0;          // pz > 0 and entering the cylinder
      };
      struct Hists {
        TH1D *x = nullptr, *y = nullptr, *t = nullptr, *log10t = nullptr;
        TH1D *px = nullptr, *py = nullptr, *pz = nullptr, *pTot = nullptr, *Ek = nullptr;
        TH2D *yx = nullptr;
        std::vector<TH1D*> lines; // photons only, one per PhotonLines entry
        long n = 0;
        long nOutsideZ = 0;       // steps with z outside [ZMin, ZMax]
        double zLo = 0., zHi = 0.; // the most extreme z seen
        // The rest is used only with a Cylinder.
        CylinderHists cylAll;
        std::vector<CylinderHists> cylSignal; // photons only, one per SignalLines entry
        TH1D *EkCyl = nullptr, *log10tCyl = nullptr;
        long nUpstream = 0;       // pz <= 0
      };
      struct Cylinder {
        double x = 0., y = 0., r = 0., zMin = 0., zMax = 0.;
        std::vector<double> signalLines; // keV
        double signalHalfWidth = 0.;     // keV
      };
      // Smallest distance of the straight line through pos along mom from the cylinder axis,
      // within the cylinder's z range and not upstream of pos. Needs mom.z() > 0. Infinite if
      // pos is already past the cylinder.
      double closestDistance(const CLHEP::Hep3Vector& pos, const CLHEP::Hep3Vector& mom) const;
      // Adds one downstream-going step at pos, with r and d as defined in the header.
      void fillCylinder(CylinderHists& c, const CLHEP::Hep3Vector& pos, double r, double d) const;
      // Counts of c, and the rMax that keeps 90 to 99.9 % of its entering steps. all is the
      // whole species: for a line's signal photons, the share of all entering photons that each
      // rMax keeps is given too.
      void reportCylinder(mf::LogInfo& log, const std::string& what, const CylinderHists& c,
                          const CylinderHists& all) const;
      art::ProductToken<StepPointMCCollection> StepPointMCsToken;
      art::ProductToken<SimParticleCollection> SimParticlemvToken;
      unsigned long virtualDetectorId = 0;
      double zMin = 0., zMax = 0.;
      bool useCylinder = false;
      Cylinder cylinder;
      std::vector<double> photonLines;
      GlobalConstantsHandle<ParticleDataList> pdt;
      std::map<int, Hists> hists;        // pdgId -> its histograms
      std::map<int, long> otherPdgIds;   // pdgId -> count, species not plotted
      long nOtherVD = 0;
  };

  namespace {
    // Number of bins of width w covering [lo, hi], rounding up.
    int nBins(double lo, double hi, double w, const std::string& what) {
      if (!(w > 0.0) || !(hi > lo))
        throw cet::exception("VirtualDetectorPlots") << what << ": need max > min and a positive bin width, got ["
                                                     << lo << ", " << hi << "] with width " << w << ".";
      return static_cast<int>(std::ceil((hi - lo) / w - 1e-9));
    }
    // -10 -> "m10", 1808.65 -> "1808p65"
    std::string token(double v) {
      std::ostringstream os;
      os << v;
      std::string s = os.str();
      for (char& c : s) {
        if (c == '-') c = 'm';
        else if (c == '.') c = 'p';
      }
      return s;
    }
  }

  VirtualDetectorPlots::VirtualDetectorPlots(const Parameters& conf) :
    art::EDAnalyzer(conf),
    StepPointMCsToken(consumes<StepPointMCCollection>(conf().StepPointMCsTag())),
    SimParticlemvToken(consumes<SimParticleCollection>(conf().SimParticlemvTag())),
    virtualDetectorId(conf().VirtualDetectorId()),
    zMin(conf().ZMin()),
    zMax(conf().ZMax()),
    photonLines(conf().PhotonLines()) {
      if (!(zMax > zMin))
        throw cet::exception("VirtualDetectorPlots") << "ZMax must be above ZMin, got [" << zMin << ", " << zMax << "].";
      const double xyW = conf().XYBinWidth();
      const int nx = nBins(conf().XMin(), conf().XMax(), xyW, "x axis");
      const int ny = nBins(conf().YMin(), conf().YMax(), xyW, "y axis");
      const double xLo = conf().XMin(), xHi = xLo + nx * xyW;
      const double yLo = conf().YMin(), yHi = yLo + ny * xyW;
      const double lineHW = conf().PhotonLineHalfWidth(), lineW = conf().PhotonLineBinWidth();
      if (!(lineHW > 0.0))
        throw cet::exception("VirtualDetectorPlots") << "PhotonLineHalfWidth must be positive, got " << lineHW << " keV.";

      // The r axis reaches the farthest corner of the x-y range from (kX0, kY0).
      int nr = 0;
      double rHi = 0.;
      if (auto const cyl = conf().Cylinder()) {
        useCylinder = true;
        cylinder = Cylinder{cyl->X(), cyl->Y(), cyl->R(), cyl->ZMin(), cyl->ZMax(),
                            cyl->SignalLines(), cyl->SignalHalfWidth()};
        if (!(cylinder.r > 0.) || !(cylinder.zMax > cylinder.zMin))
          throw cet::exception("VirtualDetectorPlots") << "Cylinder needs R > 0 and ZMax > ZMin, got R " << cylinder.r
                                                       << " and z [" << cylinder.zMin << ", " << cylinder.zMax << "].";
        if (!(cylinder.signalHalfWidth > 0.))
          throw cet::exception("VirtualDetectorPlots") << "Cylinder.SignalHalfWidth must be positive, got "
                                                       << cylinder.signalHalfWidth << " keV.";
        const double dxFar = std::max(std::abs(xLo - VDResampler::kX0), std::abs(xHi - VDResampler::kX0));
        const double dyFar = std::max(std::abs(yLo - VDResampler::kY0), std::abs(yHi - VDResampler::kY0));
        nr = nBins(0., std::hypot(dxFar, dyFar), xyW, "r axis");
        rHi = nr * xyW;
      }

      art::ServiceHandle<art::TFileService> tfs;
      for (int pdg : conf().pdgIds()) {
        if (hists.count(pdg))
          throw cet::exception("VirtualDetectorPlots") << "pdgId " << pdg << " is listed twice in pdgIds.";
        // Neutrons reach much higher momenta than photons and electrons.
        const bool neutron = (pdg == 2112); // PDGCode::n0
        const double pMax = neutron ? 500. : 8.;     // MeV/c
        const double ekMax = neutron ? 100. : 16.;   // MeV
        const int ekBins = neutron ? 10000 : 16000;  // 10 keV and 1 keV
        const double tMax = neutron ? 20000. : 5000.; // ns
        const int tBins = static_cast<int>(tMax / 10.); // 10 ns
        // 1 ps to ~28 h, 100 bins/decade. The 27Mg lines have a mean life of 8.2e11 ns.
        const int log10tBins = 1700;
        const double log10tLo = -3., log10tHi = 14.;

        art::TFileDirectory dir = tfs->mkdir("pdg" + token(pdg));
        Hists& h = hists[pdg];
        h.x      = dir.make<TH1D>("h_x",      ";x [mm];steps", nx, xLo, xHi);
        h.y      = dir.make<TH1D>("h_y",      ";y [mm];steps", ny, yLo, yHi);
        // Every axis is fixed: automatic (xmin == xmax) axes came out empty with the ROOT
        // version in use.
        h.t      = dir.make<TH1D>("h_t",      ";t [ns];steps", tBins, 0., tMax);
        h.log10t = dir.make<TH1D>("h_log10t", ";log_{10}(t/ns);steps", log10tBins, log10tLo, log10tHi);
        h.px     = dir.make<TH1D>("h_px",     ";px [MeV/c];steps", 2000, -pMax, pMax);
        h.py     = dir.make<TH1D>("h_py",     ";py [MeV/c];steps", 2000, -pMax, pMax);
        h.pz     = dir.make<TH1D>("h_pz",     ";pz [MeV/c];steps", 2000, -pMax, pMax);
        h.pTot   = dir.make<TH1D>("h_pTot",   ";|p| [MeV/c];steps", 2000, 0., pMax);
        h.Ek     = dir.make<TH1D>("h_Ek",     ";E_{k} [MeV];steps", ekBins, 0., ekMax);
        h.yx     = dir.make<TH2D>("h2_y_vs_x", ";x [mm];y [mm]", nx, xLo, xHi, ny, yLo, yHi);
        if (useCylinder) {
          // suffix: empty for the whole species, "_<line>keV" for a line's signal photons.
          auto makeCylinderHists = [&](const std::string& suffix) {
            CylinderHists c;
            c.r     = dir.make<TH1D>(("h_r" + suffix).c_str(),           ";r [mm];downstream-going steps", nr, 0., rHi);
            c.rCyl  = dir.make<TH1D>(("h_r_cyl" + suffix).c_str(),       ";r [mm];entering steps", nr, 0., rHi);
            c.dr    = dir.make<TH2D>(("h2_d_vs_r" + suffix).c_str(),     ";r [mm];d [mm]", nr, 0., rHi, nr, 0., rHi);
            c.yxCyl = dir.make<TH2D>(("h2_y_vs_x_cyl" + suffix).c_str(), ";x [mm];y [mm]", nx, xLo, xHi, ny, yLo, yHi);
            return c;
          };
          h.cylAll    = makeCylinderHists("");
          h.EkCyl     = dir.make<TH1D>("h_Ek_cyl",      ";E_{k} [MeV];entering steps", ekBins, 0., ekMax);
          h.log10tCyl = dir.make<TH1D>("h_log10t_cyl",  ";log_{10}(t/ns);entering steps", log10tBins, log10tLo, log10tHi);
          if (pdg == 22) { // PDGCode::gamma
            for (double line : cylinder.signalLines)
              h.cylSignal.push_back(makeCylinderHists("_" + token(line) + "keV"));
          }
        }
        if (pdg == 22) { // PDGCode::gamma
          for (double line : photonLines) {
            const double lo = line - lineHW;
            const int n = nBins(lo, line + lineHW, lineW, "photon line window");
            const std::string name = "h_Ek_" + token(line) + "keV";
            h.lines.push_back(dir.make<TH1D>(name.c_str(), ";E_{#gamma} [keV];steps", n, lo, lo + n * lineW));
          }
        }
      }
    };

  double VirtualDetectorPlots::closestDistance(const CLHEP::Hep3Vector& pos, const CLHEP::Hep3Vector& mom) const {
    // s is the z traveled from pos; [sLo, sHi] is the part of the line inside the z range.
    const double sLo = std::max(cylinder.zMin - pos.z(), 0.);
    const double sHi = cylinder.zMax - pos.z();
    if (sHi < sLo)
      return std::numeric_limits<double>::infinity();
    const double ux = mom.x() / mom.z(), uy = mom.y() / mom.z();
    const double dx = pos.x() - cylinder.x, dy = pos.y() - cylinder.y;
    const double u2 = ux*ux + uy*uy;
    const double s = (u2 > 0.) ? std::clamp(-(dx*ux + dy*uy) / u2, sLo, sHi) : sLo;
    return std::hypot(dx + s*ux, dy + s*uy);
  };

  void VirtualDetectorPlots::fillCylinder(CylinderHists& c, const CLHEP::Hep3Vector& pos, double r, double d) const {
    ++c.nDownstream;
    c.r->Fill(r);
    c.dr->Fill(r, d);
    if (d <= cylinder.r) {
      ++c.nEnter;
      c.rCyl->Fill(r);
      c.yxCyl->Fill(pos.x(), pos.y());
    }
  };

  void VirtualDetectorPlots::reportCylinder(mf::LogInfo& log, const std::string& what, const CylinderHists& c,
                                            const CylinderHists& all) const {
    log << "  " << what << ", downstream-going: " << c.nDownstream
        << ", of which entering the cylinder: " << c.nEnter << "\n";
    if (c.nEnter == 0)
      return;
    for (double keep : {0.90, 0.95, 0.99, 0.999}) {
      // Upper edge of the first r bin at which this fraction of the entering steps is reached.
      double nEnterBelow = 0.;
      int bin = 0;
      while (bin < c.rCyl->GetNbinsX() && nEnterBelow < keep * c.nEnter) {
        ++bin;
        nEnterBelow += c.rCyl->GetBinContent(bin);
      }
      log << "    " << 100. * keep << " % of the entering steps: ";
      if (nEnterBelow < keep * c.nEnter) {
        log << "not reached within the r axis\n";
        continue;
      }
      log << "rMax " << c.rCyl->GetXaxis()->GetBinUpEdge(bin) << " mm, which keeps ";
      if (&c != &all)
        log << 100. * all.rCyl->Integral(1, bin) / all.nEnter << " % of all entering and ";
      log << 100. * all.r->Integral(1, bin) / all.nDownstream << " % of all downstream-going steps\n";
    }
  };

  void VirtualDetectorPlots::analyze(const art::Event& event) {
    auto const& StepPointMCs = event.getProduct(StepPointMCsToken);
    if (StepPointMCs.empty())
      return;
    auto const& SimParticles = event.getProduct(SimParticlemvToken);

    for (const StepPointMC& step : StepPointMCs) {
      if (step.virtualDetectorId() != virtualDetectorId) {
        ++nOtherVD;
        continue;
      }
      const SimParticle& particle = SimParticles.at(step.trackId());
      const int pdgId = particle.pdgId();
      auto it = hists.find(pdgId);
      if (it == hists.end()) {
        ++otherPdgIds[pdgId];
        continue;
      }
      Hists& h = it->second;
      const CLHEP::Hep3Vector& pos = step.position();
      const CLHEP::Hep3Vector& mom = step.momentum();
      const double mass = pdt->particle(pdgId).mass();
      const double ek = std::sqrt(mom.mag2() + mass*mass) - mass; // MeV
      const double t = step.time();
      h.x->Fill(pos.x());
      h.y->Fill(pos.y());
      // 1e-6 mm of slack: steps sit on the VD faces, which the geometry computes as sums of
      // doubles, so a step on a face can differ from ZMin/ZMax by rounding.
      if (pos.z() < zMin - 1e-6 || pos.z() > zMax + 1e-6)
        ++h.nOutsideZ;
      if (h.n == 0 || pos.z() < h.zLo) h.zLo = pos.z();
      if (h.n == 0 || pos.z() > h.zHi) h.zHi = pos.z();
      h.t->Fill(t);
      const double log10t = (t > 0.) ? std::log10(t) : h.log10t->GetXaxis()->GetXmin() - 1.;
      h.log10t->Fill(log10t);
      h.px->Fill(mom.x());
      h.py->Fill(mom.y());
      h.pz->Fill(mom.z());
      h.pTot->Fill(mom.mag());
      h.Ek->Fill(ek);
      h.yx->Fill(pos.x(), pos.y());
      for (TH1D* l : h.lines)
        l->Fill(1000. * ek); // keV
      if (useCylinder) {
        if (mom.z() > 0.) {
          const double r = std::hypot(pos.x() - VDResampler::kX0, pos.y() - VDResampler::kY0);
          const double d = closestDistance(pos, mom);
          fillCylinder(h.cylAll, pos, r, d);
          if (d <= cylinder.r) {
            h.EkCyl->Fill(ek);
            h.log10tCyl->Fill(log10t);
          }
          for (size_t i = 0; i < h.cylSignal.size(); ++i) {
            if (std::abs(1000. * ek - cylinder.signalLines[i]) <= cylinder.signalHalfWidth) // keV
              fillCylinder(h.cylSignal[i], pos, r, d);
          }
        }
        else {
          ++h.nUpstream;
        }
      }
      ++h.n;
    }
  };

  void VirtualDetectorPlots::endJob() {
    mf::LogInfo log("VirtualDetectorPlots");
    log << "========= VD" << virtualDetectorId << " summary =========\n";
    for (const auto& [pdg, h] : hists) {
      log << "PDGID " << pdg << ": " << h.n << " steps\n";
      if (h.n > 0)
        log << "  z from " << h.zLo << " to " << h.zHi << " mm; " << h.nOutsideZ
            << " outside the expected [" << zMin << ", " << zMax << "]\n";
      for (size_t i = 0; i < h.lines.size(); ++i) {
        const TH1D* l = h.lines[i];
        log << "  " << photonLines[i] << " keV window: "
            << static_cast<long>(l->Integral(1, l->GetNbinsX())) << " steps\n";
      }
      if (!useCylinder)
        continue;
      log << "  upstream-going: " << h.nUpstream << "\n";
      reportCylinder(log, "all steps", h.cylAll, h.cylAll);
      for (size_t i = 0; i < h.cylSignal.size(); ++i) {
        std::ostringstream what;
        what << cylinder.signalLines[i] << " +- " << cylinder.signalHalfWidth << " keV signal";
        reportCylinder(log, what.str(), h.cylSignal[i], h.cylAll);
      }
    }
    for (const auto& [pdg, n] : otherPdgIds)
      log << "PDGID " << pdg << ": " << n << " steps, not plotted\n";
    log << "Steps in other virtual detectors, skipped: " << nOtherVD << "\n";
    log << "=====================================\n";
  };
}; // end namespace mu2e

DEFINE_ART_MODULE(mu2e::VirtualDetectorPlots)
