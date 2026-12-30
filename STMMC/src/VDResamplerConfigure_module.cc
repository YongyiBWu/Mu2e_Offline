// VDResamplerConfigure_module.cc
// Makes one pass of the data set and determines which particles need training for the resampler,
// then generates ONE self-contained training fcl per (source, particle). "dataSourceTag" tags the
// data source and, together with the plan's versionTag, runNumber and the VD id, is embedded in
// every generated file name so several campaigns/sources/detectors coexist in one directory:
//   train fcl : <TrainModule>_<ver>_VD<id>_<src>_pdg<pdgTok>.fcl
//   model     : nts.mu2e.STMVDResamplerModel_VD<id>_pdg<pdgTok>_<role>.<ver>.<run6>_<src8>.dat
//               (see VDResamplerNameHelper)
// A breakdown of the per-particle hit counts is written to
//   etc.mu2e.STMVDResamplerConfigure_VD<id>_hitSummary.<ver>.<run6>_<src8>.txt
// which the generator (VDResamplerGenerateMix) parses to recover ver/id/src/run and rebuild the
// model names via the SAME shared helper. Per-particle training config (rMax, momentum basis,
// curriculum, ...) is resolved from the training plan; common_training_config supplies the VD id and
// z, versionTag, runNumber, trainingThreshold, and the training-source selection
// (trainingFromROOTFile).
//
// With doROOTDump the hits are also written to a ROOT tree. The dump does not depend on the plan's
// per-particle rMax: it keeps every hit except those removed by dumpFilters. So after a plan
// change (rMax included), VDResamplerReconfigure redoes the summary and the fcls from the dump
// and this pass over the dataset does not have to be repeated.
//
// Breaking changes, Dec. 2026: the common VDr is replaced by an rMax in every entry of the plan, and
// trainingThreshold is read from the plan's common_training_config instead of this module's fcl.
// Yongyi Wu, Mar. 2026

// stdlib includes
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

// art includes
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"

// exception handling
#include "cetlib_except/exception.h"

// fhicl includes
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

// message handling
#include "messagefacility/MessageLogger/MessageLogger.h"

// Offline includes
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/GeneralUtilities/inc/ParameterSetFromFile.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/STMMC/inc/VDResamplerNameHelper.hh"     // rootDumpFileName
#include "Offline/STMMC/inc/VDResamplerConfigureCommon.hh" // plan resolution, hit counting, summary + fcl writing (shared)

#include "fhiclcpp/ParameterSet.h"

// ROOT includes
#include "art_root_io/TFileService.h"
#include "TTree.h"

typedef unsigned long VolumeId_type;

namespace mu2e {
  // Plan resolution, hit counting, and the writing of the summary and the fcls live in
  // VDResamplerConfigureCommon.hh, shared with VDResamplerReconfigure.
  using VDResampler::EmitContext;

  namespace {
    // A hit that a filter matches is left out of the ROOT dump. The filters affect only the dump,
    // not the summary: the summary always uses the downstream-going hits inside rMax.
    // To add a filter, add its name and condition here.
    using DumpFilterCondition = std::function<bool(const StepPointMC&)>;
    const std::map<std::string, DumpFilterCondition>& knownDumpFilters() {
      static const std::map<std::string, DumpFilterCondition> filters = {
        {"upstreamGoing", [](const StepPointMC& step) { return step.momentum().z() <= 0; }}
      };
      return filters;
    }
  }

  class VDResamplerConfigure : public art::EDAnalyzer {
    public:
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      struct Config {
        fhicl::Atom<art::InputTag> StepPointMCsTag{Name("StepPointMCsTag"), Comment("Tag identifying the StepPointMCs")};
        fhicl::Atom<art::InputTag> SimParticlemvTag{Name("SimParticlemvTag"), Comment("Tag identifying the SimParticlemv")};
        // VirtualDetectorID, VDz0 and trainingThreshold are NOT module parameters: they come from
        // the training plan's common_training_config, the single source of truth used both to
        // filter hits here and to configure the generated training fcls.
        fhicl::Atom<std::string> VDResamplerDir{Name("VDResamplerDir"), Comment("Directory to store the generated summary (.txt) and model files. Defaults to empty, meaning no directory is prefixed and files land in the current working directory — on the grid, the job's local sandbox."), ""};
        fhicl::Atom<std::string> fclDir{Name("fclDir"), Comment("Directory to store the generated fhicl files"), ""};
        fhicl::Atom<std::string> dataSourceTag{Name("dataSourceTag"), Comment("A tag to distinguish different data sources, will be appended to the generated fcl and csv files (EleBeam, MuBeam, TargetStops1809, Neutrals, TargetStops844, or TargetStops347)")};
        fhicl::Atom<std::string> trainingPlanFile{Name("trainingPlanFile"), Comment("Required fhicl guideline file with per-(source,pdg) training configuration (e.g. stage1Method). See resolveStage1Method for the lookup order.")};
        fhicl::Atom<bool> doROOTDump{Name("doROOTDump"), Comment("Whether to dump the VD hit info into a ROOT file. The dump is the input of the training, of the pTotal resampler and of VDResamplerReconfigure."), true};
        fhicl::Sequence<std::string> dumpFilters{Name("dumpFilters"), Comment("Names of the filters that leave hits out of the ROOT dump. Known: upstreamGoing (pz <= 0). An empty list keeps every hit."), std::vector<std::string>{"upstreamGoing"}};
      };
      using Parameters = art::EDAnalyzer::Table<Config>;
      explicit VDResamplerConfigure(const Parameters& conf);
      void analyze(const art::Event& e);
      void endJob();
    private:
      struct DumpFilter {
        std::string name;
        DumpFilterCondition matches;
        std::map<int, long> nDropped; // pdgId -> hits left out of the dump by this filter
      };
      art::ProductToken<StepPointMCCollection> StepPointMCsToken;
      art::ProductToken<SimParticleCollection> SimParticlemvToken;
      std::string VDResamplerDir;
      std::string fclDir;
      std::string dataSourceTag;
      std::string trainingPlanFile;
      bool doROOTDump;
      std::vector<DumpFilter> dumpFilters; // a hit is dropped, and counted, by the first match
      long nDumped = 0;
      // Training plan, loaded once in the constructor so analyze() can filter on the plan's VD id.
      // common_training_config is the single source of truth for VirtualDetectorID / VDz0.
      fhicl::ParameterSet trainingPlan;
      fhicl::ParameterSet commonConfig;
      // Everything the shared fcl emitter needs, resolved once in the constructor.
      EmitContext emitCtx;
      // VD id is mirrored out of emitCtx because analyze() filters hits on it; the rest of the
      // geometry / versioning lives in emitCtx and is read from there by the shared emitter.
      VolumeId_type VirtualDetectorID = 0;
      // Downstream-going hits on the VD per species, in total and inside the plan's rMax.
      // Created once the plan is loaded.
      std::unique_ptr<VDResampler::HitCounter> hitCounter;
      GlobalConstantsHandle<ParticleDataList> pdt;
      int pdgId = 0;
      double x = 0.0, y = 0.0, z = 0.0, px = 0.0, py = 0.0, pz = 0.0, mass = 0.0, E = 0.0, time = 0.0;
      VolumeId_type virtualdetectorId = 0;
      // Rejected-HIT counters (not events): analyze() loops over StepPointMCs, so one art event
      // can contribute several. Split by reason — a hit on a different VD says nothing about the
      // flux on ours, while a backward-going hit on our VD does.
      int nRejectedHitsWrongVD = 0;   // virtualdetectorId != VirtualDetectorID
      int nRejectedHitsBackward = 0;  // right VD, but pz <= 0 (upstream-going)
      TTree* ttree = nullptr;
  };

  VDResamplerConfigure::VDResamplerConfigure(const Parameters& conf) :
    art::EDAnalyzer(conf),
    StepPointMCsToken(consumes<StepPointMCCollection>(conf().StepPointMCsTag())),
    SimParticlemvToken(consumes<SimParticleCollection>(conf().SimParticlemvTag())),
    VDResamplerDir(conf().VDResamplerDir()),
    fclDir(conf().fclDir()),
    dataSourceTag(conf().dataSourceTag()),
    trainingPlanFile(conf().trainingPlanFile()),
    doROOTDump(conf().doROOTDump()) {

    for (const std::string& name : conf().dumpFilters()) {
      const auto it = knownDumpFilters().find(name);
      if (it == knownDumpFilters().end()) {
        cet::exception e("VDResamplerConfigure");
        e << "Unknown dump filter \"" << name << "\" in dumpFilters. Known filters:";
        for (const auto& known : knownDumpFilters()) e << " " << known.first;
        throw e;
      }
      dumpFilters.push_back(DumpFilter{name, it->second, {}});
    }

    // Load the (required) training-plan guideline file once, up front. common_training_config is
    // the single source of truth for the VD geometry (id/z0), used both to filter hits in
    // analyze() and to configure the generated training fcls in endJob(). Both are required.
    if (trainingPlanFile.empty())
        throw cet::exception("VDResamplerConfigure")
            << "trainingPlanFile is required but empty.";
    trainingPlan = ParameterSetFromFile(trainingPlanFile).pSet();
    if (!trainingPlan.has_key("common_training_config"))
        throw cet::exception("VDResamplerConfigure")
            << "trainingPlanFile " << trainingPlanFile << " has no 'common_training_config' table.";
    commonConfig = trainingPlan.get<fhicl::ParameterSet>("common_training_config");
    // The VD geometry is required in common_training_config (single source of truth).
    VDResampler::requireCommonKeys(commonConfig, trainingPlanFile, "VDResamplerConfigure");
    // Everything the fcl emitter needs, resolved once. versionTag may be one shared string or a
    // one-per-source sequence; either way this job ends up with the single tag for ITS
    // dataSourceTag, so everything downstream (file names, the summary the generator parses back)
    // is unchanged.
    emitCtx = VDResampler::makeEmitContext(commonConfig, dataSourceTag, trainingPlanFile,
                                           VDResamplerDir, fclDir, "VDResamplerConfigure");
    // analyze() filters hits on the plan's VD id; everything else the emitter needs stays in emitCtx.
    VirtualDetectorID = static_cast<VolumeId_type>(emitCtx.virtualDetectorID);
    hitCounter = std::make_unique<VDResampler::HitCounter>(trainingPlan, dataSourceTag,
                                                           "VDResamplerConfigure");

    if (doROOTDump) {
        art::ServiceHandle<art::TFileService> tfs;
        ttree = tfs->make<TTree>( "ttree", "Virtual Detectors Hit Summary");
        ttree->Branch("time", &time, "time/D"); // ns
        ttree->Branch("virtualdetectorId", &virtualdetectorId, "virtualdetectorId/l");
        ttree->Branch("pdgId", &pdgId, "pdgId/I");
        ttree->Branch("x", &x, "x/D"); // mm
        ttree->Branch("y", &y, "y/D"); // mm
        ttree->Branch("z", &z, "z/D"); // mm
        ttree->Branch("px", &px, "px/D"); // MeV
        ttree->Branch("py", &py, "py/D"); // MeV
        ttree->Branch("pz", &pz, "pz/D"); // MeV
        ttree->Branch("E", &E, "E/D"); // MeV
    }
  };

  void VDResamplerConfigure::analyze(const art::Event& event) {
    // Get the data products from the event
    auto const& StepPointMCs = event.getProduct(StepPointMCsToken);
    if (StepPointMCs.empty())
      return;
    auto const& SimParticles = event.getProduct(SimParticlemvToken);
    if (SimParticles.empty())
      return;

    // Loop over all VD hits
    for (const StepPointMC& step : StepPointMCs) {
      // Get the associated particle
      const SimParticle& particle = SimParticles.at(step.trackId());
      pdgId = particle.pdgId();

      virtualdetectorId = step.virtualDetectorId();
      pz = step.momentum().z();

      // The first filter that matches drops the hit from the dump.
      bool dumpHit = doROOTDump;
      if (dumpHit) {
        for (DumpFilter& filter : dumpFilters) {
          if (filter.matches(step)) {
            ++filter.nDropped[pdgId];
            dumpHit = false;
            break;
          }
        }
      }

      if (dumpHit) {
          time = step.time();
          x = step.position().x();
          y = step.position().y();
          z = step.position().z();
          px = step.momentum().x();
          py = step.momentum().y();
          mass = pdt->particle(pdgId).mass();
          E = std::sqrt(step.momentum().mag2()+mass*mass)-mass; // Subtract the rest mass
          if (E < 0)
            throw cet::exception("LogicError", "Energy is negative");

          ttree->Fill();
          ++nDumped;
      }

      // Filter hits on the virtual detector ID and pz, counting the two rejection reasons
      // separately. The wrong-VD case is checked first, so a hit is attributed to exactly one
      // reason and the two counters sum to the total number of rejected hits.
      if (virtualdetectorId != VirtualDetectorID)
      {
        // mf::LogWarning("VDResamplerConfigure") << "Rejected hit (wrong VD)\n"
        //                                        << "PDG ID = " << pdgId << ", VDID = " << virtualdetectorId << ", z = " << step.position().z() << ", pz = " << pz;
        nRejectedHitsWrongVD += 1;
        continue;
      }
      if (pz <= 0)
      {
        // mf::LogWarning("VDResamplerConfigure") << "Rejected hit (backward-going)\n"
        //                                        << "PDG ID = " << pdgId << ", VDID = " << virtualdetectorId << ", z = " << step.position().z() << ", pz = " << pz;
        nRejectedHitsBackward += 1;
        continue;
      }

      // Count the hit for the summary, in total and if inside this species' rMax
      hitCounter->count(pdgId, step.position().x(), step.position().y());
    };
    return;
  };

  void VDResamplerConfigure::endJob() {
    {
      // Category has no spaces: it is a fcl routing key, so destinations.*.categories cannot
      // address one that does.
      mf::LogInfo log("VDResamplerConfigure");
      log << "========= Particle Summary =========\n";
      long nAcceptedHits = 0, nSelectedHits = 0;
      for (const auto& [pdg, s] : hitCounter->species()) {
        log << "PDGID " << pdg << ": " << s.nAll << ", of which " << s.nSelected
            << " inside rMax " << s.rMax << " mm\n";
        nAcceptedHits += s.nAll;
        nSelectedHits += s.nSelected;
      }
      log << "====================================\n";
      // Hit-level counts, matching the per-particle counts above (analyze() loops over
      // StepPointMCs, so one art event can contribute several). Accepted + rejected = every hit
      // examined.
      const int nRejectedHits = nRejectedHitsWrongVD + nRejectedHitsBackward;
      log << "Accepted hits (VD" << VirtualDetectorID << ", pz>0): " << nAcceptedHits
          << ", of which inside the species' rMax: " << nSelectedHits << "\n";
      log << "Rejected hits: " << nRejectedHits
          << " (wrong VD: " << nRejectedHitsWrongVD
          << ", backward-going on VD" << VirtualDetectorID << ": " << nRejectedHitsBackward << ")\n";
      if (doROOTDump) {
        log << "Hits written to the ROOT dump: " << nDumped << "\n";
        for (const DumpFilter& filter : dumpFilters) {
          log << "Hits dropped by dump filter " << filter.name << ":";
          if (filter.nDropped.empty()) log << " none";
          for (const auto& [pdg, n] : filter.nDropped) log << " " << n << " (PDGID " << pdg << ")";
          log << "\n";
        }
      }
    }

    // The ROOT dump this job writes is named by services.TFileService.fileName (set at launch,
    // outside this module). Log the recommended, version-consistent name so it matches the models.
    mf::LogInfo("VDResamplerConfigure")
        << "Recommended TFileService.fileName for this job's ROOT dump: "
        << VDResampler::rootDumpFileName(emitCtx.versionTag, static_cast<int>(VirtualDetectorID),
                                         dataSourceTag, emitCtx.runNumber)
        << " (VDResamplerReconfigure recovers the version, run and source from this name).";

    // The hit summary, and one training fcl per trained species. emitCtx.trainingFromROOT selects
    // the training path for EVERY generated job:
    //   true  -> VDResamplerTrainFromRoot module + EmptyEvent source, reading InputRootFile.
    //   false -> VDResamplerTrain module + the ART data source (StepPointMCs/SimParticles tags).
    VDResampler::writeSummaryAndTrainingFcls(trainingPlan, emitCtx, hitCounter->species(),
                                             "VDResamplerConfigure");
  };
}; // end namespace mu2e

DEFINE_ART_MODULE(mu2e::VDResamplerConfigure)
