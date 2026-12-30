// VDResamplerReconfigure_module.cc
// Redoes the VDResampler hit summaries and training fcls from the ROOT hit dumps written by
// VDResamplerConfigure, after the TRAINING PLAN has been edited (rMax, trainingThreshold, stage
// mode, curriculum, architecture, ...). VDResamplerConfigure must make a full pass over a dataset;
// the dump keeps what that pass found, so it does not have to be repeated. Takes a LIST of dumps,
// one per data source, so one job redoes a whole campaign.
//
// For each dump, the downstream-going hits on the plan's VD are counted per species, in total and
// inside the species' rMax, and
//   etc.mu2e.STMVDResamplerConfigure_VD<id>_hitSummary.<ver>.<run6>_<src8>.txt
// and the training fcls are written, REPLACING existing ones of the same name. For the same plan
// they are the same as those VDResamplerConfigure wrote with the dump. The fcl of a species that is
// no longer trained is not deleted.
//
// versionTag, VD id, dataSourceTag and runNumber are recovered from the dump's FILE NAME: they
// identify the dataset, which a plan change does not alter. The names of the summary and the models
// therefore do not change either, so models trained before the plan change can still be found by
// the generate side:
//   * If rMax changed, it stops: the model and the summary both record rMax, and must agree.
//   * If the stage mode changed, it stops: the model it looks for has another name.
//   * If the peak tags (SBDMpeakTag*) changed, the old model must NOT be used, and nothing stops
//     it: the generate side takes the tags from the plan, so the class labels would be wrong.
//   * If only training settings changed (architecture, curriculum, ...), it uses the old model.
//     The result is valid, because the network and the bases are read from the model file, but
//     nothing reports that the model was not trained with the current plan. Re-train to apply
//     such a change.
//
// Breaking change, Dec. 2026: hitSummaryFiles, which listed existing hit summaries (.txt) that were
// read and never rewritten, is replaced by hitDumpFiles, which lists the ROOT dumps. The summaries
// are now an output.
//
// No ART input: run it with an EmptyEvent source; all the work happens in endJob().
// Yongyi Wu, Aug. 2026

// stdlib includes
#include <string>
#include <vector>

// art includes
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"

// exception handling
#include "cetlib_except/exception.h"

// fhicl includes
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/ParameterSet.h"

// message handling
#include "messagefacility/MessageLogger/MessageLogger.h"

// Offline includes
#include "Offline/GeneralUtilities/inc/ParameterSetFromFile.hh"
#include "Offline/STMMC/inc/VDResamplerConfigureCommon.hh"
#include "Offline/STMMC/inc/VDResamplerNameHelper.hh"
#include "Offline/STMMC/inc/VDResamplerPtotResampler.hh" // forEachDownstreamHitRoot

namespace mu2e {

  class VDResamplerReconfigure : public art::EDAnalyzer {
    public:
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      struct Config {
        fhicl::Sequence<std::string> hitDumpFiles{Name("hitDumpFiles"),
          Comment("ROOT hit dumps written by VDResamplerConfigure (doROOTDump), one per data "
                  "source; all of them are processed in a single job. Each NAME supplies that "
                  "source's versionTag, VirtualDetectorID, dataSourceTag and runNumber, so every "
                  "entry must keep the "
                  "nts.<owner>.STMVDResamplerConfigure_VD<id>_hitDump.<ver>.<run6>_<src8>.root "
                  "convention. The tree is common_training_config.TreeName of the plan.")};
        fhicl::Atom<std::string> trainingPlanFile{Name("trainingPlanFile"),
          Comment("Required fhicl guideline file with per-(source,pdg) training configuration. The "
                  "point of this module is to redo the summaries and fcls after editing it.")};
        fhicl::Atom<std::string> VDResamplerDir{Name("VDResamplerDir"),
          Comment("Directory to write the summaries into, and the one the generated fcls point at "
                  "for model (.dat) files. Must match where the training jobs will write, since "
                  "these paths are baked into the fcls. Defaults to empty, meaning no prefix — the "
                  "job's working directory."), ""};
        fhicl::Atom<std::string> fclDir{Name("fclDir"),
          Comment("Directory to write the generated fhicl files into. Defaults to empty, which "
                  "falls back to VDResamplerDir (and, if that is empty too, to this job's working "
                  "directory). Set it when the models belong in a shared area but the fcls should "
                  "land locally."), ""};
      };
      using Parameters = art::EDAnalyzer::Table<Config>;
      explicit VDResamplerReconfigure(const Parameters& conf);
      void analyze(const art::Event&) override {}   // no ART input; everything happens in endJob()
      void endJob() override;
    private:
      // What the name of a dump says about it.
      struct Source {
        std::string dumpFile;
        std::string versionTag, dataSourceTag;
        int vdId = 0;
        int runNumber = 0;
      };

      // Redo the summary and the fcls of one source. Returns the number of fcls written.
      std::size_t reconfigureSource(const Source& source);

      std::vector<Source> sources;
      std::string trainingPlanFile;
      std::string VDResamplerDir;
      std::string fclDir;
      fhicl::ParameterSet trainingPlan;
      fhicl::ParameterSet commonConfig;
  };

  VDResamplerReconfigure::VDResamplerReconfigure(const Parameters& conf) :
    art::EDAnalyzer(conf),
    trainingPlanFile(conf().trainingPlanFile()),
    VDResamplerDir(conf().VDResamplerDir()),
    fclDir(conf().fclDir()) {

    // Load and validate the training plan up front, so a bad plan fails before any file is written.
    if (trainingPlanFile.empty())
      throw cet::exception("VDResamplerReconfigure")
        << "trainingPlanFile is required but empty.";
    trainingPlan = ParameterSetFromFile(trainingPlanFile).pSet();
    if (!trainingPlan.has_key("common_training_config"))
      throw cet::exception("VDResamplerReconfigure")
        << "trainingPlanFile " << trainingPlanFile << " has no 'common_training_config' table.";
    commonConfig = trainingPlan.get<fhicl::ParameterSet>("common_training_config");
    VDResampler::requireCommonKeys(commonConfig, trainingPlanFile, "VDResamplerReconfigure");
    const int planVDID = commonConfig.get<int>("VirtualDetectorID");

    // Check every name up front too, for the same reason.
    for (const std::string& dumpFile : conf().hitDumpFiles()) {
      Source source;
      source.dumpFile = dumpFile;
      if (!VDResampler::parseRootDumpFileName(dumpFile, source.versionTag, source.vdId,
                                              source.dataSourceTag, source.runNumber))
        throw cet::exception("VDResamplerReconfigure")
          << "ROOT dump file name does not match the expected "
          << "nts.<owner>.STMVDResamplerConfigure_VD<id>_hitDump.<ver>.<run6>_<src8>.root convention: "
          << dumpFile;
      // The dump holds the hits of one VD, so the plan must be for that same VD.
      if (source.vdId != planVDID)
        throw cet::exception("VDResamplerReconfigure")
          << "ROOT dump " << dumpFile << " is for VD" << source.vdId
          << " but common_training_config.VirtualDetectorID in " << trainingPlanFile
          << " is " << planVDID << ".";
      // Two dumps of the same source would write the same output files.
      for (const Source& other : sources)
        if (other.dataSourceTag == source.dataSourceTag && other.runNumber == source.runNumber
            && other.versionTag == source.versionTag)
          throw cet::exception("VDResamplerReconfigure")
            << "hitDumpFiles entries " << other.dumpFile << " and " << dumpFile
            << " have the same version, run and data source, so they would write the same hit "
            << "summary. Merge the dumps (hadd) if they are parts of one dataset.";
      sources.push_back(source);
    }
    if (sources.empty())
      throw cet::exception("VDResamplerReconfigure")
        << "hitDumpFiles is empty; there is nothing to redo.";
  }

  void VDResamplerReconfigure::endJob() {
    // Each dump is independent. A failure aborts the whole job.
    std::size_t totalFcls = 0;
    for (const Source& source : sources)
      totalFcls += reconfigureSource(source);

    mf::LogInfo("VDResamplerReconfigure")
      << "Wrote " << sources.size() << " hit summary file(s) and " << totalFcls
      << " training fcl(s) using plan " << trainingPlanFile << ".";
  }

  std::size_t VDResamplerReconfigure::reconfigureSource(const Source& source) {
    // Build the emit context from the plan, then override the version and the run with those in the
    // dump's name.
    VDResampler::EmitContext ctx =
      VDResampler::makeEmitContext(commonConfig, source.dataSourceTag, trainingPlanFile,
                                   VDResamplerDir, fclDir, "VDResamplerReconfigure");
    if (VDResampler::checkedVersionTag(ctx.versionTag) != source.versionTag
        || ctx.runNumber != source.runNumber)
      mf::LogWarning("VDResamplerReconfigure")
        << "ROOT dump " << source.dumpFile << " has version " << source.versionTag << " and run "
        << source.runNumber << ", but the plan has version " << ctx.versionTag << " and run "
        << ctx.runNumber << " for " << source.dataSourceTag << ". Using those of the dump.";
    ctx.versionTag  = source.versionTag;
    ctx.runNumber   = source.runNumber;
    ctx.generatedBy = "VDResamplerReconfigure_module.cc (from " + source.dumpFile + ")";

    mf::LogInfo("VDResamplerReconfigure")
        << "Redoing the hit summary and training fcls for VD" << source.vdId << " "
        << source.dataSourceTag << " (version " << source.versionTag << ", run " << source.runNumber
        << ") from " << source.dumpFile << ":" << ctx.treeName << ", plan " << trainingPlanFile << ".";

    VDResampler::HitCounter counter(trainingPlan, source.dataSourceTag, "VDResamplerReconfigure");
    VDResampler::forEachDownstreamHitRoot(
      source.dumpFile, ctx.treeName, ctx.virtualDetectorID, "VDResamplerReconfigure",
      [&counter](int pdgId, double x, double y, double, double, double, double, double) {
        counter.count(pdgId, x, y);
      });
    if (counter.species().empty())
      throw cet::exception("VDResamplerReconfigure")
        << "ROOT dump " << source.dumpFile << " has no hits on VD" << source.vdId << " with pz>0.";

    return VDResampler::writeSummaryAndTrainingFcls(trainingPlan, ctx, counter.species(),
                                                    "VDResamplerReconfigure");
  }

}; // end namespace mu2e

DEFINE_ART_MODULE(mu2e::VDResamplerReconfigure)
