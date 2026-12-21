// Direct TrackToCalo tutorial.
//
// The macro accepts several tracking DST levels and only executes the
// reconstruction stages missing from the input.  Keep this common workflow
// synchronized with Fun4All_KFP_Conv.C; only the final analysis module differs.

#include <fun4all/Fun4AllUtils.h>
#include <G4_ActsGeom.C>
#include <HIJetReco.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <G4_Mbd.C>
#include <GlobalVariables.C>
#include <Trkr_Clustering.C>
#include <Trkr_LaserClustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>
#include <Calo_Calib.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/DBInterface.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexReco.h>
#include <trackreco/PHActsTrackProjection.h>

#include <jetbase/FastJetAlgo.h>
#include <jetbase/Jet.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <TDirectory.h>
#include <cstdlib>
#include <cmath>
#include <ffaobjects/SyncObject.h>
#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include <jetbackground/RetowerCEMC.h>

#include <caloreco/CaloGeomMapping.h>
#include <caloreco/RawClusterBuilderTemplate.h>

#include <track_to_calo/TrackToCalo.h>
#include <track_to_calo/JetChargeTreeMaker.h>
#include <track_to_calo/TriggerSelection.h>
#include <track_to_calo/VertexSelection.h>
#include <track_to_calo/VertexSelectionQA.h>
#include <calotrigger/TriggerRunInfoReco.h>
#include <mbd/MbdReco.h>
#include <tpcconditions/TpcConditionsReco.h>
#include <trackbase_historic/SvtxTrack.h>

#include <stdio.h>

// Check the stream while its own Sync object is still current. Let Fun4All
// handle normal resynchronization (nonzero SyncIt return) before comparing.
class ChargeDstInput : public Fun4AllDstInputManager
{
 public:
    using Fun4AllDstInputManager::Fun4AllDstInputManager;
    int SyncIt(const SyncObject* master) override
    {
        const int rc = Fun4AllDstInputManager::SyncIt(master);
        if (rc != 0) return rc;
        SyncObject* copy = nullptr;
        GetSyncObject(&copy);
        std::unique_ptr<SyncObject> current(copy);
        if (!master || !current || (master->Different(current.get()) & 3U))
        {
            std::cerr << Name() << " run/event synchronization failure" << std::endl;
            gSystem->Exit(1);
        }
        return rc;
    }
};

namespace TrackToCaloReco
{
    // These values mirror the reconstruction switches used by the KFP
    // conversion example.  Matching-specific cuts are grouped near the final
    // TrackToCalo registration block.
    bool get_detector_info = true;
    bool get_dEdx_info = true;
    bool get_calo_info = true;
    float cemc_proj_radius = 102.9;
}

// Filter tower inputs before FastJet, without modifying central sPHENIX libraries.
// Jet::get_pt() is a magnitude, including for negative-energy Sub1 towers.
class PtCutTowerJetInput : public TowerJetInput
{
 public:
    PtCutTowerJetInput(Jet::SRC source, double minPt,
                       const std::string &prefix = "TOWERINFO_CALIB")
      : TowerJetInput(source, prefix)
      , m_minPt(minPt)
    {
    }

    std::vector<Jet *> get_input(PHCompositeNode *topNode) override
    {
        auto inputs = TowerJetInput::get_input(topNode);
        if (m_minPt <= 0.0) return inputs;

        std::vector<Jet *> accepted;
        accepted.reserve(inputs.size());
        for (auto *tower : inputs)
        {
            if (tower && std::isfinite(tower->get_pt()) &&
                tower->get_pt() >= m_minPt)
            {
                accepted.push_back(tower);
            }
            else
            {
                delete tower;
            }
        }
        return accepted;
    }

 private:
    double m_minPt;
};

using namespace TrackToCaloReco;

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libtrack_to_calo.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libTpcConditions.so)

bool IsListFile = false;
bool IsDstFile = false;
bool DoUnpacking = false;
bool DoClustering = false;
bool DoSeeding = false;
bool DoFitting = false;

void CheckDstType(const std::string inputDST)
{
    // Start from the latest reconstruction stage already present in the DST.
    // This is why the same macro can accept streaming-event, cluster, seed, or
    // fitted-track input.
    if (inputDST.find("DST_STREAMING_EVENT") != std::string::npos)
    {
        DoUnpacking = true;
        DoClustering = true;
        DoSeeding = true;
        DoFitting = true;
    }
    else if (inputDST.find("DST_TRKR_CLUSTER") != std::string::npos)
    {
        DoUnpacking = false;
        DoClustering = false;
        DoSeeding = true;
        DoFitting = true;
    }
    else if (inputDST.find("DST_TRKR_SEED") != std::string::npos)
    {
        DoUnpacking = false;
        DoClustering = false;
        DoSeeding = false;
        DoFitting = true;
    }
    else if (inputDST.find("DST_TRKR_TRACKS") != std::string::npos)
    {
        DoUnpacking = false;
        DoClustering = false;
        DoSeeding = false;
        DoFitting = false;
    }
    return;
}

std::string GetRunInfo(const std::string &filename)
{
    const std::vector<std::string> runspecies_patterns = {"run2pp", "run3pp", "run3auau"};

    boost::char_separator<char> sep("_");
    boost::tokenizer<boost::char_separator<char>> tok(filename, sep);

    for (const auto &t : tok)
    {
        for (const auto &pattern : runspecies_patterns)
        {
            if (t == pattern)
            {
                return t;
            }
        }
    }

    std::cout << "Cannot extract run info from filename!" << std::endl;
    return "";
}

void Fun4All_TrackCaloMatch(const int nEvents = -1,
                const std::string inputDST = "DST_TRKR_TRACKS_run3pp_ana581_2026p005_v001-00079528-00000.root",
                const std::string outDir = "./",
                const int nSkip = 0,
                const bool convertSeeds = false,
                const bool writeJetChargeTree = true,
                const std::string jetMode = "unsubtracted", // "unsubtracted" or "sub1"
                const bool enableTrackToCalo = false,
                const double minTowerPt = 0.0,
                const bool enableEventSelection = true,
                const std::string triggerName = "Jet 10 GeV + MBD NS >= 1",
                const bool requireVertexMembership = true,
                const std::string cdbTag = "calo003",
                const bool enableVertexSelectionQA = false)
{
    auto option = [](const char* name, const char* fallback) {
        const char* value = gSystem->Getenv(name);
        return std::string(value ? value : fallback);
    };
    auto flag = [&](const char* name, bool fallback) {
        const auto value = option(name, fallback ? "true" : "false");
        if (value == "true" || value == "1") return true;
        if (value == "false" || value == "0") return false;
        std::cerr << "Invalid boolean " << name << std::endl;
        gSystem->Exit(1);
        return false;
    };
    const auto method = option("TRACKCALO_VERTEX_METHOD", "HighestOccupancy");
    const bool c0 = writeJetChargeTree && flag("TRACKCALO_C0", requireVertexMembership);
    const bool t1 = writeJetChargeTree && flag("TRACKCALO_T1", false);
    const bool fractions = flag("TRACKCALO_FRACTIONS", true);
    const auto limit = option("TRACKCALO_DZ_MAX", "6");
    char* end = nullptr;
    const float dzMax = std::strtof(limit.c_str(), &end);
    if ((method != "HighestOccupancy" && method != "ClosestMBD") ||
        !std::isfinite(dzMax) || end == limit.c_str() || *end || dzMax < 0 ||
        (c0 && !requireVertexMembership) || (t1 && !c0))
    {
        std::cerr << "Invalid vertex or C0/T1 configuration" << std::endl;
        gSystem->Exit(1);
        return;
    }
    // Nominal vertex charge requires a valid event-selected tracking vertex.
    if (writeJetChargeTree && requireVertexMembership && !enableEventSelection)
    {
        std::cerr << "Vertex-associated nominal jet charge requires "
                  << "enableEventSelection=true. Pass requireVertexMembership=false "
                  << "for a non-selected legacy run." << std::endl;
        gSystem->Exit(1);
        return;
    }
    if (writeJetChargeTree && jetMode != "unsubtracted" && jetMode != "sub1")
    {
        std::cerr << "Invalid jetMode: " << jetMode << std::endl;
        gSystem->Exit(1);
        return;
    }

    if (!std::isfinite(minTowerPt) || minTowerPt < 0.0)
    {
        std::cerr << "Invalid minTowerPt: " << minTowerPt
                  << " (must be finite and >= 0 GeV/c)" << std::endl;
        gSystem->Exit(1);
        return;
    }

    // The comparison sample is defined by the existing scaled GL1 trigger.
    // A QA-only run still uses trigger selection, but stops before vertex rejection.
    if (enableVertexSelectionQA && (!enableEventSelection || !TrackToCaloReco::get_calo_info))
    {
        std::cerr << "VertexSelectionQA requires event selection and calorimeter/MBD input" << std::endl;
        gSystem->Exit(1);
        return;
    }

    const bool qaOnly = enableVertexSelectionQA && !writeJetChargeTree && !enableTrackToCalo;
    int eventsToRun = nEvents;

    auto se = Fun4AllServer::instance();
    se->Verbosity(1);
    // se->VerbosityDownscale(500);
    auto rc = recoConsts::instance();

    if (inputDST.find(".list") != std::string::npos)
    {
        IsListFile = true;
        std::cout << "Input is list file" << std::endl;
    }
    if (inputDST.find(".root") != std::string::npos)
    {
        IsDstFile = true;
        std::cout << "Input is dst file" << std::endl;
    }
    if (!IsListFile && !IsDstFile)
    {
        std::cout << "Check your input! Exit" << std::endl;
        gSystem->Exit(0);
    }

    int runnumber = std::numeric_limits<int>::quiet_NaN();
    int segment = std::numeric_limits<int>::quiet_NaN();
    std::string runspecies = "";

    if (IsListFile)
    {
        std::ifstream ifs(inputDST);
        std::string filepath;
        int i = 0;
        while (std::getline(ifs, filepath))
        {
            std::cout << "Adding DST with filepath: " << filepath << std::endl;
            if (i == 0)
            {
                std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(filepath);
                runnumber = runseg.first;
                segment = runseg.second;
                runspecies = GetRunInfo(filepath);
                CheckDstType(filepath);
            }
            std::string inputname = "InputManager" + std::to_string(i);
            auto *hitsin = new Fun4AllDstInputManager(inputname);
            hitsin->fileopen(filepath);
            se->registerInputManager(hitsin);
            i++;
        }
    }

    if (IsDstFile)
    {
        std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment(inputDST);
        runnumber = runseg.first;
        segment = runseg.second;
        runspecies = GetRunInfo(inputDST);

        CheckDstType(inputDST);

        if (qaOnly || writeJetChargeTree)
        {
            // Queue lists request up to 1000 events by default, but a fitted
            // tracking DST can contain fewer entries. Use the same file
            // resolution as Fun4AllDstInputManager and read only tree metadata.
            // Cap the request BEFORE run(), rather than treating run=-1 as
            // success: an unexpected short read or synchronization error must
            // still fail. Preserve ROOT's current directory during preflight.
            TDirectory::TContext directoryContext;
            const auto resolved = DBInterface::instance()->location(inputDST);
            std::unique_ptr<TFile> input(TFile::Open(resolved.c_str(), "READ"));
            auto* tree = input && !input->IsZombie() && !input->TestBit(TFile::kRecovered)
                ? dynamic_cast<TTree*>(input->Get("T")) : nullptr;
            if (!tree)
            {
                std::cerr << "VertexSelectionQA: cannot read tracking DST tree T: "
                          << resolved << std::endl;
                gSystem->Exit(1);
                return;
            }
            const Long64_t entries = tree->GetEntries();
            if (nSkip < 0 || nSkip >= entries)
            {
                std::cerr << "VertexSelectionQA: invalid/empty tracking event range: skip="
                          << nSkip << " entries=" << entries << std::endl;
                gSystem->Exit(1);
                return;
            }
            const Long64_t available = entries - nSkip;
            // Fun4All uses nonpositive nEvents for all remaining input.
            const Long64_t planned = nEvents > 0
                ? std::min<Long64_t>(nEvents, available) : available;
            if (planned > std::numeric_limits<int>::max())
            {
                std::cerr << "VertexSelectionQA: event limit exceeds Fun4All int range; split the job"
                          << std::endl;
                gSystem->Exit(1);
                return;
            }
            eventsToRun = static_cast<int>(planned);
            std::cout << "VertexSelectionQA input: requested=" << nEvents
                      << " entries=" << entries << " skip=" << nSkip
                      << " available=" << available << " planned=" << eventsToRun
                      << std::endl;
        }

        auto *hitsin = new Fun4AllDstInputManager("InputManager");
        hitsin->fileopen(inputDST);
        se->registerInputManager(hitsin);
    }

    if (t1)
    {
        std::string seed = option("TRACKCALO_SEED_FILE", "");
        if (seed.empty())
        {
            seed = inputDST.substr(inputDST.find_last_of('/') + 1);
            if (seed.find("DST_TRKR_TRACKS_") != 0 || seed.find(".root") == std::string::npos)
            {
                std::cerr << "T1 requires a single tracking DST and corresponding seed DST" << std::endl;
                gSystem->Exit(1);
                return;
            }
            seed.replace(0, std::string("DST_TRKR_TRACKS").size(), "DST_TRKR_SEED");
        }
        auto* seeds = new ChargeDstInput("ChargeSeedInput");
        if (Fun4AllUtils::GetRunSegment(seed) != std::make_pair(runnumber, segment) ||
            seeds->fileopen(seed) != 0)
        {
            std::cerr << "Missing or mismatched seed DST " << seed << std::endl;
            gSystem->Exit(1);
            return;
        }
        se->registerInputManager(seeds);
    }

    rc->set_IntFlag("RUNNUMBER", runnumber);
    rc->set_IntFlag("RUNSEGMENT", segment);
    rc->set_uint64Flag("TIMESTAMP", runnumber);

    Enable::CDB = true;
    rc->set_StringFlag("CDB_GLOBALTAG", cdbTag);
    std::cout << "CDB_GLOBALTAG: " << cdbTag << std::endl;
    rc->set_uint64Flag("TIMESTAMP", runnumber);

    TriggerSelection* triggerSelection = nullptr;
    if (enableEventSelection)
    {
        se->registerSubsystem(new TriggerRunInfoReco());
        triggerSelection = new TriggerSelection();
        triggerSelection->setTriggerName(triggerName);
        se->registerSubsystem(triggerSelection);
        // Match v22's upstream GainOK/FieldOK veto before both vertex paths.
        se->registerSubsystem(new TpcConditionsReco());
    }

    std::stringstream nice_runnumber;
    nice_runnumber << std::setw(8) << std::setfill('0') << to_string(runnumber);

    int rounded_up = 100 * (std::ceil((float)runnumber / 100));
    std::stringstream nice_rounded_up;
    nice_rounded_up << std::setw(8) << std::setfill('0') << to_string(rounded_up);

    int rounded_down = 100 * (std::floor((float)runnumber / 100));
    std::stringstream nice_rounded_down;
    nice_rounded_down << std::setw(8) << std::setfill('0') << to_string(rounded_down);

    std::stringstream nice_segment;
    nice_segment << std::setw(5) << std::setfill('0') << to_string(segment);

    std::stringstream nice_skip;
    nice_skip << std::setw(5) << std::setfill('0') << to_string(nSkip);

    if (DoFitting && !DoSeeding && (get_dEdx_info || get_detector_info))
    {
        std::string clus_anacdbver = "ana538_2025p011_v001"; //XXX
        std::string clus_file = "";
        if (runspecies == "run3pp" || runspecies == "run3auau")
        {
            clus_file = "/sphenix/lustre01/sphnxpro/production/"
                + runspecies + "/physics/" + clus_anacdbver
                + "/DST_TRKR_CLUSTER/run_" + nice_rounded_down.str() + "_" + nice_rounded_up.str()
                + "/DST_TRKR_CLUSTER_" + runspecies + "_" + clus_anacdbver + "-" + nice_runnumber.str() + "-" + nice_segment.str() + ".root";
        }
        if (runspecies == "run2pp")
        {
            clus_file = "/sphenix/lustre01/sphnxpro/production/"
                + runspecies + "/physics/" + clus_anacdbver
                + "/DST_TRKR_CLUSTER/run_" + nice_rounded_down.str() + "_" + nice_rounded_up.str()
                + "/dst/DST_TRKR_CLUSTER_" + runspecies + "_" + clus_anacdbver + "-" + nice_runnumber.str() + "-" + nice_segment.str() + ".root";
        }
        std::cout << "Input cluster DST: " << clus_file << std::endl;

        auto hitsinclus = new Fun4AllDstInputManager("ClusterInputManager");
        hitsinclus->fileopen(clus_file);
        se->registerInputManager(hitsinclus);
    }

    if (get_calo_info)
    {
        // IMPORTANT: this segment conversion and the production tag are
        // specific to the input production used to prepare the tutorial.
        // Verify event synchronization before launching a large campaign.
        int ratio_nCalo_over_nTrkr = 100; // number of events per calo DST divided by number of events per tracking DST
        std::stringstream nice_segment_calo;
        nice_segment_calo << std::setw(5) << std::setfill('0') << to_string(segment / ratio_nCalo_over_nTrkr);

        std::string calo_anacdbver = "pro001_pcdb001_v001";
        std::string calo_file = "";
        calo_file = "/sphenix/lustre01/sphnxpro/production/"
                + runspecies + "/physics/" + calo_anacdbver
                + "/DST_CALOFITTING/run_" + nice_rounded_down.str() + "_" + nice_rounded_up.str()
                + "/DST_CALOFITTING_" + runspecies + "_" + calo_anacdbver + "-" + nice_runnumber.str() + "-" + nice_segment_calo.str() + ".root";
        std::cout << "Input calo DST: " << calo_file << std::endl;

        Fun4AllDstInputManager* hitsincalo = writeJetChargeTree
            ? new ChargeDstInput("CaloInputManager")
            : new Fun4AllDstInputManager("CaloInputManager");
        if (hitsincalo->fileopen(calo_file) != 0)
        {
            gSystem->Exit(1);
            return;
        }
        se->registerInputManager(hitsincalo);
    }

    std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");

    Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
    ingeo->AddFile(geofile);
    se->registerInputManager(ingeo);

    // set flags
    TRACKING::streaming_mode = true;

    Enable::MVTX_APPLYMISALIGNMENT = true;
    ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;

    // distortion calibration mode
    /*
     * set to true to enable residuals in the TPC with
     * TPC clusters not participating to the ACTS track fit
     */
    G4TRACKING::SC_CALIBMODE = false;

    TpcReadoutInit(runnumber);
    // these lines show how to override the drift velocity and time offset values set in TpcReadoutInit
    // G4TPC::tpc_drift_velocity_reco = 0.0073844; // cm/ns
    // TpcClusterZCrossingCorrection::_vdrift = G4TPC::tpc_drift_velocity_reco;
    // G4TPC::tpc_tzero_reco = -5*50;  // ns
    std::cout << " run: " << runnumber << " samples: " << TRACKING::reco_tpc_maxtime_sample << " pre: " << TRACKING::reco_tpc_time_presample << " vdrift: " << G4TPC::tpc_drift_velocity_reco << std::endl;

    G4TPC::REJECT_LASER_EVENTS = true;
    G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = true;
    // Flag for running the tpc hit unpacker with zero suppression on
    TRACKING::tpc_zero_supp = true;

    // to turn on the default static corrections, enable the two lines below
    G4TPC::ENABLE_STATIC_CORRECTIONS = true;
    G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;

    // to turn on the average corrections, enable the three lines below
    // note: these are designed to be used only if static corrections are also applied
    G4TPC::ENABLE_AVERAGE_CORRECTIONS = true;
    G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
    // to use a custom file instead of the database file:
    G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

    G4MAGNET::magfield_rescale = 1;
    TrackingInit();

    if (DoUnpacking)
    {
        for (int felix = 0; felix < 6; felix++)
        {
            Mvtx_HitUnpacking(std::to_string(felix));
        }
        for (int server = 0; server < 8; server++)
        {
            Intt_HitUnpacking(std::to_string(server));
        }
        std::ostringstream ebdcname;
        if (runspecies == "run3pp" || runspecies == "run3auau")
        {
            for (int ebdc = 0; ebdc < 24; ebdc++)
            {
                for (int endpoint = 0; endpoint < 2; endpoint++)
                {
                    ebdcname.str("");
                    if (ebdc < 10)
                    {
                        ebdcname << "0";
                    }
                    ebdcname << ebdc << "_" << endpoint;
                    Tpc_HitUnpacking(ebdcname.str());
                }
            }
        }
        if (runspecies == "run2pp")
        {
            for (int ebdc = 0; ebdc < 24; ebdc++)
            {
                ebdcname.str("");
                if (ebdc < 10)
                {
                    ebdcname << "0";
                }
                ebdcname << ebdc;
                Tpc_HitUnpacking(ebdcname.str());
            }
        }

        Micromegas_HitUnpacking();
    }

    if (DoClustering)
    {
        Mvtx_Clustering();

        Intt_Clustering();

        Tpc_LaserEventIdentifying();

        TPC_Clustering_run2pp();

        Micromegas_Clustering();

        Reject_Laser_Events();
    }

    if (DoSeeding)
    {
        Tracking_Reco_TrackSeed_run2pp();
    }

    if (DoFitting)
    {
        Tracking_Reco_TrackMatching_run2pp();

        G4TRACKING::convert_seeds_to_svtxtracks = convertSeeds;
        std::cout << "Converting to seeds : " << G4TRACKING::convert_seeds_to_svtxtracks << std::endl;
        /*
         * Either converts seeds to tracks with a straight line/helix fit
         * or run the full Acts track kalman filter fit
         */
        if (G4TRACKING::convert_seeds_to_svtxtracks)
        {
            auto *converter = new TrackSeedTrackMapConverter;
            // Default set to full SvtxTrackSeeds. Can be set to
            // SiliconTrackSeedContainer or TpcTrackSeedContainer
            converter->setTrackSeedName("SvtxTrackSeedContainer");
            converter->setFieldMap(G4MAGNET::magfield_tracking);
            converter->Verbosity(0);
            se->registerSubsystem(converter);
        }
        else
        {
            Tracking_Reco_TrackFit_run2pp();
        }

        // vertexing and propagation to vertex
        Tracking_Reco_Vertex_run2pp();
    }

    VertexSelection* vertexSelection = nullptr;
    if (get_calo_info)
    {
        std::cout << "Begin my calo reco" << std::endl;

        if (enableEventSelection || writeJetChargeTree)
        {
            // Official MbdReco reuses the MBD raw container from CALOFITTING.
            se->registerSubsystem(new MbdReco());
        }

        // Both vertex maps are available now. Record before GlobalVertexReco
        // or VertexSelection can modify associations or reject events.
        if (enableVertexSelectionQA)
        {
            std::string qaPath = outDir;
            if (!qaPath.empty() && qaPath.back() != '/') qaPath += "/";
            if (!qaPath.empty()) gSystem->mkdir(qaPath.c_str(), true);
            qaPath += "vertex_selection_qa_" + nice_runnumber.str()
                    + "_" + nice_segment.str() + "_" + nice_skip.str() + ".root";
            auto* vertexQA = new VertexSelectionQA();
            vertexQA->setOutputFile(qaPath);
            se->registerSubsystem(vertexQA);

            // Study-only jobs do not need towers, jets, track projection or
            // nominal vertex rejection. Avoid that expensive downstream work.
            if (qaOnly)
            {
                const int skipStatus = se->skip(nSkip);
                // EventCounter includes trigger-rejected events. Subtract the
                // post-skip value, not the number of saved QA tree entries.
                const int startCounter = se->EventCounter();
                const int runStatus = skipStatus == 0 ? se->run(eventsToRun) : skipStatus;
                const int processed = se->EventCounter() - startCounter;
                const int endStatus = se->End();
                std::cout << "VertexSelectionQA-only status: skip=" << skipStatus
                          << " run=" << runStatus << " end=" << endStatus
                          << " planned=" << eventsToRun << " processed=" << processed
                          << std::endl;
                se->PrintTimer();
                std::cout << "CDB Files used:" << std::endl;
                CDBInterface::instance()->Print();
                delete se;
                // A single-DST request has already been capped to its known
                // size. Any remaining nonzero status or short processing is
                // unexpected. Direct multi-input .list mode retains the strict
                // status check because its synchronized length is not known.
                const bool incomplete = eventsToRun > 0 && processed != eventsToRun;
                gSystem->Exit(skipStatus != 0 || runStatus != 0 || endStatus != 0 || incomplete ? 1 : 0);
                return;
            }
        }

        if (writeJetChargeTree)
        {
            // GlobalVertexv4::get_z() prioritizes SVTX in combined SVTX+MBD
            // vertices. Use MBD-only global vertices for tower-jet geometry;
            // the original SvtxVertexMap is preserved for track membership.
            auto* globalVertex = new GlobalVertexReco("GlobalVertexReco");
            globalVertex->setVertexType(GlobalVertex::MBD);
            se->registerSubsystem(globalVertex);
        }
        else
        {
            Global_Reco();  // preserve the existing non-jet-charge workflow
        }

        if (enableEventSelection)
        {
            vertexSelection = new VertexSelection();
            vertexSelection->configure(method == "HighestOccupancy",
                                       flag("TRACKCALO_DZ_CUT", true) ? dzMax : -1.f);
            se->registerSubsystem(vertexSelection);
        }

        Process_Calo_Calib();

        bool doEMcalRadiusCorr = true;
        auto projection = new PHActsTrackProjection("CaloProjection");
        if (doEMcalRadiusCorr)
        {
            projection->setLayerRadius(SvtxTrack::CEMC, cemc_proj_radius);
        }
        se->registerSubsystem(projection);

	// no longer needed, TOWERGEOM_CEMC_DETAILED is already loaded by the calo_geo
	/*
        CaloGeomMapping *cgm = new CaloGeomMapping();
        cgm->set_detector_name("CEMC");
        cgm->set_UseDetailedGeometry(true);
        se->registerSubsystem(cgm);
	*/

        // The standard Process_Calo_Calib() above already builds CEMC clusters.
        // Only retain this legacy second builder for TrackToCalo-enabled runs.
        // NOTE: when enabled, both builders still target CLUSTERINFO_CEMC.
        if (enableTrackToCalo)
        {
            //////////////////
            // Clusters
            std::cout << "Building clusters" << std::endl;
            RawClusterBuilderTemplate *ClusterBuilder = new RawClusterBuilderTemplate("EmcRawClusterBuilderTemplate");
            ClusterBuilder->Detector("CEMC");
            ClusterBuilder->set_UseDetailedGeometry(true);
            ClusterBuilder->set_threshold_energy(0.070); // for when using basic calibration
            const char *calibrationRoot = getenv("CALIBRATIONROOT");
            if (!calibrationRoot)
            {
                std::cerr << "CALIBRATIONROOT is not set; did you run sphenix_setup.sh?" << std::endl;
                gSystem->Exit(1);
                return;
            }
            std::string emc_prof = calibrationRoot;
            emc_prof += "/EmcProfile/CEMCprof_Thresh30MeV.root";
            // ClusterBuilder->set_UseAltZVertex(3); //0: GlobalVertexMap, 1: MbdVertexMap, 2: Nothing, 3: G4TruthInfo
            ClusterBuilder->LoadProfile(emc_prof);
            ClusterBuilder->set_UseTowerInfo(1); // to use towerinfo objects rather than old RawTower
            se->registerSubsystem(ClusterBuilder);
        }
    }


    // Optional event-level jet-charge inputs. Register after calibrated towers
    // and global vertex reconstruction, before the output writer. Retowered
    // CEMC, HCALIN and HCALOUT are clustered into anti-kT R=0.4 calo jets.
    // Track-jet geometric association is intentionally deferred to analysis.
    if (writeJetChargeTree)
    {
        std::cout << "Calo-jet constituent pT threshold: " << minTowerPt
                  << " GeV/c (0 = original tower inputs)" << std::endl;
        if (!get_calo_info)
        {
            std::cerr << "JetChargeTreeMaker requires get_calo_info" << std::endl;
            gSystem->Exit(1);
            return;
        }

        if (jetMode == "unsubtracted")
        {
            auto *retower = new RetowerCEMC("RetowerCEMC_JetCharge");
            retower->set_towerinfo(true);
            retower->set_frac_cut(1.0);
            retower->set_do_rescale(false);
            retower->set_towerNodePrefix("TOWERINFO_CALIB");
            se->registerSubsystem(retower);

            auto *jetReco = new JetReco("JetReco_JetCharge");
            auto *cemcInput = new PtCutTowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, minTowerPt);
            auto *ihcalInput = new PtCutTowerJetInput(Jet::HCALIN_TOWERINFO, minTowerPt);
            auto *ohcalInput = new PtCutTowerJetInput(Jet::HCALOUT_TOWERINFO, minTowerPt);
            for (auto *input : {cemcInput, ihcalInput, ohcalInput})
                input->set_GlobalVertexType(GlobalVertex::MBD);
            jetReco->add_input(cemcInput);
            jetReco->add_input(ihcalInput);
            jetReco->add_input(ohcalInput);
            jetReco->add_algo(new FastJetAlgo(Jet::ANTIKT, 0.4),
                              "AntiKt_unsubtracted_r04");
            jetReco->set_algo_node("ANTIKT");
            jetReco->set_input_node("TOWER");
            se->registerSubsystem(jetReco);
        }
        else if (jetMode == "sub1")
        {
            // Official sPHENIX HIJetReco.C tower subtraction sequence:
            // retower -> raw R=0.2 seeds -> background -> subtracted seeds
            // -> refined background -> subtracted towers -> anti-kT jets.
            HIJETS::tower_prefix = "TOWERINFO_CALIB";
            HIJETS::do_vertex_type = true;
            HIJETS::vertex_type = GlobalVertex::MBD;
            HIJETS::do_flow = 0;
            HIJETS::do_CS = false;
            HIJETS::is_pp = true;
            Enable::HIJETS_MC = false;
            Enable::HIJETS_TRUTH = false;
            Enable::HIJETS_TOWER = true;
            Enable::HIJETS_TRACK = false;
            Enable::HIJETS_PFLOW = false;
            HIJetReco();

            if (minTowerPt > 0.0)
            {
                // Keep official seed finding and background subtraction unchanged.
                // Cluster an additional final R=0.4 collection using |tower pT|
                // >= minTowerPt. Negative-energy Sub1 towers are retained by
                // magnitude and FastJetAlgoSub handles their signed energies.
                auto *filteredReco = new JetReco("JetReco_Sub1_TowerPtCut");
                auto *cemcInput = new PtCutTowerJetInput(
                    Jet::CEMC_TOWERINFO_SUB1, minTowerPt, HIJETS::tower_prefix);
                auto *ihcalInput = new PtCutTowerJetInput(
                    Jet::HCALIN_TOWERINFO_SUB1, minTowerPt, HIJETS::tower_prefix);
                auto *ohcalInput = new PtCutTowerJetInput(
                    Jet::HCALOUT_TOWERINFO_SUB1, minTowerPt, HIJETS::tower_prefix);
                if (HIJETS::do_vertex_type)
                {
                    cemcInput->set_GlobalVertexType(HIJETS::vertex_type);
                    ihcalInput->set_GlobalVertexType(HIJETS::vertex_type);
                    ohcalInput->set_GlobalVertexType(HIJETS::vertex_type);
                }
                filteredReco->add_input(cemcInput);
                filteredReco->add_input(ihcalInput);
                filteredReco->add_input(ohcalInput);
                filteredReco->add_algo(HIJETS::GetFJAlgo(0.4),
                                       "AntiKt_Tower_r04_Sub1_PtCut");
                filteredReco->set_algo_node(HIJETS::jet_node);
                filteredReco->set_input_node("TOWER");
                se->registerSubsystem(filteredReco);
            }
        }
        else
        {
            std::cerr << "Unknown jetMode '" << jetMode
                      << "'; expected 'unsubtracted' or 'sub1'" << std::endl;
            gSystem->Exit(1);
            return;
        }

        std::string jetTreePath = outDir;
        if (!jetTreePath.empty() && jetTreePath.back() != '/')
        {
            jetTreePath += "/";
        }
        gSystem->mkdir(jetTreePath.c_str(), true);
        jetTreePath += "jet_charge_" + jetMode + "_" + nice_runnumber.str()
                    + "_" + nice_segment.str()
                    + "_" + nice_skip.str() + ".root";

        auto *jetTree = new JetChargeTreeMaker("JetChargeTreeMaker");
        jetTree->setCuts(c0, t1, fractions);
        jetTree->setOutputFile(jetTreePath);
        jetTree->setTriggerSelection(triggerSelection);
        jetTree->setVertexSelection(vertexSelection);
        // Both charge variants are saved; this controls only the nominal alias.
        jetTree->setRequireVertexMembership(requireVertexMembership);
        std::cout << "Nominal jet charge: "
                  << (requireVertexMembership ? "selected-vertex tracks" : "all accepted tracks")
                  << std::endl;
        const std::string jetNode = (jetMode == "unsubtracted")
            ? "AntiKt_unsubtracted_r04"
            : (minTowerPt > 0.0 ? "AntiKt_Tower_r04_Sub1_PtCut"
                                : "AntiKt_Tower_r04_Sub1");
        std::cout << "JetChargeTreeMaker jet node: " << jetNode << std::endl;
        jetTree->setJetNode(jetNode);
        jetTree->setUseSubtractedTowers(jetMode == "sub1");
        jetTree->setTrackPtMin(0.5); // 0.2 GeV/c by track calo matching
        jetTree->setTrackQualityMax(300.);
        jetTree->setMinTpcClusters(22);
        jetTree->requireCrossingZero(true);
        jetTree->setJetPtMin(5.0);
        // JetChargeTreeMaker logs an event summary every 100 entries when Verbosity > 0.
        jetTree->Verbosity(1);
        se->registerSubsystem(jetTree);
    }

    // ---------------------------------------------------------------------
    // The reconstruction workflow above is kept aligned with
    // Fun4All_KFP_Conv.C.  This final registration block is the direct
    // TrackToCalo-specific part of the tutorial.
    // ---------------------------------------------------------------------
    std::string output_path;
    if (enableTrackToCalo)
    {
        output_path = outDir;
        if (!output_path.empty() && output_path.back() != '/')
        {
            output_path += "/";
        }
        gSystem->mkdir(output_path.c_str(), true);
        output_path += "track_calo_pairs_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + ".root";
    
        auto *matcher = new TrackToCalo("TrackToCalo");
        matcher->SetOutputFileName(output_path);
        matcher->EMcalRadiusUser(true);
        matcher->setEMcalRadius(cemc_proj_radius);
        matcher->setTrackPtLowCut(0.2);
        matcher->setTrackQuality(300.);
        matcher->setnTpcClusters(22);
        matcher->requireCrossingZero(true);
        matcher->setEmcalELowCut(0.2);
        matcher->setdphicut(0.10);
        matcher->setdzcut(10.);
        matcher->Verbosity(1);
        se->registerSubsystem(matcher);
    }
    else
    {
        std::cout << "TrackToCalo disabled (no track_calo_pairs output)." << std::endl;
    }

    const int skipRC = se->skip(nSkip);
    const int before = se->EventCounter();
    const int runRC = skipRC ? skipRC : se->run(eventsToRun);
    const int processed = se->EventCounter() - before;
    const int endRC = se->End();
    if (writeJetChargeTree && (runRC || endRC || (eventsToRun > 0 && processed != eventsToRun)))
    {
        std::cerr << "Jet production failed, run=" << runRC << " end=" << endRC
                  << " processed=" << processed << " planned=" << eventsToRun << std::endl;
        gSystem->Exit(1);
        return;
    }
    se->PrintTimer();
    std::cout << "CDB Files used:" << std::endl;
    CDBInterface::instance()->Print();

    delete se;

    if (enableTrackToCalo)
    {
        std::cout << "Finished. Track-calo pairs were written to " << output_path
                  << std::endl;
    }
    else
    {
        std::cout << "Finished. TrackToCalo was disabled." << std::endl;
    }
    gSystem->Exit(0);
}
