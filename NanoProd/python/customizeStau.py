'''
NanoAOD customisation for the displaced-tau / long-lived stau analysis.
To be used with cmsDriver --customise.
It adds to the standard NanoAOD:
  - CHS AK4 jets as the main jet collection, and score from the DisTauTag tagger
  - DisMuon table (from slimmedDisplacedMuons) with ID variables, custom track isolation,
    muon position at ECAL / MB2 and matched-segment info 
  - PF and GEN candidates of AK4 jets (BTV customisation), with their position at ECAL
  - GEN muons propagated to ECAL / MB2 (GenMuonPropagator)
  - dilepton vertex tables (prompt muons, displaced muons, electrons), for material interactions studies
'''

import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var, CandVars
from PhysicsTools.NanoAOD.nano_eras_cff import *

# from PhysicsTools.NanoAOD.simpleCandidateFlatTableProducer_cfi import simpleCandidateFlatTableProducer
## for 14_0_X
# from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer
from PhysicsTools.NanoAOD.simplePATMuonFlatTableProducer_cfi import simplePATMuonFlatTableProducer

from PhysicsTools.NanoAOD.common_cff import *
from PhysicsTools.NanoAOD.genparticles_cff import *
from PhysicsTools.NanoAOD.taus_cff import *
from PhysicsTools.NanoAOD.muons_cff import *
from PhysicsTools.NanoAOD.jetsAK4_CHS_cff import *
from PhysicsTools.NanoAOD.jetsAK4_Puppi_cff import *

from PhysicsTools.PatAlgos.tools.puppiJetMETReclusteringTools import puppiAK4METReclusterFromMiniAOD

import os

## DisTauTag ParticleNet model
DISTAUTAG_GRAPH = "NanoProd/data/particlenet_v1_a27159734e304ea4b7f9e0042baa9e22.pb"
## Copy used for local running
DISTAUTAG_GRAPH_LOCAL = "/afs/cern.ch/work/f/fiorendi/private/displacedTaus/desy/LLStaus_Run2/Production/data/models/particlenet_v1_a27159734e304ea4b7f9e0042baa9e22.pb"

## thanks claude
## tested locally and on dry-run, not yet on a full submission
def _resolve_graph_path(path, local_path=DISTAUTAG_GRAPH_LOCAL):
    """Return the first existing location of the model file:
      0. $DISTAUTAG_GRAPH_PATH, if set (manual override)
      1. path, relative to the current directory      (crab job / running from $CMSSW_BASE/src)
      2. its file name in the current directory        (file shipped with the crab job)
      3. $CMSSW_BASE/src/<path>                        (local, from any directory)
      4. local_path                                    (local copy on afs)
    The crab locations come first, so a job never points to afs when the
    model is shipped with it."""
    file_name = os.path.basename(path)
    candidates = [
        os.environ.get("DISTAUTAG_GRAPH_PATH", ""),
        path,
        file_name,
        os.path.join(os.environ.get("CMSSW_BASE", ""), "src", path) if os.environ.get("CMSSW_BASE") else "",
        local_path,
    ]
    for candidate in candidates:
        if candidate and os.path.exists(candidate):
            print(f"DisTauTag: using model {candidate}")
            return candidate

    fallback = os.path.join("data", file_name)
    print(f"DisTauTag: WARNING model not found in {[c for c in candidates if c]}, using {fallback}")
    return fallback

def _load_propagation_setup(process):
    """Propagators, transient-track builder and tracking geometry needed by the
    custom propagation modules. Safe to call more than once."""
    process.load("Configuration.StandardSequences.Reconstruction_cff")
    process.GlobalTrackingGeometryESProducer = cms.ESProducer("GlobalTrackingGeometryESProducer")

def _muon_track_quality_vars():
    """Muon ID inputs that fall back to the inner track (or -99) when the global track is
    missing. Used both in the DisMuon table and to override the standard Muon table."""
    return dict(
        trkChi2      = Var("? globalTrack().isNonnull() ? globalTrack().normalizedChi2() : ? innerTrack().isNonnull() && innerTrack().isAvailable() ? innerTrack().normalizedChi2() : -99.",float,doc="Normalized Chi Square from either globalTrack or innerTrack "),
        muonHits     = Var("? globalTrack().isNonnull() ? globalTrack().hitPattern().numberOfValidMuonHits() : ?  innerTrack().isNonnull() && innerTrack().isAvailable() ? innerTrack().hitPattern().numberOfValidMuonHits() :-99",float,doc="Number of valid Muon Hits from either globalTrack or innerTrack"),
        pixelHits    = Var("? innerTrack().isNonnull() && innerTrack().isAvailable() ? innerTrack().hitPattern().numberOfValidPixelHits() : -99", float, doc="Number of valid pixel hits"),
        positionChi2 = Var("combinedQuality().chi2LocalPosition", float, doc="chi2 Local Position"),
        trkKink      = Var("combinedQuality().trkKink", float, doc="Track Kink"),
        inTimeMuon   = Var("passed('InTimeMuon')",bool,doc="inTimeMuon ID"),
    )


## Use CHS AK4 jets (finalJets) as the main jet collection instead of PUPPI
def customise_run3_jets(process):
    process.linkedObjects.jets="finalJets" 
    
    process.nanoTableTaskCommon.add(process.jetTask)
    process.nanoTableTaskCommon.add(process.jetForMETTask)
    ## remove puppi table otherwise it tries to save the jet table twice
    process.jetPuppiForMETTask.remove(process.corrT1METJetPuppiTable)
    
    process.jetTablesTask.remove(process.bjetNN)
    process.jetTablesTask.remove(process.cjetNN)
    process.nanoTableTaskCommon.replace(process.jetPuppiTablesTask, process.jetTablesTask)
    
    process.jetTable.externalVariables = cms.PSet()
    
    process.ptRatioRelForEle.srcJet="updatedJets"
    process.ptRatioRelForMu.srcJet="updatedJets"

    return process
 

## Displaced muons (table + custom isolation + MC matching) and DisTauTag on the jets.
def customize_process_and_associate(process, isMC, useCHSJets = True, isCosmics = False) :

    # Lost tracks, not used
#     process.lostTrackTable = cms.EDProducer("SimpleCandidateFlatTableProducer",
#         src = cms.InputTag("lostTracks"),
#         #cut = cms.string(""),
#         cut = cms.string("pt > 1"),
#         name= cms.string("LostTrack"),
#         doc = cms.string("Lost tracks"),
#         singleton = cms.bool(False), # the number of entries is variable
#         extension = cms.bool(False), # this is the main table
#         variables = cms.PSet(
#             CandVars,
#         )
#     )

    ## unpack PF candidates and lost track, needed to compute the custom isolation
    process.load('PhysicsTools.PatAlgos.slimming.unpackedTracksAndVertices_cfi')
    ## Collisions: propagate the global track inside-out.
    ## Cosmics: use the standalone muon track and swap the propagator directions (outside-in).
    track_to_propagate = 'global'
    propAlongStr = 'SteppingHelixPropagatorAlong'
    propOppositeStr = 'SteppingHelixPropagatorOpposite'
    if isCosmics:  
        track_to_propagate = 'muon'
        propAlongStr = 'SteppingHelixPropagatorOpposite'
        propOppositeStr = 'SteppingHelixPropagatorAlong'
        
    _load_propagation_setup(process)

    ## inputTag for the producer and the table, so the ValueMaps are keyed on the
    ## exact collection the table reads.
    disMuonSrc = cms.InputTag("slimmedDisplacedMuons", "", "PAT")

    ## call to producer that computes custom isolation.
    ## it also adds info about the position (sum of coords) of matched segments for each muon
    ## needed for cosmic studies and to identify fake duplicates.
    ## also propagates muon traj to MB2 and save into nano
    process.disMuonIsolation = cms.EDProducer(
          "DisplacedMuonIsolation",
          muons = disMuonSrc,
          tracksForIso = cms.InputTag('unpackedTracksAndVertices'),
          beamSpot = cms.InputTag('offlineBeamSpot'),
          deltaZ = cms.untracked.double(0.5),
          deltaDxy = cms.untracked.double(0.2),
          maxDeltaR = cms.untracked.double(0.3),
          minDeltaR = cms.untracked.double(0.01),
          minTrkPt = cms.untracked.double(1.),
          muPropagator2nd = cms.PSet(
                useTrack = cms.string(track_to_propagate),  # 'none' to use Candidate P4; or 'tracker', 'muon', 'global'
                useState = cms.string("atVertex"), # 'innermost' and 'outermost' require the TrackExtra
                useSimpleGeometry = cms.bool(True),
        	useStation2 = cms.bool(True),
                fallbackToME1 = cms.bool(False),
                cosmicPropagationHypothesis = cms.bool(False),
                useMB2InOverlap = cms.bool(False),
                propagatorAlong = cms.ESInputTag("", propAlongStr),
                propagatorAny = cms.ESInputTag("", "SteppingHelixPropagatorAny"),
                propagatorOpposite = cms.ESInputTag("", propOppositeStr)
          ),
    )
    d_displacedMuonIsoVars = {
          "tkIso_newTk":              ExtVar("disMuonIsolation:isoNewTk"           , float, doc = "computed with pT > 1 tracks which pass propagation to ECAL"),
          "tkIso_newDR":              ExtVar("disMuonIsolation:isoNewDR"           , float, doc = "as tkIsoNewTk, using proj coords for dR"),
          "tkIso_newDR_dz0p2":        ExtVar("disMuonIsolation:isoNewDRDz0p2"      , float, doc = "as tkIsoNewDR, deltaZ(mu,tk) < 0.2"),
          "tkIso_newDR_dz0p2_dxy0p1": ExtVar("disMuonIsolation:isoNewDRDz0p2Dxy0p1", float, doc = "as tkIsoNewDRDz0p2, deltaDxy(tk,BS) < 0.1"),
          "eta_at_ecal":              ExtVar("disMuonIsolation:etaAtEcal"          , float, doc = "eta when muon traj propagated at ECAL surface"),
          "phi_at_ecal":              ExtVar("disMuonIsolation:phiAtEcal"          , float, doc = "phi when muon traj propagated at ECAL surface"),
          "eta_at_mb2":               ExtVar("disMuonIsolation:etaAtMB2"           , float, doc = "eta when muon traj propagated at MB2 surface"),
          "phi_at_mb2":               ExtVar("disMuonIsolation:phiAtMB2"           , float, doc = "phi when muon traj propagated at MB2 surface"),
          "x_at_mb2":                 ExtVar("disMuonIsolation:xAtMB2"             , float, doc = "x when muon traj propagated at MB2 surface"),
          "y_at_mb2":                 ExtVar("disMuonIsolation:yAtMB2"             , float, doc = "y when muon traj propagated at MB2 surface"),
          "z_at_mb2":                 ExtVar("disMuonIsolation:zAtMB2"             , float, doc = "z when muon traj propagated at MB2 surface"),
          "px_at_mb2":                ExtVar("disMuonIsolation:pxAtMB2"            , float, doc = "px when muon traj propagated at MB2 surface"),
          "py_at_mb2":                ExtVar("disMuonIsolation:pyAtMB2"            , float, doc = "py when muon traj propagated at MB2 surface"),
          "pz_at_mb2":                ExtVar("disMuonIsolation:pzAtMB2"            , float, doc = "pz when muon traj propagated at MB2 surface"),
          "sumSegX":                  ExtVar("disMuonIsolation:sumSegX"            , float, doc = "sum of matched segments x coordinate"),
          "sumSegY":                  ExtVar("disMuonIsolation:sumSegY"            , float, doc = "sum of matched segments y coordinate"),
          "sumSegZ":                  ExtVar("disMuonIsolation:sumSegZ"            , float, doc = "sum of matched segments z coordinate"),
          "nSeg":                     ExtVar("disMuonIsolation:nSeg"               , float, doc = "number of matched segments with coordinates"),
    }

    process.disMuonTable = simplePATMuonFlatTableProducer.clone(
        src = disMuonSrc,
        name = cms.string("DisMuon"),
        doc = cms.string("Displaced Muon Collection"),
        singleton = cms.bool(False), # the number of entries is variable
        extension = cms.bool(False), # this is the main table
        variables = cms.PSet(CandVars,
            **_muon_track_quality_vars(),   # trkChi2, muonHits, pixelHits, positionChi2, trkKink, inTimeMuon
            ptErr   = Var("bestTrack().ptError()", float, doc = "ptError of the muon track", precision=6),
            tunepRelPt = Var("tunePMuonBestTrack().pt/pt",float,doc="TuneP relative pt, tunePpt/pt",precision=6),
            dz = Var("dB('PVDZ')",float,doc="dz (with sign) wrt first PV, in cm",precision=10),
            dzErr = Var("abs(edB('PVDZ'))",float,doc="dz uncertainty, in cm",precision=6),
            dxybs = Var("dB('BS2D')",float,doc="dxy (with sign) wrt the beam spot, in cm",precision=10),
            dxy = Var("dB('PV2D')",float,doc="dxy (with sign) wrt first PV, in cm",precision=10),
            dxyErr = Var("edB('PV2D')",float,doc="dxy uncertainty, in cm",precision=6),
            validFraction = Var("? innerTrack().isNonnull() && innerTrack().isAvailable() ? innerTrack().validFraction() : -99", float, doc="Inner Track Valid Fraction"),
            ip3d = Var("abs(dB('PV3D'))",float,doc="3D impact parameter wrt first PV, in cm",precision=10),
            sip3d = Var("abs(dB('PV3D')/edB('PV3D'))",float,doc="3D impact parameter significance wrt first PV",precision=10),
            segmentComp   = Var("segmentCompatibility()", float, doc = "muon segment compatibility", precision=14), # keep higher precision since people have cuts with 3 digits on this
            nStations = Var("numberOfMatchedStations", "uint8", doc = "number of matched stations with default arbitration (segment & track)"),
            nTrackerLayers = Var("?track.isNonnull?innerTrack().hitPattern().trackerLayersWithMeasurement():0", "uint8", doc = "number of layers in the tracker"),
            highPurity = Var("?track.isNonnull?innerTrack().quality('highPurity'):0", bool, doc = "inner track is high purity"),
            jetIdx = Var("?hasUserCand('jet')?userCand('jet').key():-1", "int16", doc="index of the associated jet (-1 if none)"),
            svIdx = Var("?hasUserCand('vertex')?userCand('vertex').key():-1", "int16", doc="index of matching secondary vertex"),
            tkRelIso = Var("isolationR03().sumPt/tunePMuonBestTrack().pt",float,doc="Tracker-based relative isolation dR=0.3 for highPt, trkIso/tunePpt",precision=6),
            #miniPFRelIso_chg = Var("userFloat('miniIsoChg')/pt",float,doc="mini PF relative isolation, charged component"),
            #miniPFRelIso_all = Var("userFloat('miniIsoAll')/pt",float,doc="mini PF relative isolation, total (with scaled rho*EA PU corrections)"),
            pfRelIso03_chg = Var("pfIsolationR03().sumChargedHadronPt/pt",float,doc="PF relative isolation dR=0.3, charged component"),
            pfRelIso03_all = Var("(pfIsolationR03().sumChargedHadronPt + max(pfIsolationR03().sumNeutralHadronEt + pfIsolationR03().sumPhotonEt - pfIsolationR03().sumPUPt/2,0.0))/pt",float,doc="PF relative isolation dR=0.3, total (deltaBeta corrections)"),
            pfRelIso04_all = Var("(pfIsolationR04().sumChargedHadronPt + max(pfIsolationR04().sumNeutralHadronEt + pfIsolationR04().sumPhotonEt - pfIsolationR04().sumPUPt/2,0.0))/pt",float,doc="PF relative isolation dR=0.4, total (deltaBeta corrections)"),
            #jetRelIso = Var("?userCand('jetForLepJetVar').isNonnull()?(1./userFloat('ptRatio'))-1.:(pfIsolationR04().sumChargedHadronPt + max(pfIsolationR04().sumNeutralHadronEt + pfIsolationR04().sumPhotonEt - pfIsolationR04().sumPUPt/2,0.0))/pt",float,doc="Relative isolation in matched jet (1/ptRatio-1, pfRelIso04_all if no matched jet)",precision=8),
            #jetPtRelv2 = Var("?userCand('jetForLepJetVar').isNonnull()?userFloat('ptRel'):0",float,doc="Relative momentum of the lepton with respect to the closest jet after subtracting the lepton",precision=8),
            tightCharge = Var("?(muonBestTrack().ptError()/muonBestTrack().pt() < 0.2)?2:0", "uint8", doc="Tight charge criterion using pterr/pt of muonBestTrack (0:fail, 2:pass)"),
            looseId  = Var("isGlobalMuon||isTrackerMuon",bool, doc="muon is loose muon"),
            isPFcand = Var("isPFMuon",bool,doc="muon is PF candidate"),
            isGlobal = Var("isGlobalMuon",bool,doc="muon is global muon"),
            isTracker = Var("isTrackerMuon",bool,doc="muon is tracker muon"),
            isStandalone = Var("isStandAloneMuon",bool,doc="muon is a standalone muon"),
            mediumId = Var("? (globalTrack().isNonnull()) && (isGlobalMuon) && (globalTrack().normalizedChi2() < 3) && (combinedQuality().chi2LocalPosition < 12) && (combinedQuality().trkKink < 20) && (innerTrack().validFraction() > 0.8) && (segmentCompatibility() > 0.303) ? 1 : ? (globalTrack().isNonnull()) && (innerTrack().validFraction() > 0.8) && (segmentCompatibility() > 0.451) ? 1 : 0",bool,doc="cut-based ID, medium WP"),
            mediumPromptId = Var("passed('CutBasedIdMediumPrompt')",bool,doc="cut-based ID, medium prompt WP"),
            tightId = Var("? (globalTrack().isNonnull()) && (globalTrack().normalizedChi2() < 10) && (globalTrack().hitPattern().numberOfValidMuonHits() > 0) && (numberOfMatchedStations > 1) && (innerTrack().hitPattern().numberOfValidPixelHits() > 0) && (innerTrack().hitPattern().trackerLayersWithMeasurement() > 5) ? 1 : 0","bool",doc="cut-based ID, tight WP"),
            softId = Var("passed('SoftCutBasedId')",bool,doc="soft cut-based ID"),
            softMvaId = Var("passed('SoftMvaId')",bool,doc="soft MVA ID"),
            softMva = Var("softMvaValue()",float,doc="soft MVA ID score",precision=6),
            highPtId = Var("?passed('CutBasedIdGlobalHighPt')?2:passed('CutBasedIdTrkHighPt')","uint8",doc="high-pT cut-based ID (1 = tracker high pT, 2 = global high pT, which includes tracker high pT)"),
            pfIsoId = Var("passed('PFIsoVeryLoose')+passed('PFIsoLoose')+passed('PFIsoMedium')+passed('PFIsoTight')+passed('PFIsoVeryTight')+passed('PFIsoVeryVeryTight')","uint8",doc="PFIso ID from miniAOD selector (1=PFIsoVeryLoose, 2=PFIsoLoose, 3=PFIsoMedium, 4=PFIsoTight, 5=PFIsoVeryTight, 6=PFIsoVeryVeryTight)"),
            tkIsoId = Var("?passed('TkIsoTight')?2:passed('TkIsoLoose')","uint8",doc="TkIso ID (1=TkIsoLoose, 2=TkIsoTight)"),
            miniIsoId = Var("passed('MiniIsoLoose')+passed('MiniIsoMedium')+passed('MiniIsoTight')+passed('MiniIsoVeryTight')","uint8",doc="MiniIso ID from miniAOD selector (1=MiniIsoLoose, 2=MiniIsoMedium, 3=MiniIsoTight, 4=MiniIsoVeryTight)"),
            mvaMuID = Var("mvaIDValue()",float,doc="MVA-based ID score ",precision=6),
            #mvaMuID_WP = Var("userFloat('mvaIDMuon_wpMedium') + userFloat('mvaIDMuon_wpTight')","uint8",doc="MVA-based ID selector WPs (1=MVAIDwpMedium,2=MVAIDwpTight)"),
            multiIsoId = Var("?passed('MultiIsoMedium')?2:passed('MultiIsoLoose')","uint8",doc="MultiIsoId from miniAOD selector (1=MultiIsoLoose, 2=MultiIsoMedium)"),
            puppiIsoId = Var("passed('PuppiIsoLoose')+passed('PuppiIsoMedium')+passed('PuppiIsoTight')", "uint8", doc="PuppiIsoId from miniAOD selector (1=Loose, 2=Medium, 3=Tight)"),
            triggerIdLoose = Var("passed('TriggerIdLoose')",bool,doc="TriggerIdLoose ID"),
            timeAtIpInOut = Var("time().timeAtIpInOut()",float,doc="time from DT/CSC at IP, InOut hypothesis"),
            timeAtIpInOutErr = Var("time().timeAtIpInOutErr()",float,doc="unc on time from DT/CSC at IP, InOut hypothesis"),
            timeAtIpOutIn = Var("time().timeAtIpOutIn()",float,doc="time from DT/CSC at IP, OutIn hypothesis"),
            timeAtIpOutInErr = Var("time().timeAtIpOutInErr()",float,doc="unc on time from DT/CSC at IP, OutIn hypothesis"),
            timeNDof = Var("time().nDof()",float,doc="number of measurements used in timing calculation"),
            numberOfValidMuonDTHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().numberOfValidMuonDTHits() : 0", "uint8", doc = "number of valid muon DT hits"),
            numberOfValidMuonCSCHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().numberOfValidMuonCSCHits() : 0", "uint8", doc = "number of valid muon CSC hits"),
            numberOfValidMuonRPCHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().numberOfValidMuonRPCHits() : 0", "uint8", doc = "number of valid muon RPC hits"),
            numberOfValidMuonHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().numberOfValidMuonHits() : 0", "uint8", doc = "number of valid muon hits from sta track"),
            dtStationsWithValidHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().dtStationsWithValidHits() : 0", "uint8", doc = "number of dt stations with hits"),
            cscStationsWithValidHits = Var("? isStandAloneMuon ? standAloneMuon().hitPattern().cscStationsWithValidHits() : 0", "uint8", doc = "number of csc stations with hits"),
            staTrackNormChi2 = Var("? isStandAloneMuon ? standAloneMuon().normalizedChi2() : 0", float, doc = "nsta track normalizedChi2"),
            pca_phi = Var("? isStandAloneMuon ? standAloneMuon().referencePoint().phi() : 0", float, doc = "phi at the point of closest approch"),
            pca_x = Var("? isStandAloneMuon ? standAloneMuon().referencePoint().x() : -999", float, doc = "x at the point of closest approch"),
            pca_y = Var("? isStandAloneMuon ? standAloneMuon().referencePoint().y() : -999", float, doc = "y at the point of closest approch"),
            pca_z = Var("? isStandAloneMuon ? standAloneMuon().referencePoint().z() : -999", float, doc = "z at the point of closest approch"),
            px   = Var("px()", float, doc = "px", precision=6),
            py   = Var("py()", float, doc = "py", precision=6),
            outertrack_pt  = Var("? outerTrack().isNonnull() ? outerTrack().pt(): 0",  float, doc = "pt from the outer track"),
            outertrack_phi = Var("? outerTrack().isNonnull() ? outerTrack().phi(): 0", float, doc = "phi from the outer track"),
            outertrack_eta = Var("? outerTrack().isNonnull() ? outerTrack().eta(): 0", float, doc = "eta from the outer track"),
            #Sim Variables, not available for displaced muons
        ),
    )

    process.disMuonTable.externalVariables = process.disMuonTable.externalVariables.clone(**d_displacedMuonIsoVars)
    process.disMuonTablesTask = cms.Task(process.disMuonTable)


    if isMC:     
        process.disMuonsMCMatchForTable = cms.EDProducer("MCMatcher",    # cut on deltaR, deltaPt/Pt; pick best by deltaR
            src         = process.disMuonTable.src,                      # final reco collection
            matched     = cms.InputTag("finalGenParticles"),             # final mc-truth particle collection
            mcPdgId     = cms.vint32(13),               # one or more PDG ID (13 = mu); absolute values (see below)
            checkCharge = cms.bool(False),              # True = require RECO and MC objects to have the same charge
            mcStatus    = cms.vint32(1),                # PYTHIA status code (1 = stable, 2 = shower, 3 = hard scattering)
            maxDeltaR   = cms.double(0.3),              # Minimum deltaR for the match
            maxDPtRel   = cms.double(0.5),              # Minimum deltaPt/Pt for the match
            resolveAmbiguities    = cms.bool(True),     # Forbid two RECO objects to match to the same GEN object
            resolveByMatchQuality = cms.bool(True),     # False = just match input in order; True = pick lowest deltaR pair first
        )
    
        process.disMuonMCTable = cms.EDProducer("CandMCMatchTableProducer",
            src     = process.disMuonTable.src,
            mcMap   = cms.InputTag("disMuonsMCMatchForTable"),
            objName = process.disMuonTable.name,
            objType = cms.string("Muon"), 
            branchName = cms.string("genPart"),
            docString = cms.string("MC matching to status==1 muons"),
        )
        
        process.disMuonMCTask = cms.Task(process.disMuonsMCMatchForTable, process.disMuonMCTable)  


    ## Standard muon table: add some ID inputs
    muonTableForID = muonTable.clone()
    for name, var in _muon_track_quality_vars().items():
        setattr(muonTableForID.variables, name, var)
#     muonTableForID.variables.simType = Var("? simType() ? simType() : -99",int,doc="simType")
#     muonTableForID.variables.simExtType = Var("? simExtType() ? simExtType() : -99",int,doc="simExtType")
#     muonTableForID.variables.simFlavour = Var("? simFlavour() ? simFlavour() : -99",int,doc="simFlavour")
#     muonTableForID.variables.simHeaviestMotherFlavour = Var(" ? simHeaviestMotherFlavour() ? simHeaviestMotherFlavour() : -99",int,doc="simHeaviestMotherFlavour")
#     muonTableForID.variables.simPdgId = Var("? simPdgId() ? simPdgId() : -99",int,doc="simPdgId")
#     muonTableForID.variables.simMotherPdgId = Var("? simMotherPdgId() ? simMotherPdgId() : -99",int,doc="simMotherPdgId")
#     muonTableForID.variables.simBX = Var("? simBX() ? simBX() : -99",int,doc="simBX")
#     muonTableForID.variables.simProdRho = Var("? simProdRho() ? simProdRho(): -99",float,doc="simProdRho")
#     muonTableForID.variables.simProdZ = Var("? simProdZ() ? simProdZ(): -99",float,doc="simProdZ")
#     muonTableForID.variables.simPt = Var("? simPt() ? simPt(): -99",float,doc="simPt")
#     muonTableForID.variables.simEta = Var("? simEta() ? simEta(): -99",float,doc="simEta")
#     muonTableForID.variables.simPhi = Var("? simPhi() ? simPhi(): -99",float,doc='simPhi')
    process.globalReplace("muonTable", muonTableForID)

    ## GEN vertex position (displacement of the GEN particles)
    if isMC:     
        genParticleTable.variables.vertexRho      = Var("vertex.Rho"    , float)
        genParticleTable.variables.vertexR        = Var("vertex.R"      , float)
        
    ## displaced-tau tagger on the AK4 jets
    file = "NanoProd/data/particlenet_v1_a27159734e304ea4b7f9e0042baa9e22.pb"
    if os.path.exists(file):
      file_string = file
    elif os.path.exists( os.path.basename(file) ):
      file_string = os.path.basename(file)
    else:
      file_string = "data/particlenet_v1_a27159734e304ea4b7f9e0042baa9e22.pb"

    process.disTauTag = cms.EDProducer(
          "DisTauTag",
          graphPath = cms.string(_resolve_graph_path(DISTAUTAG_GRAPH)),        
          jets = process.jetTable.src,
          pfCandidates = cms.InputTag('packedPFCandidates'),
          save_inputs  = cms.bool(False)
    )
        
    d_disTauTagVars = {
          "disTauTag_score0":     ExtVar("disTauTag:score0"       , float, doc = "Score 0"),
          "disTauTag_score1":     ExtVar("disTauTag:score1"       , float, doc = "Score 1"),
    }
    
    if useCHSJets:
      process.jetTable.externalVariables = process.jetTable.externalVariables.clone(**d_disTauTagVars)
    else:
      process.jetPuppiTable.externalVariables = process.jetPuppiTable.externalVariables.clone(**d_disTauTagVars)
   
    # Create the task
    process.custom_nanoaod_task = cms.Task(
       process.unpackedTracksAndVertices,
       process.disMuonIsolation,
       process.disMuonTablesTask,
       process.disTauTag,
    )
    
    # Associate the task to the schedule
    process.schedule.associate(process.custom_nanoaod_task)
    if isMC:
        process.custom_nanoaod_MC_task = cms.Task(
           process.disMuonMCTask,
        )
        process.schedule.associate(process.custom_nanoaod_MC_task)

    return process

## propagation for muons
def customTrajPropagation(process, isMC, isCosmics):

    if not isMC:  return process
    
    ## this works if BTVCustomNanoAODStaus has been called previously,
    ## as it replaces the standard genParticleTable with the btvGenTable.
    ## in case the BTV customisation is not required, you should change the lines where the ext variables are set
    ## replacing btvGenTable with genParticleTable
    process.customizedPropagationTask = cms.Task()
    process.schedule.associate(process.customizedPropagationTask)

    _load_propagation_setup(process)
    process.genMuonPropagation = cms.EDProducer(
          "GenMuonPropagator",
          src = process.btvGenTable.src,
          genMuPropagator2nd = cms.PSet(
                useTrack = cms.string("global"),  # 'none' to use Candidate P4; or 'tracker', 'muon', 'global'
                useState = cms.string("atVertex"), # 'innermost' and 'outermost' require the TrackExtra / atVertex
                useSimpleGeometry = cms.bool(True),
        	useStation2 = cms.bool(True),
                fallbackToME1 = cms.bool(False),
                cosmicPropagationHypothesis = cms.bool(False), ## was false for v15 production
                ## If dot < 0 → momentum points toward the origin
                ## If dot > 0 → momentum points away from the origin
                ## ic cosmic = true -> will change prop                
                useMB2InOverlap = cms.bool(False),
                propagatorAlong = cms.ESInputTag("", "SteppingHelixPropagatorAlong"),
                propagatorAny = cms.ESInputTag("", "SteppingHelixPropagatorAny"),
                propagatorOpposite = cms.ESInputTag("", "SteppingHelixPropagatorOpposite")
          ),
          ## Propagators for the explicit MB2-cylinder extrapolation (-> etaAtMB2, xAtMB2, ...).
          propagatorAlong = cms.ESInputTag("", "SteppingHelixPropagatorAlong"),
          propagatorAny = cms.ESInputTag("", "SteppingHelixPropagatorAny"),
          propagatorOpposite = cms.ESInputTag("", "SteppingHelixPropagatorOpposite"),
          isCosmics = cms.bool(isCosmics)
    )
    if isCosmics:  
        process.genMuonPropagation.genMuPropagator2nd.cosmicPropagationHypothesis = cms.bool(True)
        process.genMuonPropagation.genMuPropagator2nd.useTrack = cms.string("muon")
        process.genMuonPropagation.genMuPropagator2nd.useState = cms.string("innermost")
    
    d_genMuonVars = {
          "eta_at_ecal": ExtVar("genMuonPropagation:etaAtEcal" , float, doc = "eta when muon traj propagated at ECAL surface"),
          "phi_at_ecal": ExtVar("genMuonPropagation:phiAtEcal" , float, doc = "phi when muon traj propagated at ECAL surface"),
          "eta_at_mb2" : ExtVar("genMuonPropagation:etaAtMB2"  , float, doc = "eta when muon traj propagated at MB2 surface"),
          "phi_at_mb2" : ExtVar("genMuonPropagation:phiAtMB2"  , float, doc = "phi when muon traj propagated at MB2 surface"),
          "x_at_mb2"   : ExtVar("genMuonPropagation:xAtMB2"  , float, doc = "x when muon traj propagated at MB2 surface"),
          "y_at_mb2"   : ExtVar("genMuonPropagation:yAtMB2"  , float, doc = "y when muon traj propagated at MB2 surface"),
          "z_at_mb2"   : ExtVar("genMuonPropagation:zAtMB2"  , float, doc = "z when muon traj propagated at MB2 surface"),
          "px_at_mb2"  : ExtVar("genMuonPropagation:pxAtMB2"  , float, doc = "px when muon traj propagated at MB2 surface"),
          "py_at_mb2"  : ExtVar("genMuonPropagation:pyAtMB2"  , float, doc = "py when muon traj propagated at MB2 surface"),
          "pz_at_mb2"  : ExtVar("genMuonPropagation:pzAtMB2"  , float, doc = "pz when muon traj propagated at MB2 surface"),
          "prop_eta_at_mb2" : ExtVar("genMuonPropagation:propEtaAtMB2"  , float, doc = "eta when muon traj propagated at MB2 surface using standard prop"),
          "prop_phi_at_mb2" : ExtVar("genMuonPropagation:propPhiAtMB2"  , float, doc = "phi when muon traj propagated at MB2 surface using standard prop"),
          "init_r"     : ExtVar("genMuonPropagation:initr"  , float, doc = "initial r"),
          "init_z"     : ExtVar("genMuonPropagation:initz"  , float, doc = "initial z"),
    }
    
    process.btvGenTable.externalVariables = cms.PSet()
    process.btvGenTable.externalVariables = process.btvGenTable.externalVariables.clone(**d_genMuonVars)
    process.customizedPropagationTask.add(process.genMuonPropagation)
    return process


## Position at the ECAL surface for the jet PF candidates. 
## For MC, also for the GEN tau daughters
## Requires BTVCustomNanoAODStaus (customConstituentsExtTable, btvGenTable) and must run
## after customTrajPropagation, which resets btvGenTable.externalVariables.
def customPFTrajPropagation(process, isMC):

    process.PFPropagationTask = cms.Task()
    process.schedule.associate(process.PFPropagationTask)

    process.pfcandPropagation = cms.EDProducer(
          "PFCandidatePropagator",
          src = cms.InputTag("packedPFCandidates"),
    )
    d_pfPropVars = {
          "eta_at_ecal": ExtVar("pfcandPropagation:etaAtEcal" , float, doc = "eta when charged pion traj propagated at ECAL surface"),
          "phi_at_ecal": ExtVar("pfcandPropagation:phiAtEcal" , float, doc = "phi when charged pion traj propagated at ECAL surface"),
    }
    process.customConstituentsExtTable.externalVariables = cms.PSet()
    process.customConstituentsExtTable.externalVariables = process.customConstituentsExtTable.externalVariables.clone(**d_pfPropVars)
    process.PFPropagationTask.add(process.pfcandPropagation)

    ## propagate Gen PFCands
    if isMC:
        process.customizedPFGENPropagationTask = cms.Task()
        process.schedule.associate(process.customizedPFGENPropagationTask)
    
        process.genPFCandPropagation = cms.EDProducer(
              "GenTauDauPropagator",
              src = process.btvGenTable.src,
    
        )
        d_genPionVars = {
              "eta_at_ecal_pion": ExtVar("genPFCandPropagation:etaAtEcal" , float, doc = "eta when pion traj propagated at ECAL surface"),
              "phi_at_ecal_pion": ExtVar("genPFCandPropagation:phiAtEcal" , float, doc = "phi when pion traj propagated at ECAL surface"),
        }
        process.btvGenTable.externalVariables = process.btvGenTable.externalVariables.clone(**d_genPionVars)
        process.customizedPFGENPropagationTask.add(process.genPFCandPropagation)


    return process


## BTV customisation: store the PF (and, in MC, GEN) candidates of the AK4 jets.
def BTVCustomNanoAODStaus(process, isMC):
    from PhysicsTools.NanoAOD.custom_btv_cff import addPFCands  
    addPFCands(process,False,True,False) ## only AK4 cands
    ## add vars for ECAL and HCAL energy
    process.customConstituentsExtTable.variables.caloFraction = Var("caloFraction", float, doc = "fraction of ECAL+HCAL energy over candidate energy")
    process.customConstituentsExtTable.variables.hcalFraction = Var("hcalFraction", float, doc = "Fraction of Hcal for HF, neutral hadrons, and charged particles")
    process.customConstituentsExtTable.variables.rawCaloFraction = Var("rawCaloFraction", float, doc = "Raw ECAL+HCAL energy over candidate energy for isolated charged hadrons")
    process.customConstituentsExtTable.variables.rawHcalFraction = Var("rawHcalFraction", float, doc = "Fraction of Hcal for isolated charged hadrons")
    
    ### for MC
    if isMC:
        process.load("PhysicsTools.NanoAOD.btvMC_cff")
        from PhysicsTools.NanoAOD.btvMC_cff import addGenCands
        addGenCands(process,False,True,False) ## only AK4 cands
    
    return process


## add to the nanoAOD dedicated collections with the possible vertices between two leptons
## three tables: di-muon (prompt), di-muon (displaced), di-electron
def _dilepton_table_vars():
    return cms.PSet(CandVars,
        normChi2  = Var("userFloat('vtx_normChi2')", float, doc = "Vtx chi2 norm"),
        vtx_x     = Var("userFloat('vtx_x')", float, doc = "Vtx position in x"),
        vtx_y     = Var("userFloat('vtx_y')", float, doc = "Vtx position in y"),
        vtx_z     = Var("userFloat('vtx_z')", float, doc = "Vtx position in z"),
        vtx_lxy   = Var("userFloat('vtx_lxy')", float, doc = "Vtx 2d displacement from BS"),
        l1_pt     = Var("userCand('l1').pt", float, doc = "pt of lepton 1"),
        l1_eta    = Var("userCand('l1').eta", float, doc = "eta of lepton 1"),
        l1_phi    = Var("userCand('l1').phi", float, doc = "phi of lepton 1"),
        l1_charge = Var("userCand('l1').charge", int, doc = "charge of lepton 1"),
        l2_pt     = Var("userCand('l2').pt", float, doc = "pt of lepton 2"),
        l2_eta    = Var("userCand('l2').eta", float, doc = "eta of lepton 2"),
        l2_phi    = Var("userCand('l2').phi", float, doc = "phi of lepton 2"),
        l2_charge = Var("userCand('l2').charge", int, doc = "charge of lepton 2"),
    )

def addDileptonVertices(process, isMC):

    process.dimuonVtxProducer = cms.EDProducer('DimuonVertex',
        src = cms.InputTag('slimmedMuons'),
        lep1Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        lep2Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        preVtxSelection  = cms.string('charge() == 0 && mass < 2.0'),
        postVtxSelection  = cms.string('userFloat("vtx_normChi2") > 0.001'),
        beamSpot = cms.InputTag('offlineBeamSpot')
    )

    process.dimuonTable = cms.EDProducer("SimpleCompositeCandidateFlatTableProducer",
        src = cms.InputTag("dimuonVtxProducer"),
        cut = cms.string(""),
        name = cms.string("dimuon"),
        doc  = cms.string("collection of dimuon vertices"),
        singleton = cms.bool(False), # the number of entries is variable
        extension = cms.bool(False), # this is the main table for the muons
        variables = _dilepton_table_vars(),
    )
    

    ## add vertices from displaced muons
    process.disDimuonVtxProducer = cms.EDProducer('DimuonVertex',
        src = cms.InputTag('slimmedDisplacedMuons'),
        lep1Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        lep2Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        preVtxSelection  = cms.string('charge() == 0 && mass < 2.0'),
        postVtxSelection  = cms.string('userFloat("vtx_normChi2") > 0.001'),
        beamSpot = cms.InputTag('offlineBeamSpot')
    )

    process.disDimuonTable = cms.EDProducer("SimpleCompositeCandidateFlatTableProducer",
        src = cms.InputTag("disDimuonVtxProducer"),
        cut = cms.string(""),
        name = cms.string("disDimuon"),
        doc  = cms.string("collection of dimuon vertices from displaced muons"),
        singleton = cms.bool(False), # the number of entries is variable
        extension = cms.bool(False), # this is the main table for the muons
        variables = _dilepton_table_vars(),
    )


    ## add vertices from electrons
    process.dieleVtxProducer = cms.EDProducer('DielectronVertex',
        src = cms.InputTag('slimmedElectrons'),
        lep1Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        lep2Selection = cms.string('pt > 2.0 && abs(eta) < 2.4 '),
        preVtxSelection  = cms.string('charge() == 0 && mass < 2.0'),
        postVtxSelection  = cms.string('userFloat("vtx_normChi2") > 0.001'),
        beamSpot = cms.InputTag('offlineBeamSpot')
    )

    process.dieleTable = cms.EDProducer("SimpleCompositeCandidateFlatTableProducer",
        src = cms.InputTag("dieleVtxProducer"),
        cut = cms.string(""),
        name = cms.string("diele"),
        doc  = cms.string("collection of diele vertices"),
        singleton = cms.bool(False), # the number of entries is variable
        extension = cms.bool(False), # this is the main table for the muons
        variables = _dilepton_table_vars(),
    )


    process.custom_dilepton_task = cms.Task(
       process.dimuonVtxProducer,
       process.dimuonTable,
       process.disDimuonVtxProducer, 
       process.disDimuonTable,
       process.dieleVtxProducer,
       process.dieleTable,
    )

    # Associate the task 
    process.schedule.associate(process.custom_dilepton_task)
    return process



def customizeStau(process, isCosmics=False):

  ## MC vs data from the GlobalTag name (e.g. "..._mcRun3_...")
  isMC = False
  if '_mc' in process.GlobalTag.globaltag.value():
    isMC = True

#   isTmpCosmics = os.environ.get("NANOTAU_IS_COSMICS", "0") == "1"
#   process.isCosmics = cms.PSet(enabled = cms.bool(isTmpCosmics))
#   isCosmics = process.isCosmics.enabled.value()
  isCosmics = False	
  ## couldn't find a better solution :(
  if 'LooseMuCosmic' in process.source.fileNames[0]: 
    isCosmics = True
  print ('isCosmics = ',isCosmics)
     
  useCHS = True

  # customize stored objects
  ## for CHS
  process = customise_run3_jets(process)
  process = customize_process_and_associate(process, isMC, useCHSJets = useCHS, isCosmics = isCosmics)

#   ## for puppi tune v18
# #   from RecoBTag.ONNXRuntime.pfParticleNetFromMiniAODAK4_cff import _pfParticleNetFromMiniAODAK4PuppiCentralJetTagsAll as pfParticleNetFromMiniAODAK4PuppiCentralJetTagsAll
# #   from RecoBTag.ONNXRuntime.pfParticleNetFromMiniAODAK4_cff import _pfParticleNetFromMiniAODAK4PuppiForwardJetTagsAll as pfParticleNetFromMiniAODAK4PuppiForwardJetTagsAll
# #   from RecoBTag.ONNXRuntime.pfUnifiedParticleTransformerAK4_cff import _pfUnifiedParticleTransformerAK4JetTagsAll as pfUnifiedParticleTransformerAK4JetTagsAll
# #   
# #   btagDiscriminatorsAK4 = cms.PSet(
# #    names=cms.vstring(
# #     'pfDeepFlavourJetTags:probb',
# #     'pfDeepFlavourJetTags:probbb',
# #     'pfDeepFlavourJetTags:problepb',
# #     'pfDeepFlavourJetTags:probc',
# #     'pfDeepFlavourJetTags:probuds',
# #     'pfDeepFlavourJetTags:probg')
# #     + pfParticleNetFromMiniAODAK4PuppiCentralJetTagsAll
# #     + pfParticleNetFromMiniAODAK4PuppiForwardJetTagsAll
# #     + pfUnifiedParticleTransformerAK4JetTagsAll
# #   )
# # 
# #   process = puppiAK4METReclusterFromMiniAOD(process, runOnMC=True, useExistingWeights=False, btagDiscriminatorsAK4=btagDiscriminatorsAK4)
#   ## end for puppi tune v18
#   
#   ## for any puppi
# # #   process = customize_process_and_associate(process, isMC, useCHSJets = False)


  ## btv custom to add PF candidates constituents of jet
  ## jet PF / GEN candidates, then the propagation of GEN muons and candidates to ECAL / MB2.
  ## The order matters: the two propagation customisations use the tables created by the BTV one.
  process = BTVCustomNanoAODStaus(process, isMC)
  process = customTrajPropagation(process, isMC, isCosmics)
  process = customPFTrajPropagation(process, isMC)
  
  ## jet constituents taken from the CHS jets
  process.finalJetsAK4Constituents.src = cms.InputTag("finalJets")
  process.customAK4ConstituentsTable.jets = cms.InputTag("finalJets")
  
  ## add info on dilepton vertices, to study material interaction
  process = addDileptonVertices(process, isMC)

  ## boosted taus: drop their tables and tighten the selection
  process.boostedTauTablesTask = cms.Task()
  process.boostedTauMCTask = cms.Task()
  process.finalBoostedTaus.cut = cms.string("pt > 25 && tauID(\'decayModeFindingNewDMs\') && (tauID(\'byVVLooseIsolationMVArun2DBoldDMwLT\') || tauID(\'byVVLooseIsolationMVArun2DBnewDMwLT\'))")
  
  return process
