/*
 * For every pat::Muon, computes custom isolation values.
 * Track based isolation (sum of track pT in a cone with radius between minDeltaR < dR <= maxDeltaR):
 *    isoNewTk            : dR from eta/phi at the vertex, but counting only tracks that
 *                          could be propagated to the ECAL
 *    isoNewDR            : dR computed between muon and tracks both propagated to the ECAL surface
 *    isoNewDRDz0p2       : as isoNewDR, plus |dz(mu, trk)| < 0.2 cm
 *    isoNewDRDz0p2Dxy0p1 : as isoNewDRDz0p2, plus |dxy(trk, beamspot)| < 0.1 cm
 * Tracks are pre-selected with pT > minTrkPt, |dz(mu, trk)| < deltaZ, |dxy(trk, BS)| < deltaDxy.
 * All outputs are edm::ValueMap<float> keyed on the input muon collection.
 * Also, propagates the muon trajectory to ECAL surface and MB2.
 * Computes quantities used for cosmic rejection (see Brandi's studies), related to segments in the chambers matched to the muon:
 *   - sumSegX/Y/Z : SUM of the global positions of those segments (divide by nSeg for the average)
 *   - nSeg        : number of segments summed
 */


#include <memory>
#include <cmath>

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"

#include "TrackingTools/MaterialEffects/interface/PropagatorWithMaterial.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"

#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/GeometrySurface/interface/Cylinder.h"
#include "DataFormats/GeometrySurface/interface/BoundCylinder.h"
#include "DataFormats/GeometrySurface/interface/BoundDisk.h"
#include "DataFormats/GeometrySurface/interface/SimpleCylinderBounds.h"
#include "DataFormats/GeometrySurface/interface/SimpleDiskBounds.h"
#include "DataFormats/DTRecHit/interface/DTRecSegment4DCollection.h"
#include "DataFormats/CSCRecHit/interface/CSCSegmentCollection.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonDetId/interface/DTChamberId.h"
#include "DataFormats/MuonDetId/interface/CSCDetId.h"

#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "MuonAnalysis/MuonAssociators/interface/PropagateToMuonSetup.h"
#include "Geometry/CommonDetUnit/interface/GlobalTrackingGeometry.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"

#include "UtilsEcalSurface.h"


// ECAL surfaces
static BoundCylinder* initBarrel() {
  Surface::RotationType rot;  // unit rotation matrix

  return new Cylinder(
      ecal_barrelRadius,
      Surface::PositionType(0, 0, 0),
      rot,
      new SimpleCylinderBounds(ecal_barrelRadius - epsilon, ecal_barrelRadius + epsilon, -ecal_barrelHalfLength, ecal_barrelHalfLength));
}

static BoundDisk* initNegativeEcalEndcap() {
  Surface::RotationType rot;  // unit rotation matrix
  return new BoundDisk(Surface::PositionType(0, 0, -ecal_endcapZ), 
                       rot, 
                       new SimpleDiskBounds(0, ecal_endcapRadius, -epsilon, epsilon));
}      

static BoundDisk* initPositiveEcalEndcap() {
  Surface::RotationType rot;  // unit rotation matrix
  return new BoundDisk(Surface::PositionType(0, 0, ecal_endcapZ), 
                       rot, 
                       new SimpleDiskBounds(0, ecal_endcapRadius, -epsilon, epsilon));
}      


template<typename T>
void putValueMap(edm::Event& event,
                 const edm::Handle<std::vector<pat::Muon>>& src,
                 const std::vector<T>& values,
                 const std::string& label)
{
    auto vm = std::make_unique<edm::ValueMap<T>>();
    typename edm::ValueMap<T>::Filler filler(*vm);
    filler.insert(src, values.begin(), values.end());
    filler.fill();
    event.put(std::move(vm), label);
}

class DisplacedMuonIsolation : public edm::stream::EDProducer<> {
public:
    explicit DisplacedMuonIsolation(const edm::ParameterSet&);
    ~DisplacedMuonIsolation(){};

private:
    const edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> ttkToken_;

    static ReferenceCountingPointer<BoundCylinder> theBarrel_;
    static ReferenceCountingPointer<BoundDisk> thePositiveEndcap_;
    static ReferenceCountingPointer<BoundDisk> theNegativeEndcap_;

    static const BoundCylinder& barrel() { return *theBarrel_; }
    static const BoundDisk& diskPlus() { return *thePositiveEndcap_; }
    static const BoundDisk& diskMinus() { return *theNegativeEndcap_; }

    void produce(edm::Event&, const edm::EventSetup&) override;

    const edm::EDGetTokenT<std::vector<pat::Muon>> muonsToken_;
    const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
    const edm::EDGetTokenT<reco::BeamSpot> beamSpotToken_;
    edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> const idealMagneticFieldRecordToken_;
    const PropagateToMuonSetup st2propSetup_;
    const edm::ESGetToken<GlobalTrackingGeometry, GlobalTrackingGeometryRecord> trackingGeomToken_;
    edm::ESHandle<GlobalTrackingGeometry> geometry_;   

    edm::EDGetTokenT<DTRecSegment4DCollection>  dtSegmentToken_;
    edm::EDGetTokenT<CSCSegmentCollection>      cscSegmentToken_;

    // isolation cuts
    float theDiff_z_;
    float theDiff_r_;
    float theDR_Max_;  
    float theDR_Min_;  
    float thePt_Min_;

    struct MuonPropagationState {
      float eta_at_ecal = -99.f;
      float phi_at_ecal = -99.f;
      float eta_at_mb2 = -99.f;
      float phi_at_mb2 = -99.f;
      float x_at_mb2 = -9999.f;
      float y_at_mb2 = -9999.f;
      float z_at_mb2 = -9999.f;
      float px_at_mb2 = -9999.f;
      float py_at_mb2 = -9999.f;
      float pz_at_mb2 = -9999.f;
    };

    // segments in the chambers matched to the muon.
    struct MuonSegmentPosition {
      float sum_x = 0.f;
      float sum_y = 0.f;
      float sum_z = 0.f;
      int n_segments = 0;
    };

};


DisplacedMuonIsolation::DisplacedMuonIsolation(const edm::ParameterSet& cfg)
    : ttkToken_{esConsumes(edm::ESInputTag{"", "TransientTrackBuilder"})},
      muonsToken_{consumes<std::vector<pat::Muon>>( cfg.getParameter<edm::InputTag>("muons") )},
      tracksToken_{consumes<reco::TrackCollection>( cfg.getParameter<edm::InputTag>("tracksForIso") )},    
      beamSpotToken_{consumes<reco::BeamSpot>( cfg.getParameter<edm::InputTag>("beamSpot") )},
      idealMagneticFieldRecordToken_(esConsumes()),
      st2propSetup_(cfg.getParameter<edm::ParameterSet>("muPropagator2nd"), consumesCollector()),
      trackingGeomToken_(esConsumes<GlobalTrackingGeometry, GlobalTrackingGeometryRecord>()), 
      dtSegmentToken_{consumes<DTRecSegment4DCollection>(cfg.getParameter<edm::InputTag>("muons"))},
      cscSegmentToken_{consumes<CSCSegmentCollection>(cfg.getParameter<edm::InputTag>("muons"))},
      theDiff_z_( cfg.getUntrackedParameter<double>("deltaZ")),
      theDiff_r_( cfg.getUntrackedParameter<double>("deltaDxy")),
      theDR_Max_( cfg.getUntrackedParameter<double>("maxDeltaR")),
      theDR_Min_( cfg.getUntrackedParameter<double>("minDeltaR")),
      thePt_Min_( cfg.getUntrackedParameter<double>("minTrkPt"))
{  
    if (!theBarrel_){
      theBarrel_ = initBarrel();
      thePositiveEndcap_ = initPositiveEcalEndcap();
      theNegativeEndcap_ = initNegativeEcalEndcap();
    }  
 
    produces<edm::ValueMap<float>>("isoNewTk");
    produces<edm::ValueMap<float>>("isoNewDR"); 
    produces<edm::ValueMap<float>>("isoNewDRDz0p2");
    produces<edm::ValueMap<float>>("isoNewDRDz0p2Dxy0p1"); 
    produces<edm::ValueMap<float>>("etaAtEcal"); 
    produces<edm::ValueMap<float>>("phiAtEcal"); 
    produces<edm::ValueMap<float>>("etaAtMB2"); 
    produces<edm::ValueMap<float>>("phiAtMB2"); 
    produces<edm::ValueMap<float>>("xAtMB2"); 
    produces<edm::ValueMap<float>>("yAtMB2"); 
    produces<edm::ValueMap<float>>("zAtMB2"); 
    produces<edm::ValueMap<float>>("pxAtMB2"); 
    produces<edm::ValueMap<float>>("pyAtMB2"); 
    produces<edm::ValueMap<float>>("pzAtMB2"); 
    produces<edm::ValueMap<float>>("sumSegX"); 
    produces<edm::ValueMap<float>>("sumSegY"); 
    produces<edm::ValueMap<float>>("sumSegZ"); 
    produces<edm::ValueMap<float>>("nSeg"); 
}

void DisplacedMuonIsolation::produce(edm::Event& event, const edm::EventSetup& setup) {

    edm::Handle<std::vector<pat::Muon>> recoMuons;
    event.getByToken(muonsToken_, recoMuons);

    edm::Handle<reco::TrackCollection> isoTracks;
    event.getByToken(tracksToken_, isoTracks);
    if (!isoTracks.isValid()) return;

    edm::Handle<reco::BeamSpot> theBeamSpotHandle;
    event.getByToken(beamSpotToken_, theBeamSpotHandle);
    const reco::BeamSpot* theBeamSpot = theBeamSpotHandle.product();
    math::XYZPoint bsPosition(theBeamSpot->position());

    // Get magnetic field
    edm::ESHandle<MagneticField> bFieldHandle;
    bFieldHandle = setup.getHandle(idealMagneticFieldRecordToken_);
    const MagneticField* bField = bFieldHandle.product();

    // standard muon propagator 
    auto const st2prop = st2propSetup_.init(setup);
    geometry_ = setup.getHandle(trackingGeomToken_);

    edm::Handle<DTRecSegment4DCollection> dtSegmentsH;
    event.getByToken(dtSegmentToken_, dtSegmentsH);
    edm::Handle<CSCSegmentCollection> cscSegmentsH;
    event.getByToken(cscSegmentToken_, cscSegmentsH);

    // to define the custom isolation, the muon trajectory is propagated to the ECAL surface
    // and the pt those tracks whose traj, propagated to the ECAL surface, is within a dR cone from the 
    // muon one is summed.
    // so here we define the various propagators that we need:
    // arguments are (direction, mass, field, maxDPhi, useRungeKutta, ptMin, useOldAnalPropLogic)
    //  - muon hypothesis for the muon itself
    //  - pion hypothesis for the isolation tracks, with maxDPhi = 6 (default 1.6) so that low-pT tracks
    //    that curl a lot are still propagated
    //  - same, with Runge-Kutta stepping (slower), used as fallback when the analytic propagation fails
    PropagatorWithMaterial forwardPropagatorECAL(alongMomentum, 0.1057, bField); // muon mass
    PropagatorWithMaterial forwardPropagatorECALpion(alongMomentum, 0.139 , bField, 6, false, -1, true);  // pion mass, larger deltaPhi allowed
    PropagatorWithMaterial forwardPropagatorECALpionRK(alongMomentum, 0.139 , bField, 6, true, -1, true); // pion mass

    const TransientTrackBuilder* theTTBuilder = &setup.getData(ttkToken_);
    
    const size_t muons_size = recoMuons->size();
    std::vector <Float_t> v_iso0(muons_size, -99);
    std::vector <Float_t> v_iso1(muons_size, -99);
    std::vector <Float_t> v_iso2(muons_size, -99);
    std::vector <Float_t> v_iso3(muons_size, -99);
    std::vector <Float_t> v_eta_ecal(muons_size, -99);
    std::vector <Float_t> v_phi_ecal(muons_size, -99);
    std::vector <Float_t> v_eta_mb2(muons_size, -99);
    std::vector <Float_t> v_phi_mb2(muons_size, -99);
    std::vector <Float_t> v_x_mb2(muons_size, -9999);
    std::vector <Float_t> v_y_mb2(muons_size, -9999);
    std::vector <Float_t> v_z_mb2(muons_size, -9999);
    std::vector <Float_t> v_px_mb2(muons_size, -9999);
    std::vector <Float_t> v_py_mb2(muons_size, -9999);
    std::vector <Float_t> v_pz_mb2(muons_size, -9999);
    std::vector <Float_t> v_seg_x(muons_size, -9999);
    std::vector <Float_t> v_seg_y(muons_size, -9999);
    std::vector <Float_t> v_seg_z(muons_size, -9999);
    std::vector <Float_t> v_n_seg(muons_size, -9999);
    
    float my_iso_newTk = -99.;
    float my_iso_newDR = -99;
    float my_iso_newDR_dz0p2 = -99;
    float my_iso_newDR_dz0p2_dxy0p1 = -99;
    
    // loop on the muons   
    reco::TrackRef muonTrack;
    for(size_t muIndex = 0; muIndex < muons_size; ++muIndex)
    {
      const pat::Muon& mu = (*recoMuons)[muIndex];      
      MuonPropagationState muState;
      MuonSegmentPosition muSegPos;

      // segments in the chambers matched to this muon
      // can be improved: this takes ALL segments in the matched chamber, not only the ones matched to
      // the muon (chamberMatch.segmentMatches), so segments from other particles or noise in
      // the same chamber are included too.
      if (mu.isMatchesValid()) {
        for (const auto& chamberMatch : mu.matches()) {
          if (chamberMatch.segmentMatches.empty()) continue;

          // first look at DT chambers 
          if (chamberMatch.detector() == MuonSubdetId::DT && dtSegmentsH.isValid()) {
            DTChamberId matchChamber(chamberMatch.id.rawId());
            for (auto seg = dtSegmentsH->begin(); seg != dtSegmentsH->end(); ++seg) {
              DTChamberId segChamber(seg->geographicalId().rawId());
              
              if (segChamber == matchChamber) {
                const DetId seg_id = seg->geographicalId();
                const GeomDet* det = geometry_->idToDet(seg_id);
                if (!det) continue;
                const GlobalPoint gpos = det->surface().toGlobal(seg->localPosition());
                // std::cout << " DT segment: gpos x/y/z "
                //           << gpos.x() << " / " << gpos.y() << " / " << gpos.z()
                //           << std::endl;
                muSegPos.sum_x      += gpos.x();
                muSegPos.sum_y      += gpos.y();
                muSegPos.sum_z      += gpos.z();
                muSegPos.n_segments += 1;
              }
            }
          }

          // first look at CSC chambers 
          else if (chamberMatch.detector() == MuonSubdetId::CSC && cscSegmentsH.isValid()) {
            CSCDetId matchChamber(chamberMatch.id.rawId());
            for (auto seg = cscSegmentsH->begin(); seg != cscSegmentsH->end(); ++seg) {
              CSCDetId segChamber(seg->geographicalId().rawId());

              if (segChamber == matchChamber) {
                const DetId seg_id = seg->geographicalId();
                const GeomDet* det = geometry_->idToDet(seg_id);
                if (!det) continue;
                const GlobalPoint gpos = det->surface().toGlobal(seg->localPosition());
                //  std::cout << " CSC segment: gpos x / y / z "
                //            << gpos.x() << " / " << gpos.y() << " / " << gpos.z()
                //            << std::endl;
                muSegPos.sum_x     += gpos.x();
                muSegPos.sum_y     += gpos.y();
                muSegPos.sum_z     += gpos.z();
                muSegPos.n_segments += 1;
              }  
            }
          }
        } // end loop on chamberMatches
      } // end if isMatchesValid
      
      // reset iso variable for this muon
      // NOTE: they are set to 0, so a muon whose ECAL propagation fails gets iso = 0
      my_iso_newTk = 0;
      my_iso_newDR = 0;
      my_iso_newDR_dz0p2 = 0;
      my_iso_newDR_dz0p2_dxy0p1 = 0;

      // project muon traj at MB2 surface
      TrajectoryStateOnSurface stateAtMB2 = st2prop.extrapolate(mu);
      if (stateAtMB2.isValid()){
        muState.eta_at_mb2 = stateAtMB2.globalPosition().eta();
        muState.phi_at_mb2 = stateAtMB2.globalPosition().phi();
        muState.x_at_mb2  = stateAtMB2.globalPosition().x();
        muState.y_at_mb2  = stateAtMB2.globalPosition().y();
        muState.z_at_mb2  = stateAtMB2.globalPosition().z();
        muState.px_at_mb2 = stateAtMB2.globalMomentum().x();
        muState.py_at_mb2 = stateAtMB2.globalMomentum().y();
        muState.pz_at_mb2 = stateAtMB2.globalMomentum().z();
      }
      
      // project muon traj at ECAL surface
      bool noTrack = false;
      if (mu.isGlobalMuon()) muonTrack = mu.globalTrack(); 
      else if (mu.isStandAloneMuon()) muonTrack = mu.standAloneMuon(); 
      else if (mu.isTrackerMuon()) muonTrack = mu.innerTrack(); 
      else noTrack = true;
      
      if (!noTrack ){
        reco::TransientTrack muTransientTrack = theTTBuilder->build(muonTrack);      
        if (muTransientTrack.isValid()) {
          FreeTrajectoryState innerMuTSOS = muTransientTrack.initialFreeState();
          // propagate to the ECAL barrel; if that fails or has eta in endcap, use the endcap disk on the muon's side
          TrajectoryStateOnSurface stateAtECAL_ = forwardPropagatorECAL.propagate(innerMuTSOS, barrel());
          if (!stateAtECAL_.isValid() || (std::abs(stateAtECAL_.globalPosition().eta()) > 1.479f)) {
             if (mu.eta() > 0.) {
               stateAtECAL_ = forwardPropagatorECAL.propagate(innerMuTSOS, diskPlus());
             } else {
               stateAtECAL_ = forwardPropagatorECAL.propagate(innerMuTSOS, diskMinus());
             }
          }
          if (stateAtECAL_.isValid()) {  
            muState.eta_at_ecal = stateAtECAL_.globalPosition().eta();
            muState.phi_at_ecal = stateAtECAL_.globalPosition().phi();  
          
            // loop on tracks to build the isolation
            for (const auto& itrack : *isoTracks) {
            
              // track selection for iso computation
              if (itrack.pt() < thePt_Min_) 
                continue;

              float trk_dxy = std::abs(itrack.dxy(bsPosition));
              if (std::abs(mu.vz() - itrack.vz()) > theDiff_z_ || trk_dxy > theDiff_r_)
                continue;
      
              // project track to ECAL
              // first try barrel, then endcap, then try again barrel with RK option if previous ones fail
              const reco::TransientTrack trkTransientTrack(itrack, bField);
              if (!trkTransientTrack.isValid()) continue;
              FreeTrajectoryState trackTSOS = trkTransientTrack.initialFreeState();
              TrajectoryStateOnSurface trkStateAtECAL_ = forwardPropagatorECALpion.propagate(trackTSOS, barrel());
              if (!trkStateAtECAL_.isValid() || (std::abs(trkStateAtECAL_.globalPosition().eta()) > 1.479f)) {
                if (itrack.eta() > 0.) {
                  trkStateAtECAL_ = forwardPropagatorECALpion.propagate(trackTSOS, diskPlus());
                } else {
                  trkStateAtECAL_ = forwardPropagatorECALpion.propagate(trackTSOS, diskMinus());
                }
              }  
              if (!trkStateAtECAL_.isValid()) {
                trkStateAtECAL_ = forwardPropagatorECALpionRK.propagate(trackTSOS, barrel());
                if (!trkStateAtECAL_.isValid()){
                  continue;
                }
              }  
              float trk_eta_ecal_ = trkStateAtECAL_.globalPosition().eta();
              float trk_phi_ecal_ = trkStateAtECAL_.globalPosition().phi();      
              
              // first compute isolation using only tracks that are propagated to ECAL 
              // still using standard coords
              float dr_tmp = deltaR(mu.eta(), mu.phi(), itrack.eta(), itrack.phi());
              if ( dr_tmp <= theDR_Max_ && dr_tmp > theDR_Min_)
                my_iso_newTk += itrack.pt();
              
              // then compute isolation using propagated info 
              float dr_at_ecal = deltaR(muState.eta_at_ecal, muState.phi_at_ecal, trk_eta_ecal_, trk_phi_ecal_);
              if ( dr_at_ecal <= theDR_Max_ && dr_at_ecal > theDR_Min_){
                my_iso_newDR += itrack.pt();
                
                if ( std::abs(mu.vz() - itrack.vz()) < 0.2){
                  my_iso_newDR_dz0p2 += itrack.pt();
                  if ( trk_dxy < 0.1)
                    my_iso_newDR_dz0p2_dxy0p1 += itrack.pt();
                }    
              }      

            } // end loop on tracks
          } // end if muon prop is valid
        } // end if mu tt is valid 
      } // end if mu has a track      
      
      v_iso0[muIndex] = my_iso_newTk;
      v_iso1[muIndex] = my_iso_newDR;
      v_iso2[muIndex] = my_iso_newDR_dz0p2;
      v_iso3[muIndex] = my_iso_newDR_dz0p2_dxy0p1;
      v_eta_ecal[muIndex] = muState.eta_at_ecal;
      v_phi_ecal[muIndex] = muState.phi_at_ecal;
      v_eta_mb2[muIndex]  = muState.eta_at_mb2;
      v_phi_mb2[muIndex]  = muState.phi_at_mb2;
      v_x_mb2[muIndex]    = muState.x_at_mb2;
      v_y_mb2[muIndex]    = muState.y_at_mb2;
      v_z_mb2[muIndex]    = muState.z_at_mb2;
      v_px_mb2[muIndex]   = muState.px_at_mb2;
      v_py_mb2[muIndex]   = muState.py_at_mb2;
      v_pz_mb2[muIndex]   = muState.pz_at_mb2;
      v_seg_x[muIndex]    = muSegPos.sum_x;
      v_seg_y[muIndex]    = muSegPos.sum_y;
      v_seg_z[muIndex]    = muSegPos.sum_z;
      v_n_seg[muIndex]    = muSegPos.n_segments;
    } // end loop on muons 

    putValueMap(event, recoMuons, v_iso0, "isoNewTk");
    putValueMap(event, recoMuons, v_iso1, "isoNewDR");
    putValueMap(event, recoMuons, v_iso2, "isoNewDRDz0p2");
    putValueMap(event, recoMuons, v_iso3, "isoNewDRDz0p2Dxy0p1");
    
    putValueMap(event, recoMuons, v_eta_ecal, "etaAtEcal");
    putValueMap(event, recoMuons, v_phi_ecal, "phiAtEcal");
    
    putValueMap(event, recoMuons, v_eta_mb2, "etaAtMB2");
    putValueMap(event, recoMuons, v_phi_mb2, "phiAtMB2");
    putValueMap(event, recoMuons, v_x_mb2, "xAtMB2");
    putValueMap(event, recoMuons, v_y_mb2, "yAtMB2");
    putValueMap(event, recoMuons, v_z_mb2, "zAtMB2");
    putValueMap(event, recoMuons, v_px_mb2, "pxAtMB2");
    putValueMap(event, recoMuons, v_py_mb2, "pyAtMB2");
    putValueMap(event, recoMuons, v_pz_mb2, "pzAtMB2");

    putValueMap(event, recoMuons, v_seg_x, "sumSegX");
    putValueMap(event, recoMuons, v_seg_y, "sumSegY");
    putValueMap(event, recoMuons, v_seg_z, "sumSegZ");
    putValueMap(event, recoMuons, v_n_seg, "nSeg");
}

ReferenceCountingPointer<BoundCylinder> DisplacedMuonIsolation::theBarrel_ = nullptr;
ReferenceCountingPointer<BoundDisk> DisplacedMuonIsolation::thePositiveEndcap_ = nullptr;
ReferenceCountingPointer<BoundDisk> DisplacedMuonIsolation::theNegativeEndcap_ = nullptr;

DEFINE_FWK_MODULE(DisplacedMuonIsolation);