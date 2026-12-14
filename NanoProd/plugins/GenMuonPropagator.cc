/*
 * Add propagated coords to GEN level muons.
 * The propagated coordinates are saved as edm::ValueMap<float> keyed on the input genParticle collection, so
 * downstream modules (e.g. NanoAOD table producers) can attach them to the GEN muons.
 * Muon trajectories are propagated to:
 *   1. ECAL surface (barrel cylinder or endcap disks) [etaAtEcal, phiAtEcal]
 *   2. MB2: Muon station 2, using standard PropagateToMuonSetup helper [propEtaAtMB2, propPhiAtMB2]
 *   3. MB2: Muon station 2  using an explicit cylinder at r = 523.854 cm and an 
             "along"/"opposite" propagator chosen to handle cosmics coming from outside CMS
 *          [etaAtMB2, phiAtMB2, {x,y,z}AtMB2, {px,py,pz}AtMB2]
 *
 * The isCosmics flag only changes which propagator is used.
 */

#include <memory>

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"

#include "DataFormats/PatCandidates/interface/Muon.h"
#include "TrackingTools/MaterialEffects/interface/PropagatorWithMaterial.h"

#include "DataFormats/GeometrySurface/interface/Cylinder.h"
#include "DataFormats/GeometrySurface/interface/BoundCylinder.h"
#include "DataFormats/GeometrySurface/interface/BoundDisk.h"
#include "DataFormats/GeometrySurface/interface/SimpleCylinderBounds.h"
#include "DataFormats/GeometrySurface/interface/SimpleDiskBounds.h"

#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "MuonAnalysis/MuonAssociators/interface/PropagateToMuonSetup.h"

typedef std::pair<TrajectoryStateOnSurface, double> TsosPath;

constexpr float epsilon = 0.001;
/** Hard-wired numbers defining the surfaces on which the crystal front faces lie. */
// https://github.com/cms-sw/cmssw/blob/6cad17bc389ac53d9b2193d99f5a76713a7a99f4/RecoEgamma/EgammaPhotonAlgos/src/ConversionTrackEcalImpactPoint.cc#L73-L82
constexpr float barrelRadius = 129.f;       // p81, p50, ECAL TDR
constexpr float barrelHalfLength = 270.9f;  // p81, p50, ECAL TDR
constexpr float endcapRadius = 171.1f;      // fig 3.26, p81, ECAL TDR
constexpr float endcapZ = 320.5f;           // fig 3.26, p81, ECAL TDR


// ECAL barrel surface: cylinder of radius barrelRadius centred on the origin, bounded in z to [-barrelHalfLength, +barrelHalfLength].
static BoundCylinder* initBarrel() {
  Surface::RotationType rot;  // unit rotation matrix

  return new Cylinder(
      barrelRadius,
      Surface::PositionType(0, 0, 0),
      rot,
      new SimpleCylinderBounds(barrelRadius - epsilon, barrelRadius + epsilon, -barrelHalfLength, barrelHalfLength));
}

// ECAL endcap disks
static BoundDisk* initNegativeEcalEndcap() {
  Surface::RotationType rot;  // unit rotation matrix
  return new BoundDisk(Surface::PositionType(0, 0, -endcapZ), 
                       rot, 
                       new SimpleDiskBounds(0, endcapRadius, -epsilon, epsilon));
}      
static BoundDisk* initPositiveEcalEndcap() {
  Surface::RotationType rot;  // unit rotation matrix
  return new BoundDisk(Surface::PositionType(0, 0, endcapZ), 
                       rot, 
                       new SimpleDiskBounds(0, endcapRadius, -epsilon, epsilon));
}      


template<typename T>
void putValueMap(edm::Event& event,
                 const edm::Handle<std::vector<reco::GenParticle>>& src,
                 const std::vector<T>& values,
                 const std::string& label)
{
    auto vm = std::make_unique<edm::ValueMap<T>>();
    typename edm::ValueMap<T>::Filler filler(*vm);
    filler.insert(src, values.begin(), values.end());
    filler.fill();
    event.put(std::move(vm), label);
}


class GenMuonPropagator : public edm::stream::EDProducer<> {
public:
    explicit GenMuonPropagator(const edm::ParameterSet&);
    ~GenMuonPropagator(){};

private:

    static ReferenceCountingPointer<BoundCylinder> theBarrel_;
    static ReferenceCountingPointer<BoundDisk> thePositiveEndcap_;
    static ReferenceCountingPointer<BoundDisk> theNegativeEndcap_;

    static const BoundCylinder& barrel() { return *theBarrel_; }
    static const BoundDisk& diskPlus() { return *thePositiveEndcap_; }
    static const BoundDisk& diskMinus() { return *theNegativeEndcap_; }

    void produce(edm::Event&, const edm::EventSetup&) override;

    const edm::EDGetTokenT<std::vector<reco::GenParticle>> genPartToken_;
    // Standard muon-station propagation helper (cfg PSet "genMuPropagator2nd"), configured to extrapolate to the 2nd muon station.
    const PropagateToMuonSetup genSt2propSetup_;
    // Propagators used for the explicit MB2-cylinder extrapolation: "along" follows the momentum direction, "opposite" goes against it.
    edm::ESGetToken<Propagator, TrackingComponentsRecord> propAlongToken_;
    edm::ESGetToken<Propagator, TrackingComponentsRecord> propOppositeToken_;
    bool isCosmics_;

    edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> const idealMagneticFieldRecordToken_;
};


GenMuonPropagator::GenMuonPropagator(const edm::ParameterSet& cfg)
    : 
      genPartToken_{consumes<std::vector<reco::GenParticle>>( cfg.getParameter<edm::InputTag>("src") )},
      genSt2propSetup_(cfg.getParameter<edm::ParameterSet>("genMuPropagator2nd"), consumesCollector()),
      propAlongToken_{esConsumes<Propagator, TrackingComponentsRecord>(cfg.getParameter<edm::ESInputTag>("propagatorAlong"))},
      propOppositeToken_{esConsumes<Propagator, TrackingComponentsRecord>(cfg.getParameter<edm::ESInputTag>("propagatorOpposite"))},
      isCosmics_(cfg.getParameter<bool>("isCosmics")),
      idealMagneticFieldRecordToken_(esConsumes())
{  
    if (!theBarrel_){
      theBarrel_ = initBarrel();
      thePositiveEndcap_ = initPositiveEcalEndcap();
      theNegativeEndcap_ = initNegativeEcalEndcap();
    }  
 
    produces<edm::ValueMap<float>>("etaAtEcal"); 
    produces<edm::ValueMap<float>>("phiAtEcal");
    // state on the MB2 cylinder (along/opposite propagator)
    produces<edm::ValueMap<float>>("etaAtMB2"); 
    produces<edm::ValueMap<float>>("phiAtMB2"); 
    produces<edm::ValueMap<float>>("xAtMB2"); 
    produces<edm::ValueMap<float>>("yAtMB2"); 
    produces<edm::ValueMap<float>>("zAtMB2"); 
    produces<edm::ValueMap<float>>("pxAtMB2"); 
    produces<edm::ValueMap<float>>("pyAtMB2"); 
    produces<edm::ValueMap<float>>("pzAtMB2"); 
    // position at MB2 from the standard PropagateToMuon helper
    produces<edm::ValueMap<float>>("propEtaAtMB2"); 
    produces<edm::ValueMap<float>>("propPhiAtMB2"); 
    // starting point (GEN vertex) of the muon, useful to study cosmics
    produces<edm::ValueMap<float>>("initr"); 
    produces<edm::ValueMap<float>>("initz"); 
}

void GenMuonPropagator::produce(edm::Event& event, const edm::EventSetup& setup) {

    edm::Handle<std::vector<reco::GenParticle>> genParticles;
    event.getByToken(genPartToken_, genParticles);

    // Get magnetic field
    edm::ESHandle<MagneticField> bFieldHandle;
    bFieldHandle = setup.getHandle(idealMagneticFieldRecordToken_);
    const MagneticField* bField = bFieldHandle.product();
    
    // propagator to the ECAL: follows the momentum direction, includes material effects,
    // assumes the muon mass (0.1057 GeV).
    PropagatorWithMaterial forwardPropagatorECAL(alongMomentum, 0.1057, bField);
    // Per-event setup of the MB2 helper and along/opposite propagators
    auto const genSt2prop = genSt2propSetup_.init(setup);
    auto const& propagatorAlong = setup.getData(propAlongToken_);
    auto const& propagatorOpposite = setup.getData(propOppositeToken_);

    // one output entry per genParticle (ValueMaps must cover the whole collection),
    // initialised to dummy values and only status-1 muons get overwritten below.
    const size_t genPart_size = genParticles->size();
    std::vector <Float_t> v_eta_ecal(genPart_size, -99);
    std::vector <Float_t> v_phi_ecal(genPart_size, -99);
    std::vector <Float_t> v_eta_mb2(genPart_size, -99);
    std::vector <Float_t> v_phi_mb2(genPart_size, -99);
    std::vector <Float_t> v_x_mb2(genPart_size, -9999);
    std::vector <Float_t> v_y_mb2(genPart_size, -9999);
    std::vector <Float_t> v_z_mb2(genPart_size, -9999);
    std::vector <Float_t> v_px_mb2(genPart_size, -99);
    std::vector <Float_t> v_py_mb2(genPart_size, -99);
    std::vector <Float_t> v_pz_mb2(genPart_size, -99);
    std::vector <Float_t> v_prop_eta_mb2(genPart_size, -99);
    std::vector <Float_t> v_prop_phi_mb2(genPart_size, -99);
    std::vector <Float_t> v_init_r(genPart_size, -99);
    std::vector <Float_t> v_init_z(genPart_size, -99);

    
    // for the alternative way to propagate to MB2
    // Target: a cylinder of radius radius_cyl (cm) centred on the beam axis.
    // Cylinder::build makes an unbounded cylinder, so z_cyl does NOT limit the target
    // surface; it is only used below to decide whether the start point is inside the volume.
    const Surface::RotationType dummyRot;
    // find back where I took these numbers from
    float radius_cyl = 523.854; // should be the average MB2 radius 
    float z_cyl = 659; 
    Cylinder::CylinderPointer theTargetCylinder =
      Cylinder::build(Surface::PositionType(0., 0., 0.), dummyRot, radius_cyl);

    for (size_t jgen = 0; jgen < genPart_size; jgen++) {
      
      const reco::GenParticle& genMu = genParticles->at(jgen);
      int pdgId = genMu.pdgId();
      int status = genMu.status();
      if (abs(pdgId) != 13 || status != 1) continue;
  
      // initial state of the muon
      math::XYZTLorentzVector p4 = genMu.p4();
      math::XYZPoint vertex = genMu.vertex();
      GlobalPoint vtxPos(vertex.x(), vertex.y(), vertex.z()); 
      FreeTrajectoryState initialState(vtxPos,
                                       GlobalVector(p4.px(), p4.py(), p4.pz()),
                                       genMu.charge(), bField);
      
      // propagate to ECAL surface: try barrel, if not valid try the appropriate endcap disk 
      TrajectoryStateOnSurface genStateAtECAL_ = forwardPropagatorECAL.propagate(initialState, barrel());
      if (!genStateAtECAL_.isValid() || fabs(genStateAtECAL_.globalPosition().eta()) > 1.479f) {
        if (genMu.eta() > 0.) {
          genStateAtECAL_ = forwardPropagatorECAL.propagate(initialState, diskPlus());
        } else {
          genStateAtECAL_ = forwardPropagatorECAL.propagate(initialState, diskMinus());
        }
      }              
      if (genStateAtECAL_.isValid()) {
        v_eta_ecal[jgen] = genStateAtECAL_.globalPosition().eta();
        v_phi_ecal[jgen] = genStateAtECAL_.globalPosition().phi();      
      }

      // propagate to MB2: using predefined propagator 
      // assumes the muon comes from the inner detector going outwards,
      // so it is not expected to work well for cosmics entering from outside
      TrajectoryStateOnSurface genStateAtMB2 = genSt2prop.extrapolate(initialState);
      if (genStateAtMB2.isValid()){
        v_prop_eta_mb2[jgen] = genStateAtMB2.globalPosition().eta();
        v_prop_phi_mb2[jgen] = genStateAtMB2.globalPosition().phi(); 
      }
      
      // alternative way to propagate to MB2
      v_init_r[jgen] = initialState.position().perp();
      v_init_z[jgen] = initialState.position().z(); 
  
      bool isExternalToSurface = 
        initialState.position().perp() > radius_cyl || initialState.position().z() <= -z_cyl || initialState.position().z() >= z_cyl;
      bool isPointingTwrOrigin = 
        initialState.momentum().dot(GlobalVector(initialState.position().x(), initialState.position().y(), initialState.position().z())) < 0  ;
      
      const Propagator* selectedPropagator = ((isExternalToSurface == isPointingTwrOrigin) || !isCosmics_ ) ? 
          &propagatorAlong : &propagatorOpposite ;
      TsosPath tsosPath = selectedPropagator->propagateWithPath(initialState, *theTargetCylinder);
      if (!tsosPath.first.isValid()) {
//         std::cout << "not valid alternative prop" << std::endl;
//           return false;
      }
      else{
          v_eta_mb2[jgen] = tsosPath.first.globalPosition().eta();
          v_phi_mb2[jgen] = tsosPath.first.globalPosition().phi(); 
          v_x_mb2[jgen] = tsosPath.first.globalPosition().x();
          v_y_mb2[jgen] = tsosPath.first.globalPosition().y(); 
          v_z_mb2[jgen] = tsosPath.first.globalPosition().z(); 
          v_px_mb2[jgen] = tsosPath.first.globalMomentum().x();
          v_py_mb2[jgen] = tsosPath.first.globalMomentum().y(); 
          v_pz_mb2[jgen] = tsosPath.first.globalMomentum().z(); 
      }
//       if (checkFinalZ) {
//           bool withinZRange = tsosPath.first.globalPosition().z() >= minZ &&
//                               tsosPath.first.globalPosition().z() <= maxZ;
//           return withinZRange;
//       }
    } // end loop on GenPart
    
    // now save muon coordinates at ECAL surface
    putValueMap(event, genParticles, v_eta_ecal, "etaAtEcal");
    putValueMap(event, genParticles, v_phi_ecal, "phiAtEcal");
    // now save muon coordinates at MB2 surface
    putValueMap(event, genParticles, v_eta_mb2, "etaAtMB2");
    putValueMap(event, genParticles, v_phi_mb2, "phiAtMB2");
    putValueMap(event, genParticles, v_x_mb2, "xAtMB2");
    putValueMap(event, genParticles, v_y_mb2, "yAtMB2");
    putValueMap(event, genParticles, v_z_mb2, "zAtMB2");
    putValueMap(event, genParticles, v_px_mb2, "pxAtMB2");
    putValueMap(event, genParticles, v_py_mb2, "pyAtMB2");
    putValueMap(event, genParticles, v_pz_mb2, "pzAtMB2");

    putValueMap(event, genParticles, v_prop_eta_mb2, "propEtaAtMB2");
    putValueMap(event, genParticles, v_prop_phi_mb2, "propPhiAtMB2");
    putValueMap(event, genParticles, v_init_r, "initr");
    putValueMap(event, genParticles, v_init_z, "initz");
}

// -----------------------

ReferenceCountingPointer<BoundCylinder> GenMuonPropagator::theBarrel_ = nullptr;
ReferenceCountingPointer<BoundDisk> GenMuonPropagator::thePositiveEndcap_ = nullptr;
ReferenceCountingPointer<BoundDisk> GenMuonPropagator::theNegativeEndcap_ = nullptr;

DEFINE_FWK_MODULE(GenMuonPropagator);
