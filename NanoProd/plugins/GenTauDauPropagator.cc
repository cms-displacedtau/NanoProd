/*
 * Add propagated coords to GEN level pions, only if coming from a stau -> tau decay
 */

#include <memory>

#include <boost/filesystem.hpp>
#include <boost/math/constants/constants.hpp>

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
#include "DataFormats/Math/interface/deltaPhi.h" 

#include "TMath.h"

#include <iostream>
#include <fstream>
#include <cstring>


constexpr float epsilon = 0.001;
/** Hard-wired numbers defining the surfaces on which the crystal front faces lie. */
// https://github.com/cms-sw/cmssw/blob/6cad17bc389ac53d9b2193d99f5a76713a7a99f4/RecoEgamma/EgammaPhotonAlgos/src/ConversionTrackEcalImpactPoint.cc#L73-L82
constexpr float barrelRadius = 129.f;       // p81, p50, ECAL TDR
constexpr float barrelHalfLength = 270.9f;  // p81, p50, ECAL TDR
constexpr float endcapRadius = 171.1f;      // fig 3.26, p81, ECAL TDR
constexpr float endcapZ = 320.5f;           // fig 3.26, p81, ECAL TDR

// tmp from https://github.com/cms-sw/cmssw/blob/d229fece154f10d622a2d913cda332d6875bea27/SimG4CMS/Tracker/src/TkAccumulatingSensitiveDetector.cc#L48-L49
constexpr float trackerRadius = 120.f;     
constexpr float trackerZ = 300.f;          

// ECAL surface to which we want to propagate the trajectory
static BoundCylinder* initBarrel() {
  Surface::RotationType rot;  // unit rotation matrix

  return new Cylinder(
      barrelRadius,
      Surface::PositionType(0, 0, 0),
      rot,
      new SimpleCylinderBounds(barrelRadius - epsilon, barrelRadius + epsilon, -barrelHalfLength, barrelHalfLength));
}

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


class GenTauDauPropagator : public edm::stream::EDProducer<> {
public:
    explicit GenTauDauPropagator(const edm::ParameterSet&);
    ~GenTauDauPropagator(){};
    bool isStauAncestor(const reco::Candidate* particle);

private:

    ReferenceCountingPointer<BoundCylinder> theBarrel_;
    ReferenceCountingPointer<BoundDisk> thePositiveEndcap_;
    ReferenceCountingPointer<BoundDisk> theNegativeEndcap_;

    const BoundCylinder& barrel() const { return *theBarrel_; }
    const BoundDisk& diskPlus() const { return *thePositiveEndcap_; }
    const BoundDisk& diskMinus() const { return *theNegativeEndcap_; }

    void produce(edm::Event&, const edm::EventSetup&) override;

    const edm::EDGetTokenT<std::vector<reco::GenParticle>> genPartToken_;
    edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> const idealMagneticFieldRecordToken_;
};


GenTauDauPropagator::GenTauDauPropagator(const edm::ParameterSet& cfg)
    : 
      genPartToken_{consumes<std::vector<reco::GenParticle>>( cfg.getParameter<edm::InputTag>("src") )},
      idealMagneticFieldRecordToken_(esConsumes())
{  
    if (!theBarrel_){
      theBarrel_ = initBarrel();
      thePositiveEndcap_ = initPositiveEcalEndcap();
      theNegativeEndcap_ = initNegativeEcalEndcap();
    }  
 
    produces<edm::ValueMap<float>>("etaAtEcal"); 
    produces<edm::ValueMap<float>>("phiAtEcal"); 
}

void GenTauDauPropagator::produce(edm::Event& event, const edm::EventSetup& setup) {

    edm::Handle<std::vector<reco::GenParticle>> genParticles;
    event.getByToken(genPartToken_, genParticles);
   
    // Get magnetic field
    edm::ESHandle<MagneticField> bFieldHandle;
    bFieldHandle = setup.getHandle(idealMagneticFieldRecordToken_);
    const MagneticField* bField = bFieldHandle.product();

    // pay attention to choose the propagation direction: alongMomentum, oppositeToMomentum, anyDirection
    // see also TrackingTools/Producers/python/analyticalPropagatorESProducer_cff.py
    PropagatorWithMaterial forwardPropagatorECALpion_ (alongMomentum, 0.139 , bField, 6, false, -1, true); // 0.139 = pion mass

    const size_t genPart_size = genParticles->size();
    std::vector <Float_t> v_eta_ecal(genPart_size, -99);
    std::vector <Float_t> v_phi_ecal(genPart_size, -99);

    for(size_t igen = 0; igen < genParticles->size();igen++){
      const reco::GenParticle& genPion = genParticles->at(igen);
      int pdgId = genPion.pdgId();
      // only proceed with the propagation if we have a pion and with minimum pT 
      if (abs(pdgId) != 211 || genPion.pt() < 1) {
        v_eta_ecal.at(igen) = -59;
        v_phi_ecal.at(igen) = -59;
        continue;
      }  

      const reco::Candidate * motherInPrunedCollection = genPion.mother(0) ;
      if (motherInPrunedCollection == nullptr || !isStauAncestor(motherInPrunedCollection)) {
          continue; // not from a stau -> tau decay, so leave default -99
      }


      // if production vertex is outside the tracker region, do not proceed with the propagation 
      math::XYZTLorentzVector p4 = genPion.p4();
      math::XYZPoint vertex = genPion.vertex();
      double vertex_radial_position = sqrt(vertex.x()*vertex.x() + vertex.y()*vertex.y());
      if (vertex_radial_position > trackerRadius || abs(vertex.z()) > trackerZ) {
        v_eta_ecal.at(igen) = -59;
        v_phi_ecal.at(igen) = -59;
        continue;
      }  

      GlobalPoint vtxPos(vertex.x(), vertex.y(), vertex.z()); 
      FreeTrajectoryState initialState(vtxPos,
                                       GlobalVector(p4.px(), p4.py(), p4.pz()),
                                       genPion.charge(), bField);
      
//           std::cout << "\n[Main] start prop for pt / eta = " << genPion.pt() << " / " << genPion.eta() << std::endl;
//           std::cout << "                    vx vy vz = " << vertex.x() << " " << vertex.y() << " " << vertex.z() << 
//                        "  radius = " << vertex_radial_position  << std::endl;

      // propagate to the ECAL surface
      // first try with the barrel, if not valid or not in the barrel propagate to the positive or negative endcap
      TrajectoryStateOnSurface genStateAtECAL_ = forwardPropagatorECALpion_.propagate(initialState, barrel());
      if (!genStateAtECAL_.isValid() || fabs(genStateAtECAL_.globalPosition().eta()) > 1.479f) {
        if (genPion.eta() > 0.) {
          genStateAtECAL_ = forwardPropagatorECALpion_.propagate(initialState, diskPlus());
        } else {
          genStateAtECAL_ = forwardPropagatorECALpion_.propagate(initialState, diskMinus());
        }
      }              
      if (genStateAtECAL_.isValid()) {
        float ecal_eta = genStateAtECAL_.globalPosition().eta();
        float ecal_phi = genStateAtECAL_.globalPosition().phi();
        float orig_phi = genPion.phi();
        
        v_eta_ecal[igen] = ecal_eta;
        v_phi_ecal[igen] = ecal_phi;
      }   
    } 

    // now save pion coordinates at ECAL surface
    std::unique_ptr<edm::ValueMap<float>> vm_eta(new edm::ValueMap<float>());
    edm::ValueMap<float>::Filler filler_eta(*vm_eta);
    filler_eta.insert(genParticles, v_eta_ecal.begin(), v_eta_ecal.end());
    filler_eta.fill();
    event.put(std::move(vm_eta), "etaAtEcal"); 

    std::unique_ptr<edm::ValueMap<float>> vm_phi(new edm::ValueMap<float>());
    edm::ValueMap<float>::Filler filler_phi(*vm_phi);
    filler_phi.insert(genParticles, v_phi_ecal.begin(), v_phi_ecal.end());
    filler_phi.fill();
    event.put(std::move(vm_phi), "phiAtEcal"); 
}

// -----------------------
bool GenTauDauPropagator::isStauAncestor(const reco::Candidate* particle) {
  if (particle == nullptr) return false;
  if (abs(particle->pdgId()) == 1000015 && particle->status() == 22) return true;
  for (size_t i = 0; i < particle->numberOfMothers(); i++) {
    if (isStauAncestor(particle->mother(i))) return true;
  }
  return false;
}

DEFINE_FWK_MODULE(GenTauDauPropagator);
