/** Hard-wired numbers defining the surfaces on which the crystal front faces lie. */
// https://github.com/cms-sw/cmssw/blob/6cad17bc389ac53d9b2193d99f5a76713a7a99f4/RecoEgamma/EgammaPhotonAlgos/src/ConversionTrackEcalImpactPoint.cc#L73-L82
constexpr float ecal_barrelRadius = 129.f;       // p81, p50, ECAL TDR
constexpr float ecal_barrelHalfLength = 270.9f;  // p81, p50, ECAL TDR
constexpr float ecal_endcapRadius = 171.1f;      // fig 3.26, p81, ECAL TDR
constexpr float ecal_endcapZ = 320.5f;           // fig 3.26, p81, ECAL TDR

constexpr float epsilon = 0.001;
