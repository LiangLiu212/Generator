//____________________________________________________________________________
/*!

  \class    genie::INCLNucleus

  \brief    INCLXX nuclear model. Implements the NuclearModelI 
  interface.

  \ref      

  \author   Liang Liu, (liangliu@fnal.gov)

  \created  Oct. 2024

  \cpright  Copyright (c) 2003-2024, The GENIE Collaboration
  For the full text of the license visit http://copyright.genie-mc.org

*/
//____________________________________________________________________________

#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_INCL_ENABLED__

#include <cassert>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <iostream>

#include <TSystem.h>
#include <TNtupleD.h>
#include <TTree.h>
// GENIE headers
#include "Framework/Messenger/Messenger.h"
#include "Physics/NuclearState/INCLNucleus.h"
#include "Framework/Numerical/Spline.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/Numerical/RandomGen.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGUtils.h"

// INCL headers
#include "G4INCLNuclearMassTable.hh"
#include "G4INCLGlobalInfo.hh"
#include "G4INCLPauliBlocking.hh"
#include "G4INCLCrossSections.hh"
#include "G4INCLPhaseSpaceGenerator.hh"
#include "G4INCLLogger.hh"
#include "G4INCLGlobals.hh"
#include "G4INCLNuclearDensityFactory.hh"
#include "G4INCLINuclearPotential.hh"
#include "G4INCLCoulombDistortion.hh"
#include "G4INCLIntersection.hh"
#include "G4INCLBinaryCollisionAvatar.hh"
#include "G4INCLCascadeAction.hh"
#include "G4INCLAvatarDumpAction.hh"
#include <cstring> 
#include <cstdlib>
#include <numeric>
#include "G4INCLPbarAtrestEntryChannel.hh"

#include "G4INCLGeant4Compat.hh"
#include "G4INCLCascade.hh"

#include "G4INCLClustering.hh"
#include "G4INCLParticle.hh"
#include "G4INCLIAvatar.hh"
#include "G4INCLIPropagationModel.hh"
#include "G4INCLNucleus.hh"
#include "G4INCLStandardPropagationModel.hh"
#include "G4INCLRandom.hh"
#include "G4INCLRanecu.hh"
#include "G4INCLFinalState.hh"
#include "G4INCLParticleTable.hh"
#include "G4INCLKinematicsUtils.hh"

// For configuration
#include "G4INCLConfig.hh"

// INCL++
#include "G4INCLConfigEnums.hh"

// Pauli blockers (installed directly, see installPauliBlocker)
#include "G4INCLPauliStrictStandard.hh"
#include "G4INCLPauliStandard.hh"
#include "G4INCLPauliStrict.hh"
#include "G4INCLPauliGlobal.hh"
#include "G4INCLCDPP.hh"
#ifdef __GENIE_INCL_STANDALONE_ENABLED__
// INCL++ standalone has its own random generator, seeded from the GENIE seed (seedStandaloneRandom)
#include <TRandom3.h>
#else
// The Geant4 services the INCL++ inside Geant4 uses (particle and ion tables, random engine,
// data sets)
#include "G4LeptonConstructor.hh"
#include "G4MesonConstructor.hh"
#include "G4BaryonConstructor.hh"
#include "G4BosonConstructor.hh"
#include "G4IonConstructor.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4ParticleTable.hh"
#include "G4GenericIon.hh"
#include "G4EnvironmentUtils.hh"   // G4FindDataDir
#include "Randomize.hh"
#endif


using std::cout;
using std::endl;

using namespace genie;

namespace {
  // The antineutron at-rest threshold is an option of G4INCL::Config from INCL++ v6.34 on: the
  // INCL++ of Geant4 11.5 has it, an older INCL++ standalone does not. These helpers set it and
  // read it back where the Config in use has it, and do nothing otherwise.
  template<class C> auto setNbarAtRestThreshold(C * config, double value, int)
    -> decltype(config->setnbAtrestThreshold(value), void()) { config->setnbAtrestThreshold(value); }
  template<class C> void setNbarAtRestThreshold(C *, double, long) {}
  template<class C> auto nbarAtRestThreshold(const C * config, int)
    -> decltype(config->getnbAtrestThreshold(), std::string()) {
    std::ostringstream s;
    s << config->getnbAtrestThreshold() << " MeV";
    return s.str();
  }
  template<class C> std::string nbarAtRestThreshold(const C *, long) { return "not an option of this INCL++"; }
}

//____________________________________________________________________________
INCLNucleus * INCLNucleus::fInstance = 0;

//____________________________________________________________________________
// Private constructor: direct instantiation is disallowed.
// Use the static factory method(s) above to create instances.
// This enforces controlled construction
// and prevents clients from bypassing it.
INCLNucleus::INCLNucleus():propagationModel_(0)
{
  //  this->Load();
  fInstance = 0;
  nucleon_index_ = -1;
  nucleus_ = nullptr;
  theConfig_ = nullptr;
  hitNucleon_ = nullptr;
  model_type_ = kNucmINCL; // default value, will be override in NucleusGenHybridStruck
}
//____________________________________________________________________________
INCLNucleus::~INCLNucleus()
{
  // ...
}
//____________________________________________________________________________
INCLNucleus * INCLNucleus::Instance()
{
  if(fInstance == 0) {
    LOG("INCLNucleus", pINFO) << "INCLNucleus initialization later";
    fInstance = new INCLNucleus;
    fInstance->theConfig_ = new G4INCL::Config();
  }
  return fInstance;
}

void INCLNucleus::configure(){

#ifndef __GENIE_INCL_STANDALONE_ENABLED__
  // Particle tables, random numbers and data sets of Geant4, before INCL++ is initialised below
  this->initGeant4();
#endif

  theConfig_->init();
  theConfig_->setINCLXXDataFilePath(INCLXXDataFilePath_);
  theConfig_->setPotentialType(potentialType_);
  // (Geant4's Config has no setter for the Pauli type nor for CDPP: installPauliBlocker() below applies them)
  theConfig_->setLocalEnergyBBType(localEnergyTypeBB_);
  theConfig_->setLocalEnergyPiType(localEnergyTypePi_);
  // the QE vertex is the first collision: local energy is on unless "never"
  useVertexLocE_ = (localEnergyTypeBB_ != G4INCL::NeverLocalEnergy);
  theConfig_->setHadronizationTime(hadronizationTime_);
  theConfig_->setClusterAlgorithm(clusterAlgorithmType_);
  theConfig_->setPionPotential(extra_.pionPotential);
  theConfig_->setClusterMaxMass(extra_.clusterMaxMass);
  theConfig_->setBackToSpectator(extra_.backToSpectator);
  theConfig_->setUseRealMasses(extra_.useRealMasses);
  theConfig_->setFermiMomentumType(extra_.fermiMomentumType);
  theConfig_->setFermiMomentum(extra_.fermiMomentum);
  theConfig_->setRPCorrelationCoefficient(G4INCL::Proton,  extra_.rpCorrelationProton);
  theConfig_->setRPCorrelationCoefficient(G4INCL::Neutron, extra_.rpCorrelationNeutron);
  theConfig_->setNeutronSkin(extra_.neutronSkin);
  theConfig_->setNeutronHalo(extra_.neutronHalo);
  theConfig_->setRefraction(extra_.refraction);
  theConfig_->setPhaseSpaceGeneratorType(extra_.phaseSpaceGeneratorType);
  theConfig_->setCrossSectionsType(extra_.crossSectionsType);
  theConfig_->setMaxNumberMultipions(extra_.maxNumberMultipions);
  theConfig_->setDecayTimeThreshold(extra_.decayTimeThreshold);
  theConfig_->setAtrestThreshold(extra_.pbarAtRestThreshold);
  setNbarAtRestThreshold(theConfig_, extra_.nbarAtRestThreshold, 0);
  //theConfig_->setsrcPairConfig(true);
  // std::cout << "DEBUG: " << __FILE__ << ":" << __LINE__ << " clasuter algorithm: " <<  clusterAlgorithmString_ << "  " << clusterAlgorithmType_ << std::endl;

  // TODO:  finish the configuration options
  //theConfig_->setRPCorrelationCoefficient(1.0); // Using r-p correlation without fuzzy

  // initialize INCL model
#ifdef __GENIE_INCL_STANDALONE_ENABLED__
  const bool newGenerator = !G4INCL::Random::isInitialized();
#endif
  G4INCL::Random::initialize(theConfig_);
#ifdef __GENIE_INCL_STANDALONE_ENABLED__
  this->seedStandaloneRandom(newGenerator);
#endif
  // Select the Pauli and CDPP blocking algorithms
  G4INCL::Pauli::initialize(theConfig_);
  this->installPauliBlocker();
  // Set the cross-section set
  G4INCL::CrossSections::initialize(theConfig_);
  // Set the phase-space generator
  G4INCL::PhaseSpaceGenerator::initialize(theConfig_);
  // Initialize the INCL particle table:
  G4INCL::ParticleTable::initialize(theConfig_);
  // Select the Coulomb-distortion algorithm:
  G4INCL::CoulombDistortion::initialize(theConfig_);
  // Select the clustering algorithm:
  G4INCL::Clustering::initialize(theConfig_);
  // Initialize the value of cutNN in BinaryCollisionAvatar
  G4INCL::BinaryCollisionAvatar::setCutNN(theConfig_->getCutNN());
  // Initialize the value of strange cross section bias
  G4INCL::BinaryCollisionAvatar::setBias(theConfig_->getBias());

  // The options Geant4's Config has no setter for
  this->applyDirectSettings();

  LOG("INCLNucleus", pNOTICE) << "INCL++ options in use: " << this->settingsSummary();


}

#ifdef __GENIE_INCL_STANDALONE_ENABLED__
//____________________________________________________________________________
void INCLNucleus::seedStandaloneRandom(bool newGenerator){
  // INCL++ standalone starts its generator (Ranecu) from the fixed seeds of G4INCL::Config
  // (666, 777, 1234) in every job: G4INCL::Config has no seed setter. Seed it from the GENIE
  // seed, once, when G4INCL::Random::initialize() has just created it (the Geant4 flavour does
  // the equivalent in initGeant4()). Later calls of Random::initialize (from the G4INCL::INCL
  // constructor, in hadron-nucleus mode) leave the generator alone. The seeds go through a
  // TRandom3: neighbouring seeds given to Ranecu directly start with almost the same random
  // number.
  if(!newGenerator) return;
  const long seed = RandomGen::Instance()->GetSeed();
  TRandom3 scrambler(seed);
  const int maxSeed = 2147482738;   // below the moduli of Ranecu and Ranecu3
  G4INCL::Random::SeedVector inclSeeds;
  for(int i = 0; i < 3; ++i) inclSeeds.push_back(1 + scrambler.Integer(maxSeed));
  G4INCL::Random::setSeeds(inclSeeds);
  LOG("INCLNucleus", pNOTICE)
    << "INCL++ standalone: random generator seeded with " << inclSeeds[0] << ", " << inclSeeds[1]
    << ", " << inclSeeds[2] << " (from the GENIE seed " << seed << ")";
}
#else
//____________________________________________________________________________
void INCLNucleus::initGeant4(){
  // The INCL++ inside Geant4 takes particle masses from Geant4's particle table, nuclear masses
  // from its ion table, random numbers from its engine and its own tables from the G4INCL
  // data set. None of this needs a G4RunManager; it is set up once.
  static bool initialised = false;
  if(initialised) return;
  initialised = true;

  if(!G4FindDataDir("G4INCLDATA")){
    LOG("INCLNucleus", pFATAL)
      << "Geant4's INCL++ data set (G4INCL) was not found: neither G4INCLDATA nor GEANT4_DATA_DIR "
      << "points to it (source <Geant4 prefix>/bin/geant4.sh before running GENIE)";
    exit(1);
  }

  G4LeptonConstructor::ConstructParticle();
  G4MesonConstructor::ConstructParticle();
  G4BaryonConstructor::ConstructParticle();
  G4BosonConstructor::ConstructParticle();
  G4IonConstructor::ConstructParticle();
  // INCL++ looks up the omega meson, which Geant4 creates with its short-lived particles
  G4ShortLivedConstructor shortLived;
  shortLived.ConstructParticle();
  G4ParticleTable::GetParticleTable()->SetReadiness(true);
  G4GenericIon::Definition();

  // In Geant4, INCL++ and the de-excitation codes draw their random numbers from Geant4's
  // engine; tie that stream to the GENIE seed.
  const long seed = RandomGen::Instance()->GetSeed();
  G4Random::setTheSeed(seed);
  LOG("INCLNucleus", pNOTICE)
    << "INCL++ from Geant4: particle tables constructed, Geant4 random engine seeded with the GENIE seed " << seed;
}
#endif
//____________________________________________________________________________
void INCLNucleus::setCascadeResult(const G4INCL::EventInfo & info, int remnantIndex, int minRemnantSize){
  cascadeResult_.info = info;
  cascadeResult_.remnantIndex = remnantIndex;
  cascadeResult_.minRemnantSize = minRemnantSize;
  hasCascadeResult_ = true;
}
//____________________________________________________________________________
void INCLNucleus::applyDirectSettings(){
  // Pauli::initialize, ParticleTable::initialize and the INCL constructor set these from the
  // Config, where they cannot be changed from their defaults.
  this->installPauliBlocker();
  switch(extra_.separationEnergyType){
    case G4INCL::INCLSeparationEnergy:         G4INCL::ParticleTable::getSeparationEnergy = G4INCL::ParticleTable::getSeparationEnergyINCL;         break;
    case G4INCL::RealSeparationEnergy:         G4INCL::ParticleTable::getSeparationEnergy = G4INCL::ParticleTable::getSeparationEnergyReal;         break;
    case G4INCL::RealForLightSeparationEnergy: G4INCL::ParticleTable::getSeparationEnergy = G4INCL::ParticleTable::getSeparationEnergyRealForLight; break;
  }
  G4INCL::BinaryCollisionAvatar::setCutNN(extra_.cutNN);
  G4INCL::BinaryCollisionAvatar::setBias(extra_.bias);
}
//____________________________________________________________________________
std::string INCLNucleus::settingsSummary() const {
  // Read back from INCL++, not from the GENIE configuration
  std::ostringstream s;
  G4INCL::IPauli * b = G4INCL::Pauli::getBlocker();
  s << "pauli = " << (!b ? "none" : dynamic_cast<G4INCL::PauliStrictStandard*>(b) ? "strict-statistical"
                      : dynamic_cast<G4INCL::PauliStandard*>(b) ? "statistical" : dynamic_cast<G4INCL::PauliStrict*>(b) ? "strict"
                      : dynamic_cast<G4INCL::PauliGlobal*>(b) ? "global" : "unknown")
    << ", CDPP = " << (G4INCL::Pauli::getCDPP() ? "true" : "false")
    << ", potential = " << int(theConfig_->getPotentialType())
    << ", pion-potential = " << (theConfig_->getPionPotential() ? "true" : "false")
    << ", local-energy-BB = " << int(theConfig_->getLocalEnergyBBType())
    << ", local-energy-pi = " << int(theConfig_->getLocalEnergyPiType())
    << ", cluster-algorithm = " << int(theConfig_->getClusterAlgorithm())
    << ", cluster-max-mass = " << theConfig_->getClusterMaxMass()
    << ", back-to-spectator = " << (theConfig_->getBackToSpectator() ? "true" : "false")
    << ", use-real-masses = " << (theConfig_->getUseRealMasses() ? "true" : "false")
    << ", separation-energies = " << (G4INCL::ParticleTable::getSeparationEnergy == G4INCL::ParticleTable::getSeparationEnergyINCL ? "INCL"
                                      : G4INCL::ParticleTable::getSeparationEnergy == G4INCL::ParticleTable::getSeparationEnergyReal ? "real"
                                      : G4INCL::ParticleTable::getSeparationEnergy == G4INCL::ParticleTable::getSeparationEnergyRealForLight ? "real-light" : "unknown")
    << ", fermi-momentum = " << (theConfig_->getFermiMomentumType() == G4INCL::ConstantFermiMomentum ? "constant"
                                 : theConfig_->getFermiMomentumType() == G4INCL::ConstantLightFermiMomentum ? "constant-light" : "mass-dependent")
    << " (" << theConfig_->getFermiMomentum() << " MeV/c)"
    << ", cutNN = " << G4INCL::BinaryCollisionAvatar::getCutNN() << " MeV"
    << ", rp-correlation-p = " << G4INCL::ParticleTable::getRPCorrelationCoefficient(G4INCL::Proton)
    << ", rp-correlation-n = " << G4INCL::ParticleTable::getRPCorrelationCoefficient(G4INCL::Neutron)
    << ", neutron-skin = " << G4INCL::ParticleTable::getNeutronSkin() << " fm"
    << ", neutron-halo = " << G4INCL::ParticleTable::getNeutronHalo() << " fm"
    << ", refraction = " << (theConfig_->getRefraction() ? "true" : "false")
    << ", phase-space-generator = " << (theConfig_->getPhaseSpaceGeneratorType() == G4INCL::RauboldLynchType ? "Raubold-Lynch" : "Kopylov")
    << ", cross-sections = " << int(theConfig_->getCrossSectionsType())
    << ", max-number-multipions = " << theConfig_->getMaxNumberMultipions()
    << ", hadronizationTime = " << theConfig_->getHadronizationTime() << " fm/c"
    << ", decay-time-threshold = " << theConfig_->getDecayTimeThreshold() << " s"
    << ", bias = " << G4INCL::BinaryCollisionAvatar::getBias()
    << ", pbar-at-rest-threshold = " << theConfig_->getAtrestThreshold() << " MeV"
    << ", nbar-at-rest-threshold = " << nbarAtRestThreshold(theConfig_, 0);
  return s.str();
}
//____________________________________________________________________________
void INCLNucleus::installPauliBlocker(){
  // G4INCL::Pauli::initialize(config) installs the blocker of config->getPauliType() and, when
  // config->getCDPP() is true, the CDPP blocker. In Geant4's Config neither can be changed from
  // its default. Replace them, when the GENIE configuration asks for something else, by the
  // same choice Pauli::initialize would make.
  if(pauliType_ != theConfig_->getPauliType()){
    delete G4INCL::Pauli::getBlocker();
    switch(pauliType_){
      case G4INCL::StrictStatisticalPauli: G4INCL::Pauli::setBlocker(new G4INCL::PauliStrictStandard); break;
      case G4INCL::StatisticalPauli:       G4INCL::Pauli::setBlocker(new G4INCL::PauliStandard);       break;
      case G4INCL::StrictPauli:            G4INCL::Pauli::setBlocker(new G4INCL::PauliStrict);         break;
      case G4INCL::GlobalPauli:            G4INCL::Pauli::setBlocker(new G4INCL::PauliGlobal);         break;
      case G4INCL::NoPauli:                G4INCL::Pauli::setBlocker(NULL);                            break;
    }
  }
  if(cdpp_ != theConfig_->getCDPP()){
    delete G4INCL::Pauli::getCDPP();
    if(cdpp_) G4INCL::Pauli::setCDPP(new G4INCL::CDPP);
    else      G4INCL::Pauli::setCDPP(NULL);
  }
}

void INCLNucleus::initialize(const Target * tgt){

  // initialize the nucleus
  // If we need to re-initialize the nucleus, and nucleus_ != nullptr, delete it.
  if(nucleus_){
    delete nucleus_;
    nucleus_ = nullptr;
  }

  // initialize according process Event in INCL
  G4INCL::ParticleSpecies targetSpecies = G4INCL::ParticleSpecies(tgt->A(), tgt->Z());
  theConfig_->setTargetA(targetSpecies.theA);
  theConfig_->setTargetZ(targetSpecies.theZ);
  theConfig_->setTargetS(targetSpecies.theS);
  // define Nucleus and initialize it

  // ReInitialize the bias vector
  G4INCL::Particle::INCLBiasVector.clear();
  //Particle::INCLBiasVector.Clear();
  G4INCL::Particle::nextBiasedCollisionID = 0;


  // Initialise the maximum universe radius
  // INCL initialize universe radius according to particle species,
  // kenetic energy, and nucleus type. void INCL::initUniverseRadius(ParticleSpecies const &p, const double kineticEnergy, const int A, const int Z)
  // FIXME: I'm not sure if we need the interaction distance for neutrino scattering
  this->initUniverseRadius(targetSpecies.theA, targetSpecies.theZ);

  // FIXME the last two parameters need to be configed
  // theConfig_, G4INCL::ParticleTable::getMaximumNuclearRadius(G4INCL::Proton, targetSpecies.theA, targetSpecies.theZ)
  // G4INCL::NType
  nucleus_ = new G4INCL::Nucleus(targetSpecies.theA, targetSpecies.theZ, targetSpecies.theS, 
      theConfig_, maxUniverseRadius_, G4INCL::Def);
  nucleus_->getStore()->getBook().reset();
  nucleus_->initializeParticles();
  theDensity = nucleus_->getDensity();
  thePotential = nucleus_->getPotential();

  // maxInteractionDistance_ = 0;

  // set the min Remnant size to be 4
  // the min remnant is alpha particle
  // FIXME: it only works for nuclei with large A
  //
  // minRemnantSize_ = 4;

}

void INCLNucleus::reset(const Target * tgt){
  // initialize the target
  // reset the nucleus
  if(propagationModel_){
    // StandardPropagationModel owns the nucleus set via setNucleus() and deletes it
    // in its destructor: forget nucleus_ so initialize() does not delete it again.
    delete propagationModel_;
    propagationModel_ = nullptr;
    nucleus_ = nullptr;
  }
  this->initialize(tgt);

  // sample the index of nucleon hitted by lepton
  int nucleon_pdg = tgt->HitNucPdg();

  if(nucleon_pdg == kPdgClusterNN){
    // randomly pick a neutron and then use the closest neutron to form the cluster NN
    clusterNN_ = getNNCluster(kPdgNeutron, kPdgNeutron);
  }
  else if(nucleon_pdg == kPdgClusterNP){
    // randomly pick a neutron and then use the closest proton to form the cluster NP
    clusterNN_ = getNNCluster(kPdgNeutron, kPdgProton);
  }
  else if(nucleon_pdg == kPdgClusterPP){
    // randomly pick a proton and then use the closest proton to form the cluster PP
    clusterNN_ = getNNCluster(kPdgProton, kPdgProton);
  }
  else if(pdg::IsProton(nucleon_pdg) || pdg::IsNeutron(nucleon_pdg)){
    hitNucleon_ = this->getNucleon(nucleon_pdg);
  }
  else{
    // TODO:  might be 3p3h and NpNh channels
    LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon! " << nucleon_pdg;
    exit(1);
  }

  // Propagation model is responsible for finding avatars and
  // transporting the particles. In principle this step is "hidden"
  // behind an abstract interface and the rest of the system does not
  // care how the transportation and avatar finding is done. This
  // should allow us to "easily" experiment with different avatar
  // finding schemes and even to support things like curved
  // trajectories in the future.

  propagationModel_ = new G4INCL::StandardPropagationModel(
      theConfig_->getLocalEnergyBBType(),
      theConfig_->getLocalEnergyPiType(),
      theConfig_->getHadronizationTime());
  propagationModel_->setNucleus(nucleus_);
  // TODO: Using cascade action to do book keeping 
  //if(theConfig_->getCascadeActionType() == G4INCL::AvatarDumpActionType)
  //  cascadeAction_ = new G4INCL::AvatarDumpAction();
  //else
  //  cascadeAction_ = new G4INCL::CascadeAction();
}

TVector3 INCLNucleus::getHitNucleonPosition(){
  TVector3 v3(999999.,999999.,999999.);
  v3.SetXYZ(hitNucleon_->getPosition().getX(),
      hitNucleon_->getPosition().getY(),
      hitNucleon_->getPosition().getZ());
  return v3;
}

double INCLNucleus::vertexLocE(){
  if(!useVertexLocE_) return 0.;
  return G4INCL::KinematicsUtils::getLocalEnergy(nucleus_, hitNucleon_);
}

TLorentzVector INCLNucleus::getHitNucleonP4(){
  // The struck nucleon the scattering (cross section + lepton/nucleon
  // kinematics) is computed with -- INCL's local-energy frame, as
  // KinematicsUtils::transformToLocalEnergyFrame but without mutating the
  // INCL particle:
  //   E_loc = E - v_loc           (v_loc = 0 when local-energy-BB = never)
  //   p_i   = sqrt(E_loc^2 - m^2) * p_hat    (on-shell)
  // The potential is NOT subtracted here: as in INCL's InteractionAvatar the
  // collision runs in the local frame while energy conservation, E - V of the
  // global nucleon, is enforced afterwards (G4INCLGENIEAvatar rescales the
  // products). The record carries getHitNucleonRecordP4().
  const double m    = hitNucleon_->getMass();
  const double E    = hitNucleon_->getEnergy();
  const double Eloc = std::max(E - this->vertexLocE(), m);
  const double pred = std::sqrt(std::max(Eloc*Eloc - m*m, 0.));
  const G4INCL::ThreeVector p = hitNucleon_->getMomentum();
  const double pmag = p.mag();
  const G4INCL::ThreeVector pi = (pmag > 0.) ? p * (pred/pmag) : p;
  return TLorentzVector(pi.getX(), pi.getY(), pi.getZ(), Eloc);
}
TLorentzVector INCLNucleus::getHitNucleonRecordP4(){
  // The struck nucleon written to the event record: INCL's global nucleon
  // (the resampled ball momentum) with its energy outside the well, E - V --
  // the quantity the cascade conserves, so m - E_i = V - T_ball is the
  // missing energy of the vertex (in [S, V] = [6.8, 45] MeV for C12)
  const G4INCL::ThreeVector p = hitNucleon_->getMomentum();
  const double Ei = hitNucleon_->getEnergy() - hitNucleon_->getPotentialEnergy();
  return TLorentzVector(p.getX(), p.getY(), p.getZ(), Ei);
}

TVector3 INCLNucleus::getHitNucleonMomentum(){
  return this->getHitNucleonP4().Vect();
}
double INCLNucleus::getHitNucleonEnergy(){
  return this->getHitNucleonP4().E();
}

double INCLNucleus::getHitNucleonMass(){
  return hitNucleon_->getMass();
}

double INCLNucleus::getMass(){
  return nucleus_->getMass();
}

G4INCL::Nucleus * INCLNucleus::getNuclues(){
  return nucleus_;
}

G4INCL::Particle * INCLNucleus::getHitParticle(){
  return hitNucleon_;
}
std::shared_ptr<G4INCL::Cluster> INCLNucleus::getHitNNCluster(){
  return clusterNN_;
}


G4INCL::StandardPropagationModel * INCLNucleus::getPropagationModel(){
  return propagationModel_;
}

double INCLNucleus::getRemovalEnergy(){
  // the missing energy of the recorded struck nucleon: m - (E - V) = V - T_ball
  // (in [S, V] = [6.8, 45] MeV for C12)
  return hitNucleon_->getMass() - this->getHitNucleonRecordP4().E();
}

void INCLNucleus::initUniverseRadius(const int A, const int Z){
  // This function is analogy to function in incl_physics/src/G4INCLCascade.cc
  // void INCL::initUniverseRadius(ParticleSpecies const &p, 
  //                const double kineticEnergy, const int A, 
  //                const int Z)
  double rMax = 0.0;
  // A should be large than 0
  // FIXME: 
  // 1. do we need to consider the isotopes?
  // 2. do we need to consider the extra-impact parameter for neutrino?
  // 	The xsec for neutrino-nucleus is ~10 fb
  // 	the xsec for hadron-nucleus is ~800 mb
  if(!(A > 0)) 
    throw std::runtime_error("Mass number A is not real!");
  const double pMaximumRadius = G4INCL::ParticleTable::getMaximumNuclearRadius(G4INCL::Proton,  A, Z);
  const double nMaximumRadius = G4INCL::ParticleTable::getMaximumNuclearRadius(G4INCL::Neutron, A, Z);
  const double maximumRadius = std::max(pMaximumRadius, nMaximumRadius);
  rMax = std::max(maximumRadius, rMax);
  maxUniverseRadius_ = rMax;
  //  LOG("INCLNucleus", pINFO) << "max Universe Radius : " << maxUniverseRadius_; 
}

std::shared_ptr<G4INCL::Cluster> INCLNucleus::getNNCluster(const int pdg1, const int pdg2){

  LOG("INCLNucleus", pINFO) << "get cluster";
  cluster_index1_ = -1;
  cluster_index2_ = -1;
  RandomGen * rnd = RandomGen::Instance();
  G4INCL::Particle *cluster_N1;
  G4INCL::Particle *cluster_N2;
  if(pdg::IsProton(pdg1))
    cluster_index1_ = rnd->RndGen().Integer(nucleus_->getZ());
  else if(pdg::IsNeutron(pdg1))
    cluster_index1_ = rnd->RndGen().Integer(nucleus_->getA() - nucleus_->getZ()) + nucleus_->getZ();
  else {
    LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon! " << pdg1;
    exit(1);
  }

  cluster_N1 = nucleus_->getStore()->getParticles().at(cluster_index1_);
  G4INCL::ParticleList const &particles = nucleus_->getStore()->getParticles();
  if(pdg::IsProton(pdg2)){
    double size = 10e16;
    for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
      if((*i)->getID() == cluster_N1->getID()) continue;
      if((*i)->getType() != G4INCL::Proton) continue;
      double space    = ((*i)->getPosition() - cluster_N1->getPosition()).mag2();
      //double momentum = ((*i)->getMomentum() - cluster_N1->getMomentum()).mag2();
      double temp_size     = space;
      if(temp_size < size){ // TODO: maybe need to find a reasonable way to get the cluster
        size =  temp_size;
        cluster_N2 = (*i);
      }
    }
  }
  else if(pdg::IsNeutron(pdg2)){
    double size = 10e16;
    for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
      if((*i)->getID() == cluster_N1->getID()) continue;
      if((*i)->getType() != G4INCL::Neutron) continue;
      double space    = ((*i)->getPosition() - cluster_N1->getPosition()).mag2();
      //double momentum = ((*i)->getMomentum() - cluster_N1->getMomentum()).mag2();
      double temp_size     = space;
      if(temp_size < size){
        size =  temp_size;
        cluster_N2 = (*i);
      }
    }
  }
  else{
    LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon! " << pdg2;
    exit(1);
  }
  G4INCL::ParticleList selectedParticles;
  selectedParticles.push_back(cluster_N1);
  selectedParticles.push_back(cluster_N2);
  return std::make_shared<G4INCL::Cluster>(selectedParticles.begin(), selectedParticles.end());

}

G4INCL::Particle * INCLNucleus::getNucleon(const int pdg){

  RandomGen * rnd = RandomGen::Instance();
  nucleon_index_ = -1;
  if(pdg::IsProton(pdg))
    nucleon_index_ = rnd->RndGen().Integer(nucleus_->getZ());
  else if(pdg::IsNeutron(pdg))
    nucleon_index_ = rnd->RndGen().Integer(nucleus_->getA() - nucleus_->getZ()) + nucleus_->getZ();
  else{
    LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon!";
    exit(1);
  }
  // set the index of nucleon hitted by lepton before initialize a nucleus
  //    nucleus_->setLeptonScatteringDensity(theDensityForLepton);
  //    nucleus_->setLeptonHitNucleonIndex(nucleon_index_);
  // reset the hit nucleon
  return nucleus_->getStore()->getParticles().at(nucleon_index_);
}

bool INCLNucleus::isRPValid(double r, double p){
  (void)r;
  double theFermiMomentum = thePotential->getFermiMomentum(hitNucleon_->getType());
  // local energy (0 when local-energy-BB = never)
  double locE = this->vertexLocE();

  double theFermiEnergy = std::sqrt(theFermiMomentum*theFermiMomentum + hitNucleon_->getMass()*hitNucleon_->getMass());
  double MaxMomAtR = std::sqrt((theFermiEnergy - locE) *  (theFermiEnergy - locE) - hitNucleon_->getMass()*hitNucleon_->getMass());

  return (std::abs(p) < MaxMomAtR);

}

TVector3 INCLNucleus::ResamplingVertex(const int pdg){
  G4INCL::ParticleType t = G4INCL::Proton;
  if(pdg::IsProton(pdg)){
    t = G4INCL::Proton;
  }else if(pdg::IsNeutron(pdg)){
    t = G4INCL::Neutron;
  }
  double rpCorrelationCoefficient[G4INCL::UnknownParticle];
  std::fill(rpCorrelationCoefficient, rpCorrelationCoefficient + G4INCL::UnknownParticle, 1.);
  rpCorrelationCoefficient[G4INCL::Proton] = G4INCL::ParticleTable::getRPCorrelationCoefficient(G4INCL::Proton);
  rpCorrelationCoefficient[G4INCL::Neutron] = G4INCL::ParticleTable::getRPCorrelationCoefficient(G4INCL::Neutron);
  rpCorrelationCoefficient[G4INCL::Lambda] = G4INCL::ParticleTable::getRPCorrelationCoefficient(G4INCL::Lambda);
  assert(theDensity && thePotential);
  std::pair<double,double> ranNumbers = G4INCL::Random::correlatedUniform(rpCorrelationCoefficient[t]);
  const double x = G4INCL::Math::pow13(ranNumbers.first);
  //const double y = G4INCL::Math::pow13(ranNumbers.second);
  //const double theFermiMomentum = thePotential->getFermiMomentum(t);
  //const G4INCL::ThreeVector momentumVector = G4INCL::Random::normVector(y*theFermiMomentum);
  const double reflectionRadius = theDensity->getMaxRFromP(t, x);
  const G4INCL::ThreeVector positionVector = G4INCL::Random::sphereVector(reflectionRadius);
  const G4INCL::ThreeVector nucleus_position = nucleus_->getPosition();
  const G4INCL::ThreeVector new_position = positionVector + nucleus_position;
  return TVector3(new_position.getX(), new_position.getY(), new_position.getZ());
}

void INCLNucleus::ResamplingHitNucleon(){
  // Redraw the struck nucleon's momentum at its sampled radius r: uniform in
  // the global p_F ball, restricted to |p| > p_min(r) = p_F * pFromR(r) -- the
  // strict floor of INCL's r-p correlated ground state (a nucleon at radius r
  // needs at least the momentum whose reflection radius reaches r). This is
  // the distribution the former accept/reject loop (KE > T_loc(r) on the
  // resampled state) converged to, drawn directly: |p|^3 uniform on
  // [p_min^3, p_F^3] (i.e. p^2 dp on [p_min, p_F]) with an isotropic direction.
  // The loop could exhaust its 10000 throws for r within ~0.05 fm of R_max
  // (acceptance ~ 1 - (p_min/p_F)^3 -> 0) and exit(1) -- at ~1e-5 per event,
  // seen 2026-09-04. The floor is applied in every local-energy mode; with
  // local-energy-BB = never only the local-energy transform of the accepted
  // momentum is off (vertexLocE() returns 0). The floor also guarantees
  // E - T_loc >= m for getHitNucleonP4.
  const G4INCL::ParticleType t = hitNucleon_->getType();
  const double pF = thePotential->getFermiMomentum(t);
  const double r  = hitNucleon_->getPosition().mag();
  const double u  = std::min(1.0, std::max(0.0, theDensity->getMinPFromR(t, r)));
  const double pmin3 = u*u*u * pF*pF*pF;
  const double pmag  = std::cbrt(pmin3 + G4INCL::Random::shoot() * (pF*pF*pF - pmin3));
  const G4INCL::ThreeVector momentumVector = G4INCL::Random::normVector(pmag);
  hitNucleon_->setMomentum(momentumVector);
  hitNucleon_->setUncorrelatedMomentum(pmag);
  hitNucleon_->adjustEnergyFromMomentum();
  nucleus_->updatePotentialEnergy(hitNucleon_);
}
/*
void INCLNucleus::setHitParticle(const int pdg, TVector3 &posi){
  LOG("INCLNucleus", pINFO) << "set hit nucleon according to position";
  nucleon_index_ = -1;
  G4INCL::ThreeVector hitposi(posi.X(), posi.Y(), posi.Z());

  G4INCL::ParticleList const &particles = nucleus_->getStore()->getParticles();
  if(pdg::IsProton(pdg)){
    double size = 1e16;
    for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
      if((*i)->getType() != G4INCL::Proton) continue;
      double space    = ((*i)->getPosition() - hitposi).mag2();
      // we don't consider the momentum now. 
      // double momentum = ...... ; 
      double temp_size     = space;
      if(temp_size < size){ // TODO: maybe need to find a reasonable way to get the cluster
        size =  temp_size;
        hitNucleon_ = (*i);
      }
    }
  }
  else if(pdg::IsNeutron(pdg)){
    double size = 1e16;
    for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
      if((*i)->getType() != G4INCL::Neutron) continue;
      double space    = ((*i)->getPosition() - hitposi).mag2();
      // we don't consider the momentum now. 
      // double momentum = ...... ; 
      double temp_size     = space;
      if(temp_size < size){
        size =  temp_size;
        hitNucleon_ = (*i);
      }
    }
  }
  else{
    LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon! " << pdg;
    exit(1);
  }
  propagationModel_->setNucleus(nucleus_);

}
*/
void INCLNucleus::setHitNNCluster(const int pdg1, const int pdg2, TVector3 &posi){
  // FIXME: find the closest nucleon pair might basing the nuclear density. 
  // We will randomly drop two nucleon according to pdg number.
  LOG("INCLNucleus", pINFO) << "get cluster";
  //RandomGen * rnd = RandomGen::Instance();
  G4INCL::ThreeVector hitposi(posi.X(), posi.Y(), posi.Z());

  int cluster_pdg[2];
  cluster_pdg[0] = pdg1;
  cluster_pdg[1] = pdg2;
  G4INCL::Particle *cluster_N[2];
  for(int idx = 0; idx < 2; idx++){
    int pdg_ = cluster_pdg[idx];
    G4INCL::ParticleList const &particles = nucleus_->getStore()->getParticles();
    if(pdg::IsProton(pdg_)){
      double size = 1e16;
      for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
        if(idx == 1){ //  the second nucleon and the first nucleon should have different ID.
          if((*i)->getID() == cluster_N[0]->getID()) continue;
        }
        if((*i)->getType() != G4INCL::Proton) continue;
        double space    = ((*i)->getPosition() - hitposi).mag2();
        // double momentum = ((*i)->getMomentum() - cluster_N1->getMomentum()).mag2();
        double temp_size     = space;
        if(temp_size < size){ // TODO: maybe need to find a reasonable way to get the cluster
          size =  temp_size;
          cluster_N[idx] = (*i);
        }
      }
    }
    else if(pdg::IsNeutron(pdg_)){
      double size = 1e16;
      for(G4INCL::ParticleIter i=particles.begin(), e=particles.end(); i!=e; ++i) {
        if(idx == 1){ //  the second nucleon and the first nucleon should have different ID.
          if((*i)->getID() == cluster_N[0]->getID()) continue;
        }
        if((*i)->getType() != G4INCL::Neutron) continue;
        double space    = ((*i)->getPosition() - hitposi).mag2();
        //double momentum = ((*i)->getMomentum() - cluster_N1->getMomentum()).mag2();
        double temp_size     = space;
        if(temp_size < size){
          size =  temp_size;
          cluster_N[idx] = (*i);
        }
      }
    }
    else{
      LOG("INCLNucleus", pFATAL) << "Can't get a valid nucleon! " << pdg2;
      exit(1);
    }
  }

  G4INCL::ParticleList selectedParticles;
  selectedParticles.push_back(cluster_N[0]);
  selectedParticles.push_back(cluster_N[1]);
  clusterNN_ = std::make_shared<G4INCL::Cluster>(selectedParticles.begin(), selectedParticles.end());
}

#endif // __GENIE_INCL_ENABLED__

