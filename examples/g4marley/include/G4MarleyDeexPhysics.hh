/// @file
/// @brief Physics constructor that installs MARLEY de-excitation in Geant4
//
// This file is part of the MARLEY Geant4 de-excitation interface (g4marley).
// It is distributed under the same terms as MARLEY (GPL v3).

#pragma once

#include <memory>

#include "G4VPhysicsConstructor.hh"

#include "G4MarleyDeexConfig.hh"

class G4HadronicProcess;
class G4MarleyDeexEngine;

/// Register this *after* the reference physics list has been created, e.g.
///
///   G4VModularPhysicsList* list = factory.GetReferencePhysList("QGSP_BERT_HP");
///   list->RegisterPhysics( new G4MarleyDeexPhysics(config) );
///
/// Constructors run ConstructProcess() in registration order, so by the time
/// ours runs every hadronic model already exists but no G4ExcitationHandler
/// has been initialised yet (that happens when physics tables are built at
/// the first BeamOn). We then
///   1. optionally switch every Bertini instance to PreCompound
///      de-excitation (so its residual nuclei reach G4ExcitationHandler),
///   2. give every shared "PRECO" model's G4ExcitationHandler a
///      G4MarleyEvaporation (steps 1 and 2 unless install_evaporation is
///      false), and
///   3. if hp_inelastic or hp_capture is not Off, put a G4MarleyHPModel in
///      place of the NeutronHPInelastic / NeutronHPCapture model of the
///      neutron's inelastic and capture processes.
/// No Geant4 source modification is needed.
///
/// Models covered by steps 1-2: anything that de-excites through the
/// registry's "PRECO" G4PreCompoundModel: Bertini (with step 1), BIC, INCL++,
/// FTF/QGS string models (via G4GeneratorPrecompoundInterface), mu- capture
/// at rest (G4MuMinusCapturePrecompound), and PreCompound used directly.
/// Step 3 covers neutron ParticleHP inelastic and capture (see
/// G4MarleyHPModel for the channels). NOT covered: ParticleHP for charged
/// projectiles, G4NeutronRadCapture (capture above 20 MeV), QMD, models that
/// build a private G4ExcitationHandler, and Bertini if step 1 is disabled.
class G4MarleyDeexPhysics : public G4VPhysicsConstructor {

  public:

    explicit G4MarleyDeexPhysics( const G4MarleyDeexConfig& config,
      G4int verbose = 1 );
    ~G4MarleyDeexPhysics() override;

    void ConstructParticle() override {}
    void ConstructProcess() override;

    const std::shared_ptr< G4MarleyDeexEngine >& engine() const
      { return engine_; }
    /// Engine of the NeutronHP hand-off (null if step 3 is off). It has its
    /// own MARLEY generator and random stream, so that the hand-off, in
    /// shadow mode especially, does not change the evaporation path.
    const std::shared_ptr< G4MarleyDeexEngine >& hp_engine() const
      { return hp_engine_; }

  private:

    /// Steps 1 and 2
    void install_evaporation();
    /// Step 3 for one process: returns the number of models replaced
    int install_hp( G4HadronicProcess* proc, const G4String& hp_model_name,
      bool capture, G4MarleyHPMode mode );

    G4MarleyDeexConfig config_;
    G4int verbose_;
    std::shared_ptr< G4MarleyDeexEngine > engine_;
    std::shared_ptr< G4MarleyDeexEngine > hp_engine_;
};
