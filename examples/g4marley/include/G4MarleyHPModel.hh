/// @file
/// @brief Hands the residual nuclei of NeutronHP final states to MARLEY
//
// This file is part of the MARLEY Geant4 de-excitation interface (g4marley).
// It is distributed under the same terms as MARLEY (GPL v3).

#pragma once

#include <memory>
#include <utility>
#include <vector>

#include "G4HadronicInteraction.hh"

#include "G4MarleyDeexConfig.hh"

class G4HadFinalState;
class G4ParticleDefinition;
class G4MarleyDeexEngine;
struct G4MarleyDeexRecord;

/// Wraps one ParticleHP model (G4ParticleHPInelastic or G4ParticleHPCapture);
/// G4MarleyDeexPhysics puts it in the model's place in its hadronic process.
///
/// ParticleHP still picks the isotope and the channel from evaluated data and
/// emits the evaluated hadrons. The wrapper then rebuilds the residual
/// nucleus from four-momentum balance,
///
///   P_R = p_n + (M_target, 0) - sum of the evaluated hadrons,
///   Ex  = sqrt(P_R^2) - M_gs(Z_R, A_R)     (Geant4 masses, target at rest),
///
/// and gives it to MARLEY. Capture is the case with no hadron: the residual
/// is the compound nucleus, Ex = S_n + E_cm. MARLEY's cascade is conditioned
/// on photons only (the evaluated channel has already emitted every hadron),
/// starts on a tabulated level when Ex matches one, and in Marley mode
/// replaces ParticleHP's photons (level table or capture spectrum) and its
/// residual. Exact energy-momentum conservation of the whole final state
/// follows from G4MarleyDeexEngine's rescaling to the fragment mass.
///
/// In scope: capture, and inelastic final states with exactly one light
/// hadron (n, p, d, t, 3He, alpha), i.e. (n,n'), (n,p), (n,d), (n,t),
/// (n,3He), (n,alpha). Anything else keeps ParticleHP's final state and is
/// counted (G4MarleyDeexRecorder, hp_outcomes) and recorded with its
/// reconstructed Ex, so the multi-hadron channels can be studied too.
///
/// The wrapper draws no Geant4 random numbers, and the hand-off has its own
/// MARLEY generator, so a Shadow-mode run is identical to stock Geant4.
class G4MarleyHPModel : public G4HadronicInteraction {

  public:

    enum class Kind { Inelastic, Capture };

    /// hp: the ParticleHP model this replaces in its process. It is not
    /// owned: G4HadronicInteractionRegistry keeps it (and never deletes
    /// ParticleHP models).
    G4MarleyHPModel( G4HadronicInteraction* hp, Kind kind, G4MarleyHPMode mode,
      std::shared_ptr< G4MarleyDeexEngine > engine );
    ~G4MarleyHPModel() override;

    G4HadFinalState* ApplyYourself( const G4HadProjectile& projectile,
      G4Nucleus& nucleus ) override;

    // Forwarded to the wrapped model. InitialiseModel() is not: the registry
    // already calls it on every registered model, the wrapped one included.
    G4bool IsApplicable( const G4HadProjectile& projectile,
      G4Nucleus& nucleus ) override;
    void BuildPhysicsTable( const G4ParticleDefinition& particle ) override;
    const std::pair< G4double, G4double > GetFatalEnergyCheckLevels() const
      override;
    std::pair< G4double, G4double > GetEnergyMomentumCheckLevels() const
      override;
    void ModelDescription( std::ostream& os ) const override;

    G4HadronicInteraction* wrapped() const { return hp_; }

    /// Geant4 particle for a PDG code MARLEY may return (nullptr if none)
    static const G4ParticleDefinition* particle_definition( int pdg );

  private:

    /// Swaps ParticleHP's photons and residual (indices drop) for MARLEY's
    /// products. Returns false, leaving fs untouched, if a product has no
    /// Geant4 particle definition.
    bool replace_deexcitation( G4HadFinalState& fs,
      const std::vector< size_t >& drop, const G4MarleyDeexRecord& rec ) const;

    G4HadronicInteraction* hp_;
    Kind kind_;
    G4MarleyHPMode mode_;
    std::shared_ptr< G4MarleyDeexEngine > engine_;
};
