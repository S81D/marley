/// @file
/// @brief Physics constructor that installs MARLEY de-excitation in Geant4
//
// This file is part of the MARLEY Geant4 de-excitation interface (g4marley).
// It is distributed under the same terms as MARLEY (GPL v3).

#include <cstdint>
#include <set>

#include "G4CascadeInterface.hh"
#include "G4ExcitationHandler.hh"
#include "G4HadronicInteractionRegistry.hh"
#include "G4HadronicProcess.hh"
#include "G4HadronicProcessStore.hh"
#include "G4Neutron.hh"
#include "G4PhysListUtil.hh"
#include "G4VPreCompoundModel.hh"
#include "G4ios.hh"
#include "Randomize.hh"

#include "G4MarleyDeexEngine.hh"
#include "G4MarleyDeexPhysics.hh"
#include "G4MarleyEvaporation.hh"
#include "G4MarleyHPModel.hh"

G4MarleyDeexPhysics::G4MarleyDeexPhysics( const G4MarleyDeexConfig& config,
  G4int verbose ) : G4VPhysicsConstructor( "MarleyDeexcitation" ),
  config_( config ), verbose_( verbose )
{
}

G4MarleyDeexPhysics::~G4MarleyDeexPhysics() = default;

void G4MarleyDeexPhysics::ConstructProcess() {

  if ( config_.install_evaporation ) this->install_evaporation();

  // ---- 3. NeutronHP hand-off ----
  if ( config_.hp_inelastic == G4MarleyHPMode::Off
    && config_.hp_capture == G4MarleyHPMode::Off ) return;

  // The hand-off gets its own engine: its MARLEY calls then do not shift
  // the random sequence of the evaporation path. Its seed is derived without
  // drawing from the Geant4 engine, so installing the hand-off does not
  // change Geant4's random sequence either.
  G4MarleyDeexConfig hp_config = config_;
  hp_config.use_marley = true;
  const std::uint64_t base = config_.seed ? config_.seed
    : static_cast< std::uint64_t >( G4Random::getTheSeed() );
  hp_config.seed = base * 2654435761ULL + 977ULL;
  if ( hp_config.seed == 0 ) hp_config.seed = 1;
  hp_engine_ = std::make_shared< G4MarleyDeexEngine >( hp_config );

  const G4ParticleDefinition* neutron = G4Neutron::Neutron();
  int n_inel = 0, n_cap = 0;
  if ( config_.hp_inelastic != G4MarleyHPMode::Off ) {
    n_inel = this->install_hp( G4PhysListUtil::FindInelasticProcess(neutron),
      "NeutronHPInelastic", false, config_.hp_inelastic );
  }
  if ( config_.hp_capture != G4MarleyHPMode::Off ) {
    n_cap = this->install_hp( G4PhysListUtil::FindCaptureProcess(neutron),
      "NeutronHPCapture", true, config_.hp_capture );
  }

  auto mode_name = []( G4MarleyHPMode m ) {
    return m == G4MarleyHPMode::Shadow ? "shadow"
      : ( m == G4MarleyHPMode::Marley ? "marley" : "off" );
  };
  if ( verbose_ > 0 ) {
    G4cout << "[g4marley] NeutronHP hand-off: inelastic "
      << mode_name( config_.hp_inelastic ) << " (" << n_inel
      << " model replaced), capture " << mode_name( config_.hp_capture )
      << " (" << n_cap << " model replaced)" << G4endl;
  }
  if ( ( config_.hp_inelastic != G4MarleyHPMode::Off && n_inel == 0 )
    || ( config_.hp_capture != G4MarleyHPMode::Off && n_cap == 0 ) )
  {
    G4cout << "[g4marley] WARNING: a NeutronHP model was not found; is this"
      << " an _HP physics list?" << G4endl;
  }
}

int G4MarleyDeexPhysics::install_hp( G4HadronicProcess* proc,
  const G4String& hp_model_name, bool capture, G4MarleyHPMode mode )
{
  if ( !proc ) return 0;
  int n = 0;
  // A reference to each pointer in the process's model list, so that
  // assigning to it replaces the model in place. (G4EnergyRangeManager has
  // no way to remove a model, and two models covering the same energies
  // would make the process abort.)
  for ( G4HadronicInteraction*& model : proc->GetHadronicInteractionList() ) {
    if ( model->GetModelName() != hp_model_name ) continue;
    model = new G4MarleyHPModel( model, capture
      ? G4MarleyHPModel::Kind::Capture : G4MarleyHPModel::Kind::Inelastic,
      mode, hp_engine_ );
    // Keeps the process store's model listing in step
    G4HadronicProcessStore::Instance()->RegisterInteraction( proc, model );
    ++n;
  }
  return n;
}

void G4MarleyDeexPhysics::install_evaporation() {

  auto* registry = G4HadronicInteractionRegistry::Instance();

  // ---- 1. Route Bertini's residual nuclei through G4ExcitationHandler ----
  int n_bertini = 0;
  if ( config_.bertini_use_precompound ) {
    for ( auto* model : registry->FindAllModels("BertiniCascade") ) {
      auto* casc = dynamic_cast< G4CascadeInterface* >( model );
      if ( !casc ) continue;
      // Creates a G4PreCompoundDeexcitation, which looks up (or creates and
      // registers) the shared "PRECO" model.
      casc->usePreCompoundDeexcitation();
      ++n_bertini;
    }
  }

  // ---- 2. Install MARLEY in every PRECO model's excitation handler ----
  // One engine (one marley::Generator) shared by all handlers on a thread.
  engine_ = std::make_shared< G4MarleyDeexEngine >( config_ );

  std::set< G4ExcitationHandler* > done;
  for ( auto* model : registry->FindAllModels("PRECO") ) {
    auto* preco = dynamic_cast< G4VPreCompoundModel* >( model );
    if ( !preco ) continue;
    G4ExcitationHandler* handler = preco->GetExcitationHandler();
    if ( !handler || done.count(handler) ) continue;
    // isLocal = true: the handler deletes our evaporation object, which in
    // turn deletes its internal G4Evaporation and photon evaporation.
    handler->SetEvaporation( new G4MarleyEvaporation(engine_), true );
    done.insert( handler );
  }

  if ( verbose_ > 0 ) {
    G4cout << "[g4marley] Bertini instances switched to PreCompound"
      << " de-excitation: " << n_bertini << '\n'
      << "[g4marley] G4ExcitationHandlers using MARLEY: " << done.size()
      << ( config_.use_marley ? "" : " (MARLEY disabled: native fallback only)" )
      << G4endl;
  }
  if ( done.empty() ) {
    G4cout << "[g4marley] WARNING: no PRECO model found; MARLEY will never"
      << " be called with this physics list" << G4endl;
  }
}
