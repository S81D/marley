/// @file
/// @brief Hands the residual nuclei of NeutronHP final states to MARLEY
//
// This file is part of the MARLEY Geant4 de-excitation interface (g4marley).
// It is distributed under the same terms as MARLEY (GPL v3).

#include <algorithm>
#include <cmath>
#include <string>

#include "G4DynamicParticle.hh"
#include "G4Fragment.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4IonTable.hh"
#include "G4Nucleus.hh"
#include "G4NucleiProperties.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4ios.hh"

#include "G4MarleyDeexEngine.hh"
#include "G4MarleyDeexRecorder.hh"
#include "G4MarleyHPModel.hh"

namespace {

  // A rebuilt residual more than this far (MeV) below its ground state means
  // an inconsistent final state, not round-off
  constexpr double EX_NEGATIVE_TOL = 1e-3;

  // One-letter code of a light hadron that ParticleHP emits as a particle of
  // its own, or 0 for anything else. Sorted codes make the topology string.
  char hadron_code( int pdg ) {
    switch ( pdg ) {
      case 2112: return 'n';
      case 2212: return 'p';
      case 1000010020: return 'd';
      case 1000010030: return 't';
      case 1000020030: return 'h';
      case 1000020040: return 'a';
      default: return 0;
    }
  }

  int nucleus_pdg( int Z, int A ) { return 1000000000 + 10000*Z + 10*A; }

  int charge_of( const G4ParticleDefinition* def ) {
    return static_cast< int >( std::lround(def->GetPDGCharge() / eplus) );
  }

  // Reaction label for the outcome counters, e.g. "(n,n')", "(n,2n)"
  std::string channel_label( G4MarleyHPModel::Kind kind,
    const std::string& topology )
  {
    if ( kind == G4MarleyHPModel::Kind::Capture && topology.empty() ) {
      return "(n,gamma)";
    }
    if ( topology == "n" ) return "(n,n')";
    std::string out;
    for ( char c : topology ) {
      switch ( c ) {
        case 'h': out += "3He"; break;
        case 'a': out += "alpha"; break;
        default: out += c;
      }
    }
    return "(n," + ( out.empty() ? std::string("none") : out ) + ")";
  }

  std::string model_name( G4HadronicInteraction* hp, G4MarleyHPMode mode ) {
    // Not "NeutronHP...": G4HadronicInteractionRegistry::Clean() skips
    // deleting models whose names start like that
    return ( mode == G4MarleyHPMode::Shadow ? "MarleyHPShadow("
      : "MarleyHP(" ) + hp->GetModelName() + ")";
  }

}

G4MarleyHPModel::G4MarleyHPModel( G4HadronicInteraction* hp, Kind kind,
  G4MarleyHPMode mode, std::shared_ptr< G4MarleyDeexEngine > engine )
  : G4HadronicInteraction( model_name(hp, mode) ), hp_( hp ), kind_( kind ),
  mode_( mode ), engine_( std::move(engine) )
{
  // Same energy range as the model replaced (0 to 20 MeV for NeutronHP)
  SetMinEnergy( hp_->GetMinEnergy() );
  SetMaxEnergy( hp_->GetMaxEnergy() );
}

G4MarleyHPModel::~G4MarleyHPModel() = default;

G4bool G4MarleyHPModel::IsApplicable( const G4HadProjectile& projectile,
  G4Nucleus& nucleus )
{
  return hp_->IsApplicable( projectile, nucleus );
}

void G4MarleyHPModel::BuildPhysicsTable( const G4ParticleDefinition& particle )
{
  // ParticleHP loads its data here; G4EnergyRangeManager only calls the
  // models in its list, which now holds this wrapper instead
  hp_->BuildPhysicsTable( particle );
}

const std::pair< G4double, G4double >
  G4MarleyHPModel::GetFatalEnergyCheckLevels() const
{
  return hp_->GetFatalEnergyCheckLevels();
}

std::pair< G4double, G4double >
  G4MarleyHPModel::GetEnergyMomentumCheckLevels() const
{
  return hp_->GetEnergyMomentumCheckLevels();
}

void G4MarleyHPModel::ModelDescription( std::ostream& os ) const {
  os << "MARLEY de-excitation of the residual nuclei of " << hp_->GetModelName()
    << " (" << ( mode_ == G4MarleyHPMode::Shadow ? "shadow" : "marley" )
    << " mode). Description of the wrapped model:\n";
  hp_->ModelDescription( os );
}

const G4ParticleDefinition* G4MarleyHPModel::particle_definition( int pdg ) {
  // d, t, 3He and alpha are in the particle table under their PDG codes;
  // heavier nuclei come from the ion table (ground state)
  if ( pdg > 1000000000 && !hadron_code(pdg) ) {
    const int Z = ( pdg / 10000 ) % 1000;
    const int A = ( pdg / 10 ) % 1000;
    return G4IonTable::GetIonTable()->GetIon( Z, A, 0. );
  }
  return G4ParticleTable::GetParticleTable()->FindParticle( pdg );
}

G4HadFinalState* G4MarleyHPModel::ApplyYourself(
  const G4HadProjectile& projectile, G4Nucleus& nucleus )
{
  G4HadFinalState* fs = hp_->ApplyYourself( projectile, nucleus );

  auto& recorder = G4MarleyDeexRecorder::Instance();
  auto& counters = recorder.counters();
  ++counters.hp_calls;

  // ParticleHP found no open channel and left the projectile unchanged
  if ( !fs || fs->GetStatusChange() != stopAndKill ) {
    ++counters.hp_unchanged;
    return fs;
  }

  // ParticleHP chooses the isotope itself and writes it into the nucleus
  const int Zt = nucleus.GetZ_asInt();
  const int At = nucleus.GetA_asInt();

  G4MarleyHPInfo info;
  info.target_pdg = nucleus_pdg( Zt, At );
  info.proj_KE = projectile.GetKineticEnergy();

  // ---- Sort ParticleHP's products ----
  // Their momenta are in ParticleHP's frame, with the projectile along +z,
  // like projectile.Get4Momentum(); G4HadronicProcess rotates them to the
  // lab afterwards. Start from the compound nucleus (target at rest) and
  // take away each evaluated hadron.
  const G4ParticleDefinition* proj_def = projectile.GetDefinition();
  G4LorentzVector P_R = projectile.Get4Momentum() + G4LorentzVector( 0., 0.,
    0., G4NucleiProperties::GetNuclearMass(At, Zt) );
  int Z_R = Zt + charge_of( proj_def );
  int A_R = At + proj_def->GetBaryonNumber();

  std::vector< size_t > drop; // ParticleHP's photons and residual
  const G4DynamicParticle* hadron = nullptr;
  int n_ions = 0, n_other = 0, ion_Z = 0, ion_A = 0;
  for ( G4int i = 0; i < fs->GetNumberOfSecondaries(); ++i ) {
    const G4DynamicParticle* dp = fs->GetSecondary( i )->GetParticle();
    const G4ParticleDefinition* def = dp->GetDefinition();
    const int pdg = def->GetPDGEncoding();
    if ( pdg == 22 ) {
      info.hp_gammas.push_back( dp->GetTotalEnergy() );
      drop.push_back( i );
    }
    else if ( const char code = hadron_code(pdg) ) {
      info.topology += code;
      hadron = dp;
      P_R -= dp->Get4Momentum();
      Z_R -= charge_of( def );
      A_R -= def->GetBaryonNumber();
    }
    else if ( def->GetBaryonNumber() > 4 ) {
      ++n_ions;
      ion_Z = charge_of( def );
      ion_A = def->GetBaryonNumber();
      info.hp_ion_pdg = pdg;
      drop.push_back( i );
    }
    else ++n_other;
  }
  std::sort( info.topology.begin(), info.topology.end() );
  const size_t n_hadrons = info.topology.size();
  if ( n_hadrons == 1 ) {
    info.hadron_pdg = hadron->GetDefinition()->GetPDGEncoding();
    info.hadron_KE = hadron->GetKineticEnergy();
  }

  // ---- The residual implied by the evaluated hadrons ----
  // Its excitation energy is recorded for every topology; MARLEY is only
  // called inside the scope described in the header. Never clamped: a
  // residual below its ground state keeps ParticleHP's final state.
  std::string status;
  double Ex = 0.;
  const bool in_scope = ( kind_ == Kind::Capture ) ? ( n_hadrons == 0 )
    : ( n_hadrons == 1 );
  if ( Z_R < 1 || A_R < 1 || Z_R > A_R ) {
    status = "kept: no residual nucleus";
  }
  else if ( !( P_R.e() > 0. && P_R.m2() > 0. ) ) {
    status = "kept: residual 4-momentum not timelike";
  }
  else {
    Ex = P_R.m() - G4NucleiProperties::GetNuclearMass( A_R, Z_R );
    info.Ex_rec = Ex;
    if ( n_other > 0 ) status = "kept: other products";
    else if ( !in_scope ) status = "kept: not a single-hadron channel";
    else if ( n_ions > 1 || ( n_ions == 1 && (ion_Z != Z_R || ion_A != A_R) ) )
    {
      status = "kept: residual differs from ParticleHP's";
    }
    else if ( Ex < -EX_NEGATIVE_TOL ) {
      status = "kept: residual below its ground state";
    }
    else if ( Ex < engine_->config().min_Ex ) status = "kept: Ex below min_Ex";
  }

  // ---- MARLEY ----
  G4MarleyDeexRecord rec;
  if ( status.empty() ) {
    const G4Fragment frag( A_R, Z_R, P_R );
    switch ( engine_->check(frag) ) {
      case G4MarleyDeexEngine::Skip::None: break;
      case G4MarleyDeexEngine::Skip::Light: status = "kept: A below min_A";
        break;
      case G4MarleyDeexEngine::Skip::HighEx:
        status = "kept: Ex/A above max_Ex_per_A"; break;
      case G4MarleyDeexEngine::Skip::LowEx: status = "kept: Ex below min_Ex";
        break;
      case G4MarleyDeexEngine::Skip::Disabled: status = "kept: MARLEY disabled";
        break;
    }
    if ( status.empty() ) {
      G4MarleyDeexRequest req;
      req.origin = ( kind_ == Kind::Inelastic ) ? 1 : 2;
      req.require_gamma_only = true;
      req.allow_discrete_start = true;
      if ( !engine_->decay(frag, req, rec) ) status = "kept: MARLEY failed";
      else if ( mode_ == G4MarleyHPMode::Shadow ) status = "shadow";
      else if ( this->replace_deexcitation(*fs, drop, rec) ) status = "marley";
      else status = "kept: no Geant4 particle for a MARLEY product";
    }
  }
  if ( rec.origin == 0 ) {
    // MARLEY was not called: record what was reconstructed
    rec.origin = ( kind_ == Kind::Inelastic ) ? 1 : 2;
    rec.Z = Z_R;
    rec.A = A_R;
    rec.Ex = Ex;
    rec.p4 = P_R;
  }
  rec.call_id = recorder.next_hp_call_id();
  rec.shadow = ( status == "shadow" );
  const bool ran = ( status == "marley" || status == "shadow" );

  if ( status == "marley" ) ++counters.hp_marley;
  else if ( rec.shadow ) ++counters.hp_shadow;
  else ++counters.hp_kept;
  if ( ran && rec.level_Ex >= 0. ) ++counters.hp_discrete_starts;
  ++counters.hp_outcomes[ std::string( kind_ == Kind::Inelastic ? "inelastic "
    : "capture " ) + channel_label( kind_, info.topology ) + " on "
    + g4marley_pdg_label( info.target_pdg ) + ": " + status ];

  if ( engine_->config().verbose > 0 ) {
    G4cout << "[g4marley] HP #" << rec.call_id << ' '
      << channel_label( kind_, info.topology ) << " on "
      << g4marley_pdg_label( info.target_pdg ) << " Ex=" << Ex << " MeV: "
      << status;
    if ( ran ) G4cout << "  " << rec.chain_string() << "  (" << rec.cpu_ms
      << " ms)";
    G4cout << G4endl;
  }

  info.status = status;
  rec.hp = std::move( info );
  if ( engine_->config().record ) recorder.add( std::move(rec) );
  return fs;
}

bool G4MarleyHPModel::replace_deexcitation( G4HadFinalState& fs,
  const std::vector< size_t >& drop, const G4MarleyDeexRecord& rec ) const
{
  // Look every particle up first, so that a failure leaves fs untouched
  std::vector< const G4ParticleDefinition* > defs;
  for ( const auto& prod : rec.products ) {
    const G4ParticleDefinition* def = particle_definition( prod.pdg );
    if ( !def ) return false;
    defs.push_back( def );
  }

  // Keep the evaluated hadrons. G4HadFinalState does not own its particles
  // (G4HadronicProcess later hands them to new G4Tracks), so the photons and
  // the residual dropped here must be deleted here.
  std::vector< G4HadSecondary > kept;
  for ( G4int i = 0; i < fs.GetNumberOfSecondaries(); ++i ) {
    G4HadSecondary* sec = fs.GetSecondary( i );
    if ( std::find(drop.begin(), drop.end(), static_cast< size_t >(i))
      != drop.end() ) delete sec->GetParticle();
    else kept.push_back( *sec );
  }
  fs.ClearSecondaries();
  for ( const auto& sec : kept ) fs.AddSecondary( sec );

  // MARLEY's photons and ground-state residual, already in ParticleHP's frame
  for ( size_t i = 0; i < rec.products.size(); ++i ) {
    fs.AddSecondary( new G4DynamicParticle(defs[i], rec.products[i].p4) );
    // Emission time after the interaction (tabulated level lifetimes)
    fs.GetSecondary( fs.GetNumberOfSecondaries() - 1 )->SetTime(
      rec.products[i].time_ns * ns );
  }
  return true;
}
