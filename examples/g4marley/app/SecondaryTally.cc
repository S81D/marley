/// @file
/// @brief Compact CSV tables of what injected particles do in the argon

#include <algorithm>
#include <set>

#include "G4Event.hh"
#include "G4HadronicInteraction.hh"
#include "G4HadronicProcess.hh"
#include "G4Material.hh"
#include "G4Nucleus.hh"
#include "G4ParticleDefinition.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

#include "AppActions.hh"
#include "SecondaryTally.hh"

namespace {

  // Marks a charged secondary whose blip is created when it starts tracking
  constexpr long NEW_BLIP = -2;

  // Names of the models of a hadronic process whose energy range covers the
  // projectile's kinetic energy, joined with '|' where ranges overlap (there
  // Geant4 picks one at random, e.g. NeutronHP/Bertini at 19.9-20 MeV).
  // G4HadronicProcess::GetHadronicInteraction(), which returns the model
  // actually used, is protected in Geant4 10.6.
  std::string model_names( const G4HadronicProcess& proc, double ke,
    const G4Material* mat )
  {
    std::string out;
    // GetHadronicInteractionList() is not const, but only reads here
    auto& models = const_cast< G4HadronicProcess& >( proc )
      .GetHadronicInteractionList();
    for ( const G4HadronicInteraction* m : models ) {
      if ( ke < m->GetMinEnergy() || ke > m->GetMaxEnergy() ) continue;
      if ( mat && m->IsBlocked(mat) ) continue;
      if ( !out.empty() ) out += '|';
      out += m->GetModelName();
    }
    std::replace( out.begin(), out.end(), ',', ';' ); // CSV-safe
    return out;
  }

  bool contains( const std::string& s, const char* part ) {
    return s.find( part ) != std::string::npos;
  }

}

SecondaryTally::SecondaryTally( const std::string& prefix,
  double min_blip_MeV ) : min_blip_MeV_( min_blip_MeV )
{
  events_.open( prefix + "_events.csv" );
  events_ << "evt,input_index,gen_iev,channel,Ev,cc,n_prim,KE_injected,"
    "edep,e_esc\n";
  prims_.open( prefix + "_prims.csv" );
  prims_ << "evt,prim,pdg,KE,n_el,n_inel,n_cap,n_decay,rmax_el,rmax_int,"
    "tmax_int,edep,edep_recoil,n_esc,e_esc\n";
  ints_.open( prefix + "_ints.csv" );
  ints_ << "evt,iid,parent_iid,prim,prim_pdg,gen,proc,kind,proj_pdg,proj_KE,"
    "tgt_Z,tgt_A,x,y,z,t,r,n_sec,n_marley,model\n";
  secs_.open( prefix + "_secs.csv" );
  secs_ << "evt,iid,pdg,KE,deex\n";
  blips_.open( prefix + "_blips.csv" );
  blips_ << "evt,bid,prim,iid,origin,seed_pdg,seed_proc,t0,edep,x,y,z,r,"
    "extent\n";
}

SecondaryTally::~SecondaryTally() = default;

void SecondaryTally::begin_event( const G4Event* event ) {
  evt_ = event->GetEventID();
  next_iid_ = 0;
  event_blips_.clear();
  event_prims_.clear();
  pending_.clear();
  cur_ = Lineage();
}

long SecondaryTally::new_blip( const Lineage& lin, int pdg,
  const std::string& proc, double t_ns, const G4ThreeVector& pos )
{
  Blip b;
  b.prim = lin.prim;
  b.iid = lin.iid;
  b.origin = lin.origin;
  b.seed_pdg = pdg;
  b.seed_proc = proc;
  b.t0_ns = t_ns;
  b.start = pos;
  event_blips_.push_back( b );
  return static_cast< long >( event_blips_.size() ) - 1;
}

void SecondaryTally::add_deposit( long blip, double edep,
  const G4ThreeVector& pos )
{
  Blip& b = event_blips_[ blip ];
  b.edep += edep;
  b.weighted_pos += edep * pos;
  b.extent = std::max( b.extent, (pos - b.start).mag() );
}

void SecondaryTally::pre_track( const G4Track* track ) {
  const int pdg = track->GetDefinition()->GetPDGEncoding();
  const bool charged = track->GetDefinition()->GetPDGCharge() != 0.;
  const G4ThreeVector pos = track->GetPosition()/mm;
  const double t = track->GetGlobalTime()/ns;

  if ( track->GetParentID() == 0 ) {
    cur_ = Lineage();
    cur_.prim = track->GetTrackID();
    Prim& p = event_prims_[ cur_.prim ];
    p.pdg = pdg;
    p.ke = track->GetKineticEnergy()/MeV;
    if ( charged ) cur_.blip = new_blip( cur_, pdg, "primary", t, pos );
    return;
  }

  auto it = pending_.find( track );
  if ( it != pending_.end() ) {
    cur_ = it->second;
    pending_.erase( it );
  }
  else cur_ = Lineage(); // not seen being created (should not happen)

  if ( cur_.blip == NEW_BLIP ) {
    const G4VProcess* creator = track->GetCreatorProcess();
    cur_.blip = new_blip( cur_, pdg, creator ? std::string(
      creator->GetProcessName() ) : std::string("none"), t, pos );
  }
}

void SecondaryTally::post_track( const G4Track* ) {
  cur_ = Lineage();
}

void SecondaryTally::step( const G4Step* step,
  const std::vector< long >& deex_ids )
{
  const G4Track* trk = step->GetTrack();
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4StepPoint* post = step->GetPostStepPoint();
  const G4VProcess* proc = post->GetProcessDefinedStep();
  const std::string pname = proc ? std::string( proc->GetProcessName() )
    : std::string( "none" );
  const G4ProcessType ptype = proc ? proc->GetProcessType() : fNotDefined;
  const auto* sec_vec = step->GetSecondaryInCurrentStep();
  const bool charged = trk->GetDefinition()->GetPDGCharge() != 0.;
  const G4TrackStatus status = trk->GetTrackStatus();
  const bool alive = ( status == fAlive || status == fStopButAlive
    || status == fSuspend );

  const G4ThreeVector pos = post->GetPosition()/mm;
  const double r = pos.mag();
  const double t = post->GetGlobalTime()/ns;
  Prim& pr = event_prims_[ cur_.prim ];

  // ---- What kind of step is this? ----
  enum class Kind { Other, Elastic, NonElastic, Decay };
  Kind kind = Kind::Other;
  if ( ptype == fHadronic ) {
    if ( contains(pname, "Elastic") && !contains(pname, "Inelastic") ) {
      kind = Kind::Elastic;
    }
    // A hadronic step that changed nothing (e.g. Bertini gave up) is not an
    // interaction
    else if ( !( sec_vec->empty() && alive
      && pre->GetKineticEnergy() == post->GetKineticEnergy()
      && pre->GetMomentumDirection() == post->GetMomentumDirection() ) )
    {
      kind = Kind::NonElastic;
    }
  }
  // RadioactiveDecay also kills stable ions at rest, with no products: that
  // is not a decay
  else if ( ptype == fDecay && !sec_vec->empty() ) kind = Kind::Decay;
  const bool radioactive = contains( pname, "Radioactiv" );

  if ( kind == Kind::Elastic ) {
    ++pr.n_elastic;
    pr.rmax_elastic = std::max( pr.rmax_elastic, r );
  }

  // ---- Interaction row and its products ----
  long iid = 0;
  if ( kind == Kind::NonElastic || kind == Kind::Decay ) {
    iid = ++next_iid_;
    const bool capture = ( pname == "nCapture" )
      || contains( pname, "CaptureAtRest" );
    const char* kind_name = "inel";
    if ( kind == Kind::Decay ) kind_name = radioactive ? "rdecay" : "decay";
    else if ( capture ) kind_name = "cap";

    if ( kind == Kind::Decay ) ++pr.n_decay;
    else {
      if ( capture ) ++pr.n_capture;
      else ++pr.n_inelastic;
      pr.rmax_int = std::max( pr.rmax_int, r );
      pr.tmax_int = std::max( pr.tmax_int, t );
    }

    int tZ = 0, tA = 0;
    std::string model;
    if ( const auto* hp = dynamic_cast< const G4HadronicProcess* >( proc ) ) {
      if ( const G4Nucleus* nuc = hp->GetTargetNucleus() ) {
        tZ = nuc->GetZ_asInt();
        tA = nuc->GetA_asInt();
      }
      model = model_names( *hp, pre->GetKineticEnergy(), pre->GetMaterial() );
    }
    std::set< long > calls;
    for ( long id : deex_ids ) if ( id != 0 ) calls.insert( id );

    ints_ << evt_ << ',' << iid << ',' << cur_.iid << ',' << cur_.prim << ','
      << pr.pdg << ',' << cur_.gen + ( kind == Kind::NonElastic ? 1 : 0 )
      << ',' << pname << ',' << kind_name << ','
      << trk->GetDefinition()->GetPDGEncoding() << ','
      << pre->GetKineticEnergy()/MeV << ',' << tZ << ',' << tA << ','
      << pos.x() << ',' << pos.y() << ',' << pos.z() << ',' << t << ',' << r
      << ',' << sec_vec->size() << ',' << calls.size() << ',' << model
      << '\n';

    for ( size_t i = 0; i < sec_vec->size(); ++i ) {
      const G4Track* s = ( *sec_vec )[ i ];
      secs_ << evt_ << ',' << iid << ',' << s->GetDefinition()->GetPDGEncoding()
        << ',' << s->GetKineticEnergy()/MeV << ','
        << ( i < deex_ids.size() ? deex_ids[i] : 0 ) << '\n';
    }
  }

  // ---- Lineage of the secondaries ----
  for ( const G4Track* s : *sec_vec ) {
    Lineage lin = cur_;
    const bool s_charged = s->GetDefinition()->GetPDGCharge() != 0.;
    lin.blip = s_charged ? NEW_BLIP : -1;
    switch ( kind ) {
      case Kind::NonElastic:
        lin.iid = iid;
        lin.gen = cur_.gen + 1;
        lin.origin = kInteraction;
        break;
      case Kind::Decay:
        lin.iid = iid;
        lin.origin = radioactive ? kRadioactiveDecay : kDecay;
        break;
      case Kind::Elastic:
        lin.origin = kElasticRecoil;
        break;
      case Kind::Other:
        // Delta rays and other EM products of a charged track stay in its
        // blip; products of a neutral track (Compton electrons, ...) start
        // their own
        if ( s_charged && charged && ptype == fElectromagnetic
          && cur_.blip >= 0 ) lin.blip = cur_.blip;
        break;
    }
    pending_[ s ] = lin;
  }

  // A projectile that survives a non-elastic interaction continues as a
  // product of it
  if ( kind == Kind::NonElastic && alive ) {
    cur_.iid = iid;
    cur_.gen += 1;
  }

  // ---- Energy deposits ----
  const double edep = step->GetTotalEnergyDeposit()/MeV;
  if ( edep > 0. ) {
    pr.edep += edep;
    if ( charged && cur_.blip >= 0 ) {
      add_deposit( cur_.blip, edep, 0.5*(pre->GetPosition()/mm + pos) );
      if ( cur_.origin == kElasticRecoil ) pr.edep_recoil += edep;
    }
    else {
      // Neutral track: a one-step blip where the step ended
      Lineage lin = cur_;
      if ( kind == Kind::Elastic ) lin.origin = kElasticRecoil;
      else if ( kind == Kind::NonElastic ) {
        lin.origin = kInteraction;
        lin.iid = iid;
      }
      long b = new_blip( lin, trk->GetDefinition()->GetPDGEncoding(), pname,
        t, pos );
      add_deposit( b, edep, pos );
      if ( lin.origin == kElasticRecoil ) pr.edep_recoil += edep;
    }
  }

  // ---- Leaving the world (neutrinos always do; they are not counted) ----
  const int apdg = std::abs( trk->GetDefinition()->GetPDGEncoding() );
  const bool neutrino = ( apdg == 12 || apdg == 14 || apdg == 16 );
  if ( post->GetStepStatus() == fWorldBoundary && !neutrino ) {
    ++pr.n_escape;
    pr.e_escape += post->GetKineticEnergy()/MeV;
  }
}

void SecondaryTally::end_event( const G4Event* event ) {
  // The event that finds the HepMC3 input exhausted has no primaries
  if ( event->GetNumberOfPrimaryVertex() == 0 ) return;
  double ke_in = 0., edep = 0., e_esc = 0.;
  for ( const auto& kv : event_prims_ ) {
    const Prim& p = kv.second;
    ke_in += p.ke;
    edep += p.edep;
    e_esc += p.e_escape;
    prims_ << evt_ << ',' << kv.first << ',' << p.pdg << ',' << p.ke << ','
      << p.n_elastic << ',' << p.n_inelastic << ',' << p.n_capture << ','
      << p.n_decay << ',' << p.rmax_elastic << ',' << p.rmax_int << ','
      << p.tmax_int << ',' << p.edep << ',' << p.edep_recoil << ','
      << p.n_escape << ',' << p.e_escape << '\n';
  }

  for ( size_t i = 0; i < event_blips_.size(); ++i ) {
    const Blip& b = event_blips_[ i ];
    if ( b.edep < min_blip_MeV_ ) continue;
    const G4ThreeVector c = b.weighted_pos / b.edep;
    blips_ << evt_ << ',' << i << ',' << b.prim << ',' << b.iid << ','
      << b.origin << ',' << b.seed_pdg << ',' << b.seed_proc << ','
      << b.t0_ns << ',' << b.edep << ',' << c.x() << ',' << c.y() << ','
      << c.z() << ',' << c.mag() << ',' << b.extent << '\n';
  }

  const auto& gen = CurrentGenEventInfo();
  auto attr = [&]( const char* key ) {
    auto it = gen.attrs.find( key );
    return it == gen.attrs.end() ? std::string() : it->second;
  };
  events_ << evt_ << ',' << gen.input_index << ',' << attr( "gen_iev" ) << ','
    << attr( "gen_channel" ) << ',' << attr( "gen_Ev" ) << ','
    << attr( "gen_cc" ) << ',' << event_prims_.size() << ',' << ke_in << ','
    << edep << ',' << e_esc << '\n';

  event_blips_.clear();
  event_prims_.clear();
  pending_.clear();
}
