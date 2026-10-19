/// @file
/// @brief Compact CSV tables of what injected particles do in the argon

#pragma once

#include <fstream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "G4ThreeVector.hh"

class G4Event;
class G4Step;
class G4Track;

/// Writes CSV tables describing the secondary activity of every event
/// (--tally PREFIX). Units MeV, mm, ns; the injection point is the origin.
///
///  PREFIX_events.csv  one row per event (generator information)
///  PREFIX_prims.csv   one row per injected particle: elastic scatters,
///                     interactions, deposits and escapes in its lineage
///  PREFIX_ints.csv    one row per non-elastic hadronic interaction (incl.
///                     captures) and per decay, with position and ancestry
///  PREFIX_secs.csv    one row per particle produced in those rows
///  PREFIX_blips.csv   one row per energy-deposit cluster ("blip")
///
/// Every track carries a lineage from its parent:
///  * prim:   track ID of the injected particle it descends from
///  * iid:    last interaction (row in _ints) in its ancestry, 0 = none
///  * gen:    number of non-elastic hadronic interactions in its ancestry
///  * origin: what created it (see Origin), kept through EM processes, so a
///            Compton electron of a capture gamma has origin Interaction
///  * blip:   the deposit cluster its energy loss is added to
/// A charged track starts a new blip unless an EM process of a charged
/// parent made it (delta rays stay with their parent). So each Compton,
/// photo- and pair electron, each hadronic product and each injected charged
/// particle is a blip of its own. Energy deposited in the step of a neutral
/// particle (e.g. a nuclear recoil that was not made into a track) becomes a
/// one-step blip at the end of that step. Deposits are true energy loss: no
/// quenching, recombination or readout.
class SecondaryTally {

  public:

    enum Origin { kInjected = 0, kInteraction = 1, kElasticRecoil = 2,
      kRadioactiveDecay = 3, kDecay = 4 };

    SecondaryTally( const std::string& prefix, double min_blip_MeV );
    ~SecondaryTally();

    void begin_event( const G4Event* event );
    void end_event( const G4Event* event );
    void pre_track( const G4Track* track );
    void post_track( const G4Track* track );

    /// deex_ids: MARLEY call id of each secondary of this step (0 = not a
    /// MARLEY product), as matched by HistoryRecorder for the same step
    void step( const G4Step* step, const std::vector< long >& deex_ids );

  private:

    struct Lineage {
      int prim = 0;
      long iid = 0;
      int gen = 0;
      int origin = kInjected;
      long blip = -1;           // -1: no blip (neutral track)
    };

    struct Blip {
      int prim = 0;
      long iid = 0;
      int origin = kInjected;
      int seed_pdg = 0;
      std::string seed_proc;
      double t0_ns = 0.;
      G4ThreeVector start;
      double edep = 0.;
      G4ThreeVector weighted_pos; // sum of edep * step midpoint
      double extent = 0.;         // max distance of a deposit from start
    };

    struct Prim {
      int pdg = 0;
      double ke = 0.;
      long n_elastic = 0;       // hadronic elastic scatters in the lineage
      long n_inelastic = 0;     // non-elastic hadronic, except captures
      long n_capture = 0;       // nCapture and *CaptureAtRest
      long n_decay = 0;
      double rmax_elastic = 0.; // farthest elastic scatter from the origin
      double rmax_int = 0.;     // farthest non-elastic interaction
      double tmax_int = 0.;     // latest non-elastic interaction (ns)
      double edep = 0.;         // all energy deposited by the lineage
      double edep_recoil = 0.;  // ... of which by elastic nuclear recoils
      int n_escape = 0;         // tracks that left the world (no neutrinos)
      double e_escape = 0.;     // their kinetic energy
    };

    long new_blip( const Lineage& lin, int pdg, const std::string& proc,
      double t_ns, const G4ThreeVector& pos );
    void add_deposit( long blip, double edep, const G4ThreeVector& pos );

    double min_blip_MeV_;
    std::ofstream events_, prims_, ints_, secs_, blips_;

    int evt_ = -1;
    long next_iid_ = 0;
    std::vector< Blip > event_blips_;              // index = blip id
    std::map< int, Prim > event_prims_;            // key = prim track ID
    std::unordered_map< const G4Track*, Lineage > pending_; // secondaries
    Lineage cur_;                                  // track being stepped
};
