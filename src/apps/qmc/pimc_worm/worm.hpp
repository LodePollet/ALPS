/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2021-2026 by Jonas Greitemann, Nicolas Sadoune and Lode Pollet
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef worm_HPP
#define worm_HPP

#pragma once


#include "alps_lattice.hpp"
#include "worm.Element.hpp"
#include "model.hpp"
#include "random_streams.hpp"
#include <alps/mc/mcbase.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/hdf5/multi_array.hpp>
#include <alps/accumulators.hpp>
#include <alps/mc/api.hpp>
#include <alps/mc/stop_callback.hpp>

#include <random>
#include <vector>
#include <complex>
#include <list>
#include <numeric>
#include <time.h>
#include <iomanip>
#include <exception>
#include <cstdlib>
#include <fstream>


typedef boost::multi_array<double, 2> DMatrix;
typedef boost::multi_array<double, 2>::index DMatrix_index;

typedef boost::multi_array<double, 4> DTensor;
typedef boost::multi_array<double, 4>::index DTensor_index;


typedef boost::multi_array<int, 2> IMatrix;
typedef boost::multi_array<int, 2>::index IMatrix_index;




enum statistics_tag {
    impossible,
    rejected,
    accepted,
    total_attempted,
    statistics_count
};
namespace {
    const std::string statistics_names[] = {
        "impossible",
        "rejected",
        "accepted",
        "total_attempted"
    };
    const std::string update_names[] = {
        "insertworm",
        "moveworm",
        "insertkink",
        "deletekink",
        "glueworm",
    };
}


using namespace std;


// The parameters, which do not depend on ZC (worm.parameters.cpp).
namespace pimc_worm {
std::string code_name();
void define_parameters(alps::params & parameters);
}

// ZC is the largest number of neighbors of a site, the size of the
// associations of every diagram element.
template <std::size_t ZC>
class worm : public alps::mcbase {
public :
    using Element_t = Element<ZC>;
    using Diagram = Diagram_type<ZC>;
    using diagram_iterator = typename Diagram::iterator;
    using diagram_const_iterator = typename Diagram::const_iterator;
    static constexpr double tol = 1e-14;
    using StateType = model::StateType;
    using SiteType = alps_lattice::SiteType;
    using SiteIndex = alps_lattice::SiteIndex;
    using BondType = alps_lattice::BondType;
    using BondIndex = alps_lattice::BondIndex;
    static constexpr size_t zcmax = ZC;
  
  worm(parameters_type const & parms, std::size_t seed_offset = 0);
    
  static std::string code_name() { return pimc_worm::code_name(); }
    
  // ALPS overloads:
  static void define_parameters(parameters_type & parameters) { pimc_worm::define_parameters(parameters); }

  virtual void update() override;
  virtual void measure() override;
  void measure_corrfun();
  virtual double fraction_completed() const override;
  
  using alps::mcbase::save;
  virtual void save(alps::hdf5::archive & ar) const override;

  using alps::mcbase::load;
  virtual void load(alps::hdf5::archive & ar) override;
  
  bool is_not_close(const double val1, const double val2, const double tol=1e-10) const {
    bool answ = false;
    if (fabs(val1) > 1.) {
      if (fabs(val2) < 0.001) return true;
      if (fabs(1. - val1/val2) > tol) return true;
    }
    else {
      if (fabs(val1 - val2) > tol) return true;
    }
    return answ;
  }

  
  bool Metropolis(const double& x) {
 #ifdef DEBUGMODE
     if (x < 0 || std::isnan(x) ) {
       cerr << "x < 0 in Metropolis? " << x << "\n";
       char ch; cin >> ch;
     }
 #endif
     if (x >= 1) return (true);
     if (rnd(MyGenerator) < x) return (true);
     //if (random() < x) return (true);
     return (false);
   }

  // The weights: a coupling of the site or bond (site_c, bond_c) times an
  // occupation-number factor shared by all sites and bonds (model.hpp).
  double site_weight_diag(const SiteIndex s, const StateType n, const bool field = true) const {
    model::site_coupling const& c = site_c[s];
    double w = c.interaction * site_interaction_factor[n - nmin];
    if (field) w += c.field * site_field_factor[n - nmin];
    return w;
  }
  double bond_weight_diag(const SiteIndex s, const size_t dir, const StateType n, const StateType m) const {
    return bond_c[s][dir].diag * bond_diag_factor[n - nmin][m - nmin];
  }
  double bond_weight_offdiag(const SiteIndex s, const size_t dir, const StateType n1, const StateType n2,
                             const StateType m1, const StateType m2) const {
    return bond_c[s][dir].offdiag * bond_offdiag_factor[n1 - nmin][n2 - nmin][m1 - nmin][m2 - nmin];
  }

  double Diag_energy(const SiteIndex s, const StateType n, const size_t dir, const size_t m) {
    double d = site_weight_diag(s, n);
    if (nb[s][dir] != -1)
        d += bond_weight_diag(s, dir, n, m);
    return d;
  }

  double Diag_energy(const SiteIndex s, const StateType n, const vector<StateType>& snb) {
    double d = site_weight_diag(s, n);
    for (size_t m=0 ; m < snb.size(); m++) {
        if (nb[s][m] != -1)
            d += bond_weight_diag(s, m, n, snb[m]);
    }
    return d;
  }


  //void reset_measurements();
  void force_reset_statistics();
  // File of the periodic checkpoint in measure(); the MPI driver gives each
  // rank its own, as for the final checkpoint
  void set_checkpoint_file(const std::string& name) { checkpoint_file = name; }
  
  double calc_potential_energy_measure(bool with_chem_pot=true);
  double calc_potential_energy_nb();
  double calc_potential_energy_loc();
  
  int INSERTWORM();
  int MOVEWORM();
  int INSERTKINK();
  int DELETEKINK();
  int GLUEWORM();
  int PASSINTERACTION(const int, diagram_iterator);
  void PASS_DUMMY(const int, const SiteType);
  int UPDATE_DENSITYMATRIX();
  
  void output_final(const typename alps::results_type<worm>::type& results, alps::hdf5::archive& ar);
  void initialize();
  void test_conf();
  void print_update_statistics(std::ostream&) const;
  void print_params(std::ostream& os) const;
  void print_conf(ostream&) const;
  boost::multi_array<double,2> serialize_op_string() const;

  void measure_density_matrix();
  void update_hist();
#ifdef MATSUBARA_MEAS
  void measure_Gktau();
  void measure_G0tau();
#endif

protected:
  unsigned long sweeps;
  unsigned long thermalization_sweeps;
  unsigned long total_sweeps;
  size_t Nloop;
  size_t runtimelimit;
  int reset_statistics;
  std::string checkpoint_file;
  
  int MCdiag;
  
  enum update_tag {insertworm, moveworm, insertkink, deletekink, glueworm, update_count};
  enum counter_tag {WRITE, MEASURE, MEASURE2, TEST, SAMPLE_NUM};
  double update_prob_cuml[update_count];
  double update_prob[update_count];
private:
  void initialize_update_prob(update_tag begin, update_tag end);
  void initialize_update_prob();

    
private :
  double dtol;

  std::unique_ptr<alps_lattice> MyLatt;
  std::unique_ptr<model> MyModel;
  std::string ModelClassifierName;
  
  double beta;            // inverse temperature
  double E_off;           // energy offset, internal parameter of the code
  double C_worm, C_NBW;
  int canonical;          // canonical number of particles
  
  unsigned long Ntest;
  unsigned long Nsave;
  size_t Nmeasure, Nmeasure2;
  
  // internal variables
  unsigned long long nrvertex;
  long long number_of_particles;
  double Epot_measure, Epot_tot, Nprtcls;
  bool passed_dummy;
  std::vector<int> state; // occupation per site
  std::vector<Diagram> operator_string;
 
  // worm variables
  diagram_iterator worm_tail_it;  // iterator pointing to the tail
  diagram_iterator worm_head_it;  // iterator pointing to the head
  vector<diagram_iterator > dummy_it; // iterator pointing at dummy elements useful for measuring diag prop

  bool worm_diag;
  int worm_at_stop;
  int worm_passes_nb_kink;
  bool worm_meas_densmat;
  double worm_dtime;
  bool new_measurement;
public:
  unsigned long long dbg_global_call_count = 0;
private:
  
  void find_assoc_insert(const SiteIndex, diagram_iterator, const int );
  void find_assoc_delete(const SiteIndex, diagram_iterator );
  bool shift_right_kink(double&, double, double&);
  bool shift_left_kink(double&, double, double&);
  bool t_between(const double, const double, const double) const;
  void worm_left();
  void worm_right();
  void worm_pass_next();
  void worm_pass_prev();
  void worm_changedir_toleft();
  void worm_changedir_toright();
  void get_diaginfo_nb_pos(const SiteIndex s);
  void get_diaginfo_nb_neg(const SiteIndex s);
  
  // measurement variables
  double mZ_dns, mZ_state;
  double mZ, mG;
  double mZ_green;
  vector<double> av_dns;
  vector<double> av_state;
  vector<double> av_state_sq;
  vector<double> av_green;
  vector<double> time_green;

  alps_lattice::Direction mWinding;
  std::vector<std::array<alps_lattice::Direction, ZC>> winding_element; // [site][direction]
  bool periodic_bravais() const;
  // Density_Matrix and DensDens_CorrFun are measured on lattices periodic in
  // every direction, in the classes (b1, b2, r) of a pair of sites: their
  // basis indices in the unit cell and the displacement r of their cells
  // (relNumbering), at index (b1 * n_basis + b2) * n_cells + r.
  bool periodic_lattice() const;
  bool corr_measured = false;
  size_t corr_n_basis = 1, corr_n_cells = 0;
  size_t corr_class(SiteIndex s1, SiteIndex s2) const {
    return ((s1 % corr_n_basis) * corr_n_basis + s2 % corr_n_basis) * corr_n_cells + MyLatt->relNumbering(s1, s2);
  }
  
  DMatrix update_statistics;
  vector<double> nbtime;
  vector<double> dtime;
  vector<StateType> nbval;
  
  // lattice variables
  vector<vector<size_t>> zc;
  SiteIndex Nsites;
  IMatrix nb;
  IMatrix bond_index;
  IMatrix opposite_direction;

  StateType nmin,nmax;
  std::vector<double> state_eval;
  // Couplings of every site, and of the bond in every neighbor slot [s][dir]
  // (nb[s][dir] is the neighbor, bond_index[s][dir] the bond).
  std::vector<model::site_coupling> site_c;
  boost::multi_array<model::bond_coupling, 2> bond_c;
  // The gauge sign of every site, +1 or -1. A bond with a negative
  // off-diagonal coupling joins sites of opposite sign, one with a positive
  // coupling sites of equal sign; then U = prod_{sign_i = -1} exp(i pi n_i)
  // turns every off-diagonal coupling positive (bond_c holds |offdiag|), and
  // an off-diagonal correlation <b+_i b_j> of the model is
  // gauge_sign[i] gauge_sign[j] times that of the gauged one.
  std::vector<int> gauge_sign;
  void set_gauge();
  // Couplings of single sites and bonds from disorder_file (disorder.hpp);
  // the Green functions are then not measured, and Density_Matrix and
  // DensDens_CorrFun are averaged over translations.
  bool disordered = false;
  std::size_t disordered_sites = 0, disordered_bonds = 0;
  void set_disorder();
  // Occupation-number factors, indexed by n - nmin.
  std::vector<double> site_interaction_factor;
  std::vector<double> site_field_factor;
  DMatrix site_weight_offdiag;
  DMatrix bond_diag_factor;
  DTensor bond_offdiag_factor;
  bool range_check(const StateType n) {
    return ( (n >= nmin) && (n <= nmax));
  }

  double hist_dm_fac;
  std::vector<double> hist_densmat;
#ifdef MATSUBARA_MEAS
  size_t Nfreq;
  std::vector<double> hist_grtau_re;  // Nsites * Nfreq, indexed [r*Nfreq + n]
  std::vector<double> hist_grtau_im;
  size_t Ntau_bins;
  std::vector<double> hist_g0tau;     // Ntau_bins, direct binned G(k=0,tau) diagnostic
#endif
  std::vector<size_t> counter;
#ifdef CAN_WINDOW
  static constexpr double can_window = 0.1;  // fraction of the imaginary time above and below the worm tail in which the worm head can move
#endif
  
  mt19937 MyGenerator;
  uniform_real_distribution<double> rnd;
  
};


template <std::size_t ZC>
inline void worm<ZC>::get_diaginfo_nb_pos(const SiteIndex s) {
  diagram_iterator its, itp;
  for (size_t const& i : zc[s]) {
    SiteType snb = nb[s][i];
    its = worm_head_it->get_assoc(i);
    itp = its;
    if (itp == operator_string[snb].begin()) itp=operator_string[snb].end();
    --itp;
    if ( worm_head_it->time() == its->time() ) {
      ++its;
      if (its == operator_string[snb].end() ) its = operator_string[snb].begin();
      dtime[i] = its->time() - worm_head_it->time();
      if (dtime[i] <= 0.) dtime[i] += beta;
      nbtime[i] = its->time();
      nbval[i] = its->before();
    }
    else {
      nbtime[i] = its->time();
      dtime[i] = its->time() - worm_head_it->time();
      if (dtime[i] <= 0.) dtime[i] += beta;
      nbval[i] = its->before();
    }
  }
}

template <std::size_t ZC>
inline void worm<ZC>::get_diaginfo_nb_neg(const SiteIndex s) {
  diagram_iterator its, itp;
  for (size_t const& i : zc[s]) {
    SiteType  snb =  nb[s][i];
    its = worm_head_it->get_assoc(i);
    itp = its;
    if (itp == operator_string[snb].begin()) itp=operator_string[snb].end();
    --itp;
#ifdef DEBUGMODE
    cout << "\n" << i << "\t" << snb << "\t" << worm_head_it->time() << "\t" << itp->time() << "\t" << its->time() << "\n";
#endif
    nbtime[i] = itp->time();
    dtime[i] = worm_head_it->time() - itp->time();
    if (dtime[i] <= 0.) dtime[i] += beta;
    nbval[i] = itp->after();
#ifdef DEBUGMODE
    cout << i << "\n-\t" << dtime[i] << "\t" << its->time() << "\t" << itp->time()   << "\toccup : " << itp->after() << "\n";
#endif
  }
}


template <std::size_t ZC>
inline bool worm<ZC>::t_between(const double t0, const double t1, const double t2) const
// check if t0 is between t1 and t2, given that t1 happens before t2 (mod beta)
{
  if (t2 >t1)
  {
    if ((t2>=t0) && (t0 > t1)) return (true);
  }
  else
  {
    if ((t0 > t1) || (t0 <= t2)) return (true);
  }
  return (false);
}

#endif
