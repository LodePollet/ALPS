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

#include "worm.hpp"
#include "disorder.hpp"
#include <cmath>
#include <set>

#include <alps/params/convenience_params.hpp>

#include <numeric>

std::string worm::code_name() {
    return "Simulation of the Bose-Hubbard or the XXZ model with the worm algorithm";
}

// Defines the parameters for the worm simulation
void worm::define_parameters(parameters_type & parameters) {
    // If the parameters are restored, they are already defined
    if (parameters.is_restored()) {
        return;
    }
    
    // Adds the parameters of the base class
    alps::mcbase::define_parameters(parameters);
    // Adds the convenience parameters (for save/load)
    // followed by the worm specific parameters
    alps::define_convenience_parameters(parameters)
        .description(worm::code_name())
        .define<size_t>("runtimelimit",         60,      "run time limit in seconds")
        .define<double>("beta",                 1.0,     "inverse temperature")
        .define<int>("sweeps",                  1000,    "maximum number of sweeps")
        .define<int>("thermalization",          200,     "number of sweeps for thermalization")
        .define<size_t>("seed",                 91,      "seed for random number generation")
        .define<double>("E_off",                1.0,     "energy offset (technical parameter in move update")
        .define<double>("C_worm",               2.0,     "weight factor of worm configurations vs diagonal configurations (technical parameter in insertworm/glueworm updates")
        .define<int>("canonical",               -1,       "-1 for grand-canonical measurement; a positive number indicates the canonical measurement at this value")
        .define<unsigned long>("Ntest",         10000,    "test configuration after this number of updates "  )
        .define<unsigned long>("Nsave",         100000,   "save configuration after this number of updates"   )
        .define<size_t>("Nmeasure",             1,        "measure O(1) observables after this number of updates"   )
        .define<size_t>("Nmeasure2",            1,        "measure O(N) observables after this number of updates"   )
        .define<double>("p_insertworm",         1.0,      "update probability to insert worm in diagonal configuration")
        .define<double>("p_moveworm",           0.3,      "update probability to move worm head around")
        .define<double>("p_insertkink",         0.2,      "update probability to insert kink at position of worm head")
        .define<double>("p_deletekink",         0.2,      "update probability tp remove kink at position of worm head")
        .define<double>("p_glueworm",           0.3,      "update_probability to glue worm head and tail together and go back to diagonal configuration")
        .define<double>("dtol_scale",           1.0,      "multiplier applied to the automatically computed floating-point time tolerance dtol (increase to mitigate rare chronology round-off errors)");

  
  
  LATTICE::Base::define_parameters(parameters);
  model::define_parameters(parameters);

  // The file is read once, at the start: its text is kept as a parameter, so
  // the run and its checkpoint keep the couplings even if the file changes.
  if (parameters.supplied("disorder"))
    throw std::runtime_error("disorder is set from disorder_file; give disorder_file");
  parameters.define<std::string>("disorder_file", "", "text file with the couplings of single sites and bonds")
            .define<std::string>("disorder", "", "the contents of disorder_file at the start of the run");
  if (!parameters["disorder_file"].as<std::string>().empty())
    parameters["disorder"] = pimc_worm_disorder::read_file(parameters["disorder_file"].as<std::string>());

#ifdef MATSUBARA_MEAS
  parameters.define<size_t>("Nfreq", 0, "number of non-negative bosonic Matsubara frequencies n for G(k,omega_n); 0 disables measurement");
  parameters.define<size_t>("Ntau_bins", 0, "number of imaginary-time bins over [0,beta) for the direct binned G(k=0,tau) diagnostic; 0 disables measurement");
#endif

  std::string ModelClassifierName = parameters["model"].as<std::string>();
  if ( ModelClassifierName == "BoseHubbard" ) {
    BoseHubbard::define_custom_model_parameters(parameters);
  }
  else if ( ModelClassifierName == "XXZ" ) {
    XXZ::define_custom_model_parameters(parameters);
  }
  else {
    throw std::runtime_error("Invalid Model \"" + ModelClassifierName + "\"");
  }

}


// Creates a new simulation.
// We always need the parameters and the seed as we need to pass it to
// the alps::mcbase constructor. We also initialize our internal state,
// mainly using values from the parameters.
worm::worm(parameters_type const & parameters, std::size_t seed_offset) : alps::mcbase(parameters, seed_offset)
    , sweeps(0)
    , thermalization_sweeps(int(parameters["thermalization"]))
    , total_sweeps(parameters["sweeps"])
    , runtimelimit(parameters["runtimelimit"])
    , reset_statistics(0)  // set to 1 by force_reset_statistics(); see worm.run.cpp / worm.run_mpi.cpp
                            // for the --reset-statistics CLI flag that triggers it on restore
                            // (this can't be an alps::params-defined parameter: it must apply
                            // when restoring from a checkpoint, which is exactly the case where
                            // define_parameters()/CLI overrides don't take effect -- see
                            // docs/reset_statistics_on_restore.md)
    , checkpoint_file(parameters["checkpoint"].as<std::string>())
    , beta(parameters["beta"])
    , E_off(parameters["E_off"])
    , C_worm(parameters["C_worm"])
    , canonical(parameters["canonical"])
    , Ntest(parameters["Ntest"])
    , Nsave(parameters["Nsave"])
    , Nmeasure(parameters["Nmeasure"])
    , Nmeasure2(parameters["Nmeasure2"])
    , update_statistics(boost::extents[statistics_tag::statistics_count][update_tag::update_count])
    , nbtime(zcmax+1)
    , dtime(zcmax+1)
    , nbval(zcmax)
    , MyGenerator(pimc_worm_rng::generator(std::size_t(parameters["seed"]), seed_offset))  // seed_offset: the MPI rank
{

  //set dtol
  int beta_int = int(beta);
  int bin_digits = 0;
  for (; beta_int > 0; beta_int >>= 1) bin_digits++;
  dtol = pow(2,-DBL_MANT_DIG+bin_digits) * double(parameters["dtol_scale"]);
  //dtol = 1e-14;
  std::cout << "# dtol : " << dtol << "\n";

  initialize_update_prob();

  {
#ifdef PIMC_WORM_ALPS_LATTICE
  MyLatt = unique_ptr<LATTICE>(new LATTICE(parameters));
#else
  size_t Lx = parameters["Lx"].as<size_t>();
  size_t Ly = parameters["Ly"].as<size_t>();
  size_t Lz = parameters["Lz"].as<size_t>();
  bool pbcx = parameters["pbcx"].as<bool>();
  bool pbcy = parameters["pbcy"].as<bool>();
  bool pbcz = parameters["pbcz"].as<bool>();
  MyLatt = unique_ptr<LATTICE>(new LATTICE(Lx, Ly, Lz, pbcx, pbcy, pbcz));
#endif
#ifdef DEBUGMODE
  MyLatt->print();
#endif
  }

  Nsites = MyLatt->get_Nsites();
  winding_element.resize(Nsites);
  zc.resize(Nsites);
  nb.resize(boost::extents[Nsites][zcmax]);
  bond_index.resize(boost::extents[Nsites][zcmax]);
  opposite_direction.resize(boost::extents[Nsites][zcmax]);

  for (SiteIndex s = 0; s < Nsites; s++) {
    for (size_t d = 0; d < zcmax; ++d) {
      if (MyLatt->has_neighbor(s,d)) {
        zc[s].push_back(d);
        nb[s][d] = MyLatt->nb(s,d);
        opposite_direction[s][d] = MyLatt->get_opposite_direction(s, nb[s][d]);
        bond_index[s][d] = MyLatt->get_bond_index(s,d);
#ifdef PIMC_WORM_ALPS_LATTICE
        winding_element[s][d] = MyLatt->winding_vector(s,d);
#else
        winding_element[s][d] = MyLatt->directions()[d];
#endif
      }
      else { //-1 means non existent
        nb[s][d] = -1;
        opposite_direction[s][d] = -1;
        bond_index[s][d] = -1;
      }
    }
  }

  ModelClassifierName = parameters["model"].as<std::string>();
  if (ModelClassifierName == "BoseHubbard") {
    MyModel = unique_ptr<BoseHubbard>(new BoseHubbard(parameters));
    hist_dm_fac = 1.;
  }
  else if (ModelClassifierName == "XXZ") {
    MyModel = unique_ptr<XXZ>(new XXZ(parameters));
    hist_dm_fac = 2.;
  }
  else {
    throw std::runtime_error("Invalid Model \"" + ModelClassifierName + "\"");
  }

  // The couplings of every site and of the bond in every neighbor slot, from
  // the site and bond types of the lattice.
  {
    std::set<int> site_types, bond_types;
    for (SiteIndex s = 0; s < Nsites; s++) {
      site_types.insert(MyLatt->site_type(s));
      for (size_t const d : zc[s]) bond_types.insert(MyLatt->bond_type(s, d));
    }
    MyModel->set_types(parameters, site_types, bond_types);
    site_c.resize(Nsites);
    bond_c.resize(boost::extents[Nsites][zcmax]);
    for (SiteIndex s = 0; s < Nsites; s++) {
      site_c[s] = MyModel->site_couplings(MyLatt->site_type(s));
      for (size_t d = 0; d < zcmax; ++d)
        bond_c[s][d] = (nb[s][d] != -1 ? MyModel->bond_couplings(MyLatt->bond_type(s, d)) : model::bond_coupling{0., 0.});
    }
    set_disorder();  // before the gauge, which must see the signs of the file's couplings
    set_gauge();
  }


#ifdef CAN_WINDOW
  if (canonical < 0)
    throw std::runtime_error("canonical value cannot be negative when CAN_WINDOW flag is set.");
#else
  // without the window the simulation is grand-canonical, whatever canonical says
  if (canonical >= 0)
    throw std::runtime_error("canonical = " + std::to_string(canonical) + " needs pimc_worm built with "
                             "PIMC_WORM_CWINDOW=ON; this build is grand-canonical, so set canonical = -1 "
                             "(a run restored from a checkpoint keeps its canonical and must be started anew)");
#endif
  if (Nsites * MyModel->get_nmax() < canonical)
    throw std::runtime_error("canonical value should not be larger than Nsites * nmax.");


  measurements
    << alps::accumulators::LogBinningAccumulator<double >("Total_Energy")
    << alps::accumulators::LogBinningAccumulator<double >("Kinetic_Energy")
    << alps::accumulators::LogBinningAccumulator<double >("Potential_Energy")
    << alps::accumulators::LogBinningAccumulator<double >("Potential_Energy_slice")
    << alps::accumulators::LogBinningAccumulator<double >("Number_of_particles")
    << alps::accumulators::LogBinningAccumulator<double >("Number_of_particles_squared")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Density_Distribution")
    // The names ALPS's older worm code (worms) uses, for pyalps scripts
    << alps::accumulators::LogBinningAccumulator<double >("Energy")
    << alps::accumulators::LogBinningAccumulator<double >("Density")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Density_Matrix")
    //<< alps::accumulators::LogBinningAccumulator<vector<double> >("Density_Matrix2")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("DensDens_CorrFun")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Winding_number_squared")
    << alps::accumulators::LogBinningAccumulator<double >("Stiffness")
#ifdef MATSUBARA_MEAS
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Greenfun_k_omega_re")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Greenfun_k_omega_im")
    << alps::accumulators::LogBinningAccumulator<vector<double> >("Greenfun_k0_tau_binned")
#endif
  ;
  corr_measured = periodic_lattice();
  corr_n_basis = MyLatt->get_nbasis();
  corr_n_cells = Nsites / corr_n_basis;
  hist_densmat.assign(corr_measured ? corr_n_basis * corr_n_basis * corr_n_cells : 0, 0.);

#ifdef MATSUBARA_MEAS
  Nfreq = parameters["Nfreq"].as<size_t>();
  if (Nfreq > 0 && MyLatt->get_dim() > 2)  // fft2d transforms x and y only
    throw std::runtime_error("Nfreq > 0 needs a lattice of one or two dimensions: G(k, omega_n) "
                             "has no Fourier transform in three; set Nfreq = 0");
  if (Nfreq > 0) {
    hist_grtau_re.assign((size_t)Nsites * Nfreq, 0.);
    hist_grtau_im.assign((size_t)Nsites * Nfreq, 0.);
  }

  Ntau_bins = parameters["Ntau_bins"].as<size_t>();
  if (Ntau_bins > 0) {
    hist_g0tau.assign(Ntau_bins, 0.);
  }
#endif
  
  
  nmax = MyModel->get_nmax();
  nmin = MyModel->get_nmin();
  site_interaction_factor.resize(nmax - nmin + 1);
  site_field_factor.resize(nmax - nmin + 1);
  bond_diag_factor.resize(boost::extents[nmax - nmin + 1][nmax - nmin + 1]);
  site_weight_offdiag.resize(boost::extents[nmax - nmin + 1][nmax - nmin + 1]);
  bond_offdiag_factor.resize(boost::extents[nmax - nmin + 1][nmax - nmin + 1][nmax - nmin + 1][nmax - nmin + 1]);
  for (StateType n = 0; n < nmax - nmin + 1; n++ ) {
    site_interaction_factor[n] = MyModel->site_interaction(n + nmin);
    site_field_factor[n] = MyModel->site_field(n + nmin);
    for (StateType m = 0; m < nmax - nmin + 1; m++ ) {
      bond_diag_factor[n][m] = MyModel->bond_diag(n + nmin, m + nmin);
      site_weight_offdiag[n][m] = MyModel->site_offdiag(n+nmin, m+nmin);
      for (StateType k = 0; k < nmax - nmin + 1; k++ ) {
        for (StateType l = 0; l < nmax - nmin + 1; l++ ) {
          bond_offdiag_factor[n][m][k][l] = MyModel->bond_offdiag(n+nmin, m+nmin,k+nmin,l+nmin);
        }
      }
    }
  }
  
  state_eval.resize(MyModel->get_nmax() + 1);
  for (StateType i = MyModel->get_nmin(); i <= MyModel->get_nmax(); i++) {
    state_eval[i] = MyModel->stateval(i);
  }
  
  C_NBW = C_worm / (Nsites * beta);
  operator_string.resize(Nsites + 1);
  dummy_it.resize(Nsites + 1);
  worm_tail_it = operator_string[0].end();
  worm_head_it = operator_string[0].end();

  state.resize(Nsites);
  av_dns.resize(Nsites);
  av_state.resize(Nsites);
  av_state_sq.resize(Nsites);
    
  MCdiag = 0;
 
  counter.resize(counter_tag::SAMPLE_NUM + 1);
  for (size_t j=0; j < counter.size(); j++) counter[j] = 0;
  
}



void worm::initialize_update_prob() {
  initialize_update_prob(insertworm, moveworm);
  initialize_update_prob(moveworm, update_count);
}


void worm::initialize_update_prob(update_tag begin, update_tag end) {
  double norm = 0.;
  for (size_t upd = begin; upd < end; ++upd) {
    if (parameters.defined("p_" + update_names[upd])) {
      
      update_prob[upd] = double(parameters["p_" + update_names[upd]]);
      if (update_prob[upd] < 0) {
        throw std::runtime_error("Negative update probability: "
                                         + update_names[upd]);
      }
    }
    else {
      update_prob[upd] = 0.;
    }
    norm += update_prob[upd];
  }
  if (abs(norm - 1.) > 1e-10) {
    std::cerr << "Update probabilities do not add up to one.\n"
              << "Renormalizing..." << std::endl;
    for (size_t upd = begin; upd < end; ++upd) {
      update_prob[upd] /= norm;
      parameters["p_" + update_names[upd]] = update_prob[upd];
    }
  }
  norm = 0.;
  for (size_t upd = begin; upd < end; ++upd) {
    norm += update_prob[upd];
    update_prob_cuml[upd] = norm;
  }
}



void worm::initialize() {
  worm_diag = true;
  worm_at_stop = 0;
  worm_passes_nb_kink = 0;
  worm_dtime = 0.;
  new_measurement = true;
  worm_meas_densmat = false;
  mWinding = LATTICE::Direction::Zero();
  nrvertex = 0;
  Epot_measure = 0;



#ifdef CAN_WINDOW
  for (SiteType s = 0; s < Nsites; s++) {
      state[s] = canonical / Nsites;
      if (s < canonical % Nsites) ++state[s];
  }
  number_of_particles = canonical;
#else
  for (SiteType s = 0; s < Nsites; s++)
    state[s] = 1;
  number_of_particles = Nsites;
#endif
  
  // insert dummy elements on all sites, keeping the code simpler and making a line of where to measure diag properties
  Nprtcls = 0.;
  for (SiteIndex i = 0; i < Nsites; i++) {
    Element_t new_elem(state[i],state[i], i,  beta, 0);
    dummy_it[i] = operator_string[i].insert(operator_string[i].end(), new_elem);
    Nprtcls += dummy_it[i]->before() * beta;
  }
  //Fictitious site at the end (index -1) for empty associations
  //only used for non-uniform coordination number
  dummy_it[Nsites] = (operator_string[Nsites].insert(operator_string[Nsites].end(), 
                                Element(0, 0, -1, beta, 0)));
  //Assoc is set to dummy_it.end()-1 (i.e. the fictitious site) if neighbor along direction index j doesn't exist
  for (SiteIndex i = 0; i < Nsites; i++) {
    for (size_t j = 0; j < zcmax; j++) {
      if (MyLatt->has_neighbor(i,j))
        dummy_it[i]->set_assoc(j, dummy_it[nb[i][j]]);
      else
        dummy_it[i]->set_assoc(j, *(dummy_it.end() - 1));
    }
  }
  worm_head_it = dummy_it[0];
  worm_tail_it = dummy_it[0];

  //initialize Epot_measure
  for (SiteType j = 0; j < Nsites; j++) {
    int n = dummy_it[j]->before();
    Epot_measure +=  site_weight_diag(j, n);
    for (size_t const &iz : zc[j])
      Epot_measure += 0.5 * bond_weight_diag(j, iz, n, dummy_it[nb[j][iz]]->before());
  }
  
  Epot_tot = calc_potential_energy_nb() + calc_potential_energy_loc();
  std::cout << "# Potential Energy tot : " << Epot_tot << endl;
  std::cout << "# Finished intializing.\n";

}


void worm::measure() {
  ++sweeps;
  if (sweeps < thermalization_sweeps) return;
  if (sweeps == thermalization_sweeps) {
    for (size_t i=0; i < hist_densmat.size(); i++) hist_densmat[i] = 0;
#ifdef MATSUBARA_MEAS
    std::fill(hist_grtau_re.begin(), hist_grtau_re.end(), 0.);
    std::fill(hist_grtau_im.begin(), hist_grtau_im.end(), 0.);
    std::fill(hist_g0tau.begin(), hist_g0tau.end(), 0.);
#endif
    return;
  }

  counter[counter_tag::WRITE]++;
  counter[counter_tag::MEASURE]++;
  counter[counter_tag::MEASURE2]++;
  counter[counter_tag::TEST]++;

  if(counter[counter_tag::MEASURE] >= Nmeasure) {
    counter[counter_tag::MEASURE] = 0;
    double Ek = nrvertex/beta * (-1.);
    vector<double> wsq(MyLatt->get_dim(), 0);
    for (size_t i=0; i < wsq.size(); i++) {
      wsq[i] = mWinding[i] * mWinding[i] / (MyLatt->get_Ls(i) * MyLatt->get_Ls(i) * 1.);
    }
    measurements["Kinetic_Energy"] << Ek;
    // Potential_Energy averages over imaginary time; Potential_Energy_slice is
    // that of the slice at tau = 0, kept as a cross-check (design note 5b).
    measurements["Potential_Energy"] << Epot_tot;
    measurements["Potential_Energy_slice"] << Epot_measure;
    measurements["Total_Energy"] << Epot_tot + Ek;
    measurements["Number_of_particles"] << number_of_particles * 1.;
    measurements["Number_of_particles_squared"] << number_of_particles * number_of_particles * 1.;
    measurements["Energy"] << Epot_tot + Ek;
    measurements["Density"] << number_of_particles * 1. / Nsites;
    // a graph has no lattice directions, and a measurement of size 0
    // cannot be saved
    if (!wsq.empty())
      measurements["Winding_number_squared"] << wsq;
    // sum_d <W_d^2> / (d beta) over the d periodic directions (open ones
    // have no windings): the superfluid stiffness in 2D, to be multiplied by
    // L^(2-d) otherwise. worms divides by the lattice dimension instead.
    size_t n_periodic = 0;
    for (size_t d = 0; d < wsq.size(); ++d) n_periodic += MyLatt->is_periodic(d);
    if (n_periodic > 0)
      measurements["Stiffness"] << std::accumulate(wsq.begin(), wsq.end(), 0.) / (n_periodic * beta);
  }
    
  if(counter[counter_tag::MEASURE2] >= Nmeasure2) {
    counter[counter_tag::MEASURE2] = 0;
    measure_corrfun();
    Epot_measure = calc_potential_energy_measure();
  }

  if (counter[counter_tag::TEST] >= Ntest) {
    std::cout << "\n# Testing...";
    try {
      test_conf();
      std::cout << "\n# Testing OK...\n";
      counter[counter_tag::TEST] = 0;
    }
    catch (const std::exception& e) {
      std::cerr << e.what() << std::endl;
      exit(1);
    }
    counter[counter_tag::TEST] = 0;
  }

  if (counter[counter_tag::WRITE] >= Nsave) {
    save(checkpoint_file);
    counter[counter_tag::WRITE] = 0;
  }
}

void worm::force_reset_statistics() {
  if (sweeps > thermalization_sweeps) {
    for (size_t i=0; i < counter.size(); i++) counter[i] = 0;
    reset(measurements["Total_Energy"]);
    reset(measurements["Kinetic_Energy"]);
    reset(measurements["Potential_Energy"]);
    reset(measurements["Potential_Energy_slice"]);
    reset(measurements["Number_of_particles"]);
    reset(measurements["Number_of_particles_squared"]);
    reset(measurements["Density_Distribution"]);
    reset(measurements["Energy"]);
    reset(measurements["Density"]);
    reset(measurements["Density_Matrix"]);
    //reset(measurements["Density_Matrix2"]);
    reset(measurements["DensDens_CorrFun"]);
    reset(measurements["Winding_number_squared"]);
    reset(measurements["Stiffness"]);
#ifdef MATSUBARA_MEAS
    reset(measurements["Greenfun_k_omega_re"]);
    reset(measurements["Greenfun_k_omega_im"]);
    reset(measurements["Greenfun_k0_tau_binned"]);
    std::fill(hist_grtau_re.begin(), hist_grtau_re.end(), 0.);
    std::fill(hist_grtau_im.begin(), hist_grtau_im.end(), 0.);
    std::fill(hist_g0tau.begin(), hist_g0tau.end(), 0.);
#endif
    for (size_t i=0; i < hist_densmat.size(); i++) hist_densmat[i] = 0;
  }
  for (size_t i=0; i < statistics_tag::statistics_count; i++) {
    for (size_t j=0; j < update_tag::update_count; j++) update_statistics[i][j] = 0;
  }
  sweeps = thermalization_sweeps;
  reset_statistics = 1;  // informational only, for print_params()
}

#ifdef MATSUBARA_MEAS
namespace {
// Naive O(n^2) DFT (forward exponent: -2πi k n / N), used when n is not a
// power of 2. Lattice sizes here are small (worm diagram cost dominates),
// so the asymptotics don't matter.
static void dft1d_naive(std::vector<std::complex<double>>& a) {
    const int n = static_cast<int>(a.size());
    std::vector<std::complex<double>> out(n, std::complex<double>(0.0, 0.0));
    for (int k = 0; k < n; k++) {
        const double ang = -2.0 * M_PI * k / n;
        const std::complex<double> wk(std::cos(ang), std::sin(ang));
        std::complex<double> w(1.0, 0.0);
        for (int j = 0; j < n; j++) {
            out[k] += a[j] * w;
            w *= wk;
        }
    }
    a.swap(out);
}

// In-place radix-2 Cooley-Tukey DIT FFT (forward exponent: -2πi k n / N).
// Requires a.size() to be a power of 2; falls back to dft1d_naive otherwise.
static void fft1d(std::vector<std::complex<double>>& a) {
    const int n = static_cast<int>(a.size());
    if (n & (n - 1)) {
        dft1d_naive(a);
        return;
    }
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        const double ang = -2.0 * M_PI / len;
        const std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (int j = 0; j < len / 2; j++) {
                std::complex<double> u = a[i + j], v = a[i + j + len/2] * w;
                a[i + j]         = u + v;
                a[i + j + len/2] = u - v;
                w *= wlen;
            }
        }
    }
}

// Separable 2D FFT, data in row-major order (outer index = y, inner = x).
static void fft2d(std::vector<std::complex<double>>& data, size_t Lx, size_t Ly) {
    std::vector<std::complex<double>> buf;
    buf.reserve(std::max(Lx, Ly));
    buf.resize(Lx);
    for (size_t y = 0; y < Ly; y++) {
        for (size_t x = 0; x < Lx; x++) buf[x] = data[y * Lx + x];
        fft1d(buf);
        for (size_t x = 0; x < Lx; x++) data[y * Lx + x] = buf[x];
    }
    buf.resize(Ly);
    for (size_t x = 0; x < Lx; x++) {
        for (size_t y = 0; y < Ly; y++) buf[y] = data[y * Lx + x];
        fft1d(buf);
        for (size_t y = 0; y < Ly; y++) data[y * Lx + x] = buf[y];
    }
}
} // anonymous namespace
#endif

// Translation-invariant estimators (the Green functions) need a single-site
// unit cell, no disorder and a lattice periodic in every direction.
bool worm::periodic_bravais() const {
  if (disordered) return false;  // couplings of single sites or bonds break translation symmetry
  return MyLatt->get_nbasis() == 1 && periodic_lattice();
}

// Lattices periodic in every direction, not a graph.
bool worm::periodic_lattice() const {
  if (MyLatt->get_dim() == 0) return false;
  for (size_t d = 0; d < MyLatt->get_dim(); ++d)
    if (!MyLatt->is_periodic(d)) return false;
  return true;
}

void worm::measure_corrfun() {
  // The density of every site, on any lattice.
  vector<double> dens_distr(Nsites);
  for (auto i=0; i < Nsites; i++) dens_distr[i] = state_eval[dummy_it[i]->before()];
  measurements["Density_Distribution"] << dens_distr;

#ifdef MATSUBARA_MEAS
  // G(k, omega_n) Matsubara measurement
  if (Nfreq > 0 && periodic_bravais()) {
    const size_t Lx = MyLatt->get_Ls(0);
    const size_t Ly = (MyLatt->get_dim() > 1 ? MyLatt->get_Ls(1) : 1);
    const double norm = hist_dm_fac / Nmeasure2;
    vector<double> gk_re((size_t)Nsites * Nfreq);
    vector<double> gk_im((size_t)Nsites * Nfreq);
    std::vector<std::complex<double>> buf((size_t)Nsites);
    for (size_t n = 0; n < Nfreq; n++) {
      for (size_t r = 0; r < (size_t)Nsites; r++)
        buf[r] = std::complex<double>(hist_grtau_re[r*Nfreq + n],
                                      hist_grtau_im[r*Nfreq + n]) * norm;
      fft2d(buf, Lx, Ly);
      for (size_t k = 0; k < (size_t)Nsites; k++) {
        gk_re[k*Nfreq + n] = buf[k].real() * Nsites;
        gk_im[k*Nfreq + n] = buf[k].imag() * Nsites;
      }
    }
    std::fill(hist_grtau_re.begin(), hist_grtau_re.end(), 0.);
    std::fill(hist_grtau_im.begin(), hist_grtau_im.end(), 0.);
    measurements["Greenfun_k_omega_re"] << gk_re;
    measurements["Greenfun_k_omega_im"] << gk_im;
  }

  // Direct binned G(k=0, tau) diagnostic (bypasses the Fourier transform
  // entirely -- sums over all r with equal weight, since e^{-i*0*r}=1).
  if (Ntau_bins > 0 && periodic_bravais()) {
    const double dtau_bin = beta / Ntau_bins;
    vector<double> g0tau(Ntau_bins);
    for (size_t i = 0; i < Ntau_bins; i++) {
      g0tau[i] = hist_g0tau[i] * hist_dm_fac / Nmeasure2 / dtau_bin * Nsites;
    }
    std::fill(hist_g0tau.begin(), hist_g0tau.end(), 0.);
    measurements["Greenfun_k0_tau_binned"] << g0tau;
  }
#endif

  // The correlation functions need periodic boundaries in every direction;
  // see corr_class for their layout.
  if (!corr_measured) return;
  vector<double> hist_dd(hist_densmat.size(), 0.);
  if (!disordered) {
    // From the sites of one cell: the other cells are equivalent.
    for (SiteIndex b = 0; b < static_cast<SiteIndex>(corr_n_basis); b++)
      for (SiteIndex i = 0; i < Nsites; i++)
        hist_dd[corr_class(b, i)] = state_eval[dummy_it[b]->before()] * state_eval[dummy_it[i]->before()];
  }
  else {
    // Averaged over the cells, which are not equivalent.
    for (SiteIndex j = 0; j < Nsites; j++)
      for (SiteIndex i = 0; i < Nsites; i++)
        hist_dd[corr_class(j, i)] += state_eval[dummy_it[j]->before()] * state_eval[dummy_it[i]->before()];
    for (double& x : hist_dd) x /= corr_n_cells;
  }

  // Each class holds n_cells pairs of the Nsites the worm's head visits.
  vector<double> hist_dm(hist_densmat.size());
  for (size_t i=0; i < hist_dm.size(); i++) {
    hist_dm[i] = hist_densmat[i] * hist_dm_fac / Nmeasure2 * corr_n_basis;
  }

  measurements["Density_Matrix"] << hist_dm;
  measurements["DensDens_CorrFun"] << hist_dd;
  for (size_t i=0; i < hist_densmat.size(); i++) hist_densmat[i] = 0;
}


// Overrides site_c and bond_c with the couplings of the parameter
// `disorder`, the text of disorder_file. A bond line sets both of the bond's
// neighbor slots.
void worm::set_disorder() {
  if (!parameters.exists("disorder")) return;  // a checkpoint from before disorder_file
  std::string const text = parameters["disorder"].as<std::string>();
  if (text.empty() && parameters["disorder_file"].as<std::string>().empty()) return;
  std::string const name = "disorder_file " + parameters["disorder_file"].as<std::string>();
  auto const values = pimc_worm_disorder::parse(text, name, Nsites, MyModel->site_coupling_names(),
                                                MyModel->bond_coupling_names());
  for (auto const& site : values.sites)
    for (auto const& c : site.second)
      (c.first == 0 ? site_c[site.first].interaction : site_c[site.first].field) = c.second;
  for (auto const& bond : values.bonds) {
    SiteIndex const i = bond.first.first, j = bond.first.second;
    std::vector<size_t> slots;
    for (size_t const d : zc[i])
      if (nb[i][d] == j) slots.push_back(d);
    std::string const b = std::to_string(i) + "-" + std::to_string(j);
    if (slots.empty())
      throw std::runtime_error(name + ": sites " + std::to_string(i) + " and " + std::to_string(j)
                               + " are not neighbors, so there is no bond " + b);
    if (slots.size() > 1)
      throw std::runtime_error(name + ": sites " + std::to_string(i) + " and " + std::to_string(j)
                               + " are joined by more than one bond (a lattice this small wraps around), so a "
                                 "line for bond " + b + " is ambiguous");
    size_t const d = slots.front();
    size_t const back = opposite_direction[i][d];
    for (auto const& c : bond.second) {
      (c.first == 0 ? bond_c[i][d].diag : bond_c[i][d].offdiag) = c.second;
      (c.first == 0 ? bond_c[j][back].diag : bond_c[j][back].offdiag) = c.second;
    }
  }
  disordered = true;
  disordered_sites = values.sites.size();
  disordered_bonds = values.bonds.size();
}

// Signs every site so that each bond's off-diagonal coupling times the signs
// of its two sites is positive, and takes the absolute value of the
// couplings (see gauge_sign). The signs are found by a breadth-first search
// over the bonds with a nonzero coupling; a closed loop of bonds whose
// couplings have a negative product (antiferromagnetic exchange on a
// triangle, or on a periodic chain of odd length) cannot be signed: that is a
// sign problem, and it is refused.
void worm::set_gauge() {
  gauge_sign.assign(Nsites, 0);
  for (SiteIndex root = 0; root < Nsites; ++root) {
    if (gauge_sign[root]) continue;
    gauge_sign[root] = 1;
    std::vector<SiteIndex> queue{root};
    for (size_t q = 0; q < queue.size(); ++q) {
      const SiteIndex s = queue[q];
      for (size_t const d : zc[s]) {
        const double c = bond_c[s][d].offdiag;
        if (c == 0) continue;
        const SiteIndex t = nb[s][d];
        const int sign = c > 0 ? gauge_sign[s] : -gauge_sign[s];
        if (!gauge_sign[t]) {
          gauge_sign[t] = sign;
          queue.push_back(t);
        }
        else if (gauge_sign[t] != sign)
          throw std::runtime_error("The " + MyModel->offdiag_name() + " couplings have a negative product around a "
                                   "closed loop of bonds (through sites " + std::to_string(s) + " and "
                                   + std::to_string(t) + ", counted from 0), as antiferromagnetic exchange on a triangle or on a "
                                   "periodic chain of odd length: no gauge makes their weights positive (a sign "
                                   "problem), so pimc_worm cannot simulate them");
      }
    }
  }
  for (SiteIndex s = 0; s < Nsites; ++s)
    for (size_t d = 0; d < zcmax; ++d) bond_c[s][d].offdiag = std::abs(bond_c[s][d].offdiag);
}

void worm::measure_density_matrix() {
  if (!corr_measured) return;
  size_t const dd = corr_class(worm_head_it->link(), worm_tail_it->link());
  if (worm_head_it->link() != worm_tail_it->link()) {
    hist_densmat[dd] += gauge_sign[worm_head_it->link()] * gauge_sign[worm_tail_it->link()] / (C_worm);
  }
  else if (ModelClassifierName == "XXZ") {
    // Both orders count half: <S+ S- + S- S+> = 2 <Sx Sx + Sy Sy>, the
    // transverse spin correlation of the off-site entries (see the README).
    hist_densmat[dd] += 0.5 / (C_worm);
  }
  else {
    // Head and tail on one site at one time are b+ b (inner = outer - 1,
    // weight n) or b b+ (inner = outer + 1, weight n + 1, so it counts
    // n / (n + 1)); both estimate <b+ b> = n. Each counts half where both
    // exist. At the highest occupation only b+ b exists and at the lowest
    // only b b+, so there the one that exists counts in full.
    const int outer_dens = (worm_at_stop == +1 ? worm_tail_it->before() : worm_tail_it->after());
    const int inner_dens = (worm_at_stop == +1 ? worm_tail_it->after() : worm_tail_it->before());
    const bool both = range_check(outer_dens + 1) && range_check(outer_dens - 1);
    const double share = (both ? 0.5 : 1.) / C_worm;
    hist_densmat[dd] += (outer_dens > inner_dens ? share : share * outer_dens / inner_dens);
  }
}

#ifdef MATSUBARA_MEAS
void worm::measure_Gktau() {
  if (Nfreq == 0) return;
  if (!periodic_bravais()) return;
  // r = r_tail - r_head, consistent with measure_density_matrix convention
  size_t r = (size_t)MyLatt->relNumbering(worm_head_it->link(), worm_tail_it->link());
  const double inv_Cworm = gauge_sign[worm_head_it->link()] * gauge_sign[worm_tail_it->link()] / C_worm;


  double fractpart, intpart;
  double dt = Nprtcls/beta;
  fractpart = modf(dt, &intpart);
  double dtau = fractpart * beta;

  const double two_pi_over_beta = 2.0 * M_PI / beta;
  for (size_t n = 0; n < Nfreq; n++) {
    const double phase = two_pi_over_beta * n * dtau;
    hist_grtau_re[r * Nfreq + n] += std::cos(phase) * inv_Cworm;
    hist_grtau_im[r * Nfreq + n] += std::sin(phase) * inv_Cworm;
  }
}

void worm::measure_G0tau() {
  if (Ntau_bins == 0) return;
  if (!periodic_bravais()) return;
  // Direct G(k=0,tau) estimator: sum over all r with equal weight (no
  // phase factor, since k=0), no special-casing -- deliberately the
  // simplest possible analog of measure_Gktau's per-step accumulation,
  // to isolate whether a discrepancy lives in the tau-domain accumulation
  // itself versus in the frequency-domain Fourier transform.
  double fractpart, intpart;
  double dt = Nprtcls/beta;
  fractpart = modf(dt, &intpart);
  size_t index = static_cast<size_t>(fractpart * hist_g0tau.size());
  if (index >= hist_g0tau.size()) throw std::runtime_error("index in measure_G0tau is out of bounds ");
  hist_g0tau[index] += gauge_sign[worm_head_it->link()] * gauge_sign[worm_tail_it->link()] / C_worm;
}
#endif


// Returns a number between 0.0 and 1.0 with the completion percentage
double worm::fraction_completed() const {
  if ( sweeps > thermalization_sweeps && (sweeps - thermalization_sweeps) % (total_sweeps/10) == 0) {
    std::cout << "# Fraction completed : " << (sweeps - thermalization_sweeps) << "/" << total_sweeps << std::endl;
  }
  return (sweeps < thermalization_sweeps ? 0. : ( sweeps - thermalization_sweeps ) / double(total_sweeps));
}



void worm::test_conf() {
  for (SiteIndex i = 0; i < Nsites; i++) {
    for (Diagram_type::iterator it = operator_string[i].begin(); it != operator_string[i].end(); ++it) {
      if (MyModel->range_fail(it->before() )) {
        cerr << "\n# TEST_CONF :  Error with density  (before) << " << i << "\t" << it->time() << "\t" << it->before() << "\t" << it->after() << "\n";
        throw exception();
      }
      if (MyModel->range_fail(it->after() )) {
        cerr << "\n# TEST_CONF : Error with density  (after) << " << i << "\t" << it->time() << "\t" << it->before() << "\t" << it->after() << "\n";
        throw exception();
      }
      Diagram_type::iterator itn = it;
      ++itn; if (itn == operator_string[i].end()) itn = operator_string[i].begin();
      if ( (it->after() == it->before()) && (it->color() != 0)) {
        cerr << "\n# TEST_CONF : error in configuration (before==after) on site  " << i << endl;
        throw exception();
      }
      if ( (it->color() == 0) && ((it->after() != it->before()))) {
        cerr << "\n# TEST_CONF : error in configuration (dummy) on site  " << i << endl;
        throw exception();
      }
      if (it->after() != itn->before() ) {
        cerr << "\n# TEST_CONF : error in configuration (diag) on site  " << i << endl;
        throw exception();
      }
      if (it->time() > itn->time() && !(it == dummy_it[i] ) ) {
        cerr << "\n# TEST_CONF : chronology broken on site  " << i << endl;
        throw exception();
      }
      if (it->color() == 1) {
        bool b = false;
        bool b2 = false;
        for (size_t const& j : zc[i]) {
          if ( b && abs(it->time() - it->get_assoc(j)->time() ) < dtol && it->get_assoc(j)->color() == 1 ) b2 = true;
          if (abs(it->time() - it->get_assoc(j)->time() ) < dtol && it->get_assoc(j)->color() == 1) b = true;
          if ( (it->link() == nb[i][j] ) && (it->get_assoc(j)->link() == i) && (it->get_assoc(j)->time() != it->time())) {
            cerr << "\n# TEST_CONF : site is linked and has different association time; site " << i <<  " link " << it->link() << " at time " << it->time() << " and " <<  it->get_assoc(j)->time() << endl;
            print_conf(std::cout);
            throw exception();
          }
        }
        if (b2) {
          cerr << "\n# TEST_CONF : error in configuration, found two links at same time on site " << i << " for time " << it->time() << "\t links : " << it->get_assoc(0)->time() << "\t" << it->get_assoc(1)->time();
          throw exception();
        }
        if (!b) {
          cerr << "\n# TEST_CONF : error in configuration, found no link at same time on site " << i << " for time " << it->time() << "\t links : " << it->get_assoc(0)->time() << "\t" << it->get_assoc(0)->color()  << "\t" <<  it->get_assoc(1)->time() << "\t" << it->get_assoc(1)->color() << endl;
          throw exception();
        }
        for (size_t const& j : zc[i]) {
          if (it->get_assoc(j)->time() < 0) {
            cerr << "\n# TEST_CONF : error with link time which is negative : on site " << i<< " link : " << j << "\t times : " << it->get_assoc(j)->time() << "\n";
            throw exception();
          }
          for (size_t const& k : zc[i]) {
            if ( (k > j) &&  (it->get_assoc(j)->color() > 0) && (it->get_assoc(k)->color() > 0) && (!is_not_close(it->get_assoc(j)->time(), it->get_assoc(k)->time(),dtol*2))) {
              // Not necessarily corruption: if nb[i][j] and nb[i][k] are
              // themselves bonded to each other (possible on lattices with
              // a periodic ring of length 3, where any two neighbors of a
              // site are also neighbors of each other), then assoc(j) and
              // assoc(k) can legitimately be the two mirror halves of the
              // SAME kink on that j-k bond, recorded once on each endpoint
              // -- not two independent interactions coincidentally at the
              // same time. Only flag it if that is not the case.
              bool legitimate_shared_event =
                  (it->get_assoc(j)->link() == (int)nb[i][k]) &&
                  (it->get_assoc(k)->link() == (int)nb[i][j]);
              if (!legitimate_shared_event) {
                cerr << "#\n# TEST_CONF : error in chronology, two interactions at exactly the same time on site " << i<< " links : " << j << " " << k << "\t times : " << it->get_assoc(j)->time() << "\t" << it->get_assoc(k)->time() << "\n";
                throw exception();
              }
            }
          }
        }
      }
      if (it->color() != 0) {         // extensive check on associations
        for (size_t const& j : zc[i]) {
          
          if (it->get_assoc(j)->time() < it->time() ) {
            cerr << "\n# TEST_CONF : assoc has earlier time than current link for current link on site " << i << " at time " << it->time() << " and nb " <<j << endl;
            throw exception();
          }
          Diagram_type::iterator itp = it->get_assoc(j);
          SiteIndex adj_site = nb[i][j];
          if (itp == operator_string[adj_site].begin()) itp = operator_string[adj_site].end();
          --itp;
          if (!(itp == dummy_it[adj_site]) && (itp->time() > it->time())  ) {
            cerr << "\n# TEST_CONF : there is an earlier element which should have been associated to cursite " << i << " at time " << it->time() << " and nb dir  " <<j << " site " <<  adj_site << "\t times it->get_assoc(j) and its predecessor : " << it->get_assoc(j)->time() << "\t" << itp->time() << endl;
            throw exception();
          }
        }
      } // ... if it->color() != 0
    } // ... iterate over configuration list
  } // iterate over all sites
  if (!worm_diag) {
    if (worm_head_it->color() != -1 ) {
      cerr << "\n# TEST_CONF : worm_head_it points to wrong element : " << worm_head_it->color()   << endl;
      throw exception();
    }
    if (worm_tail_it->color() != -1 ) {
      cerr << "\n# TEST_CONF : worm_tail_it points to wrong element : " << worm_tail_it->color()   << endl;
      throw exception();
    }
  }
  if (worm_meas_densmat) {
    if (worm_tail_it->time() != worm_head_it->time() ) {
      cerr << "\n# TEST_CONF : worm_meas_densmat is set but worms are at unequal times : " << worm_tail_it->time()  << "\t" << worm_head_it->time() << endl;
      throw exception();
    }
  }
  if ( (worm_at_stop == +1)  && (!worm_passes_nb_kink) && (!worm_meas_densmat) ) {
    Diagram_type::iterator itp = worm_head_it;
    if (itp == operator_string[worm_head_it->link()].begin()) itp = operator_string[worm_head_it->link()].end();
    --itp;
    if ( ! ( (itp->time() == worm_head_it->time()) || ( fabs(itp->time()-beta + worm_head_it->time()) < 10*dtol ) ) )  {
      cerr << "\n# TEST_CONF : worm_at_stop == +1 but times are unequal times : " << worm_head_it->time()  << "\t" << itp->time() << "\t site : " << worm_head_it->link() << endl;
      throw exception();
    }
  }
  if ( (worm_at_stop == -1) && (!worm_passes_nb_kink) && (!worm_meas_densmat) ) {
    Diagram_type::iterator itn = worm_head_it;
    ++itn;
    if (itn == operator_string[worm_head_it->link()].end()) itn = operator_string[worm_head_it->link()].begin();
    if (itn->time() != worm_head_it->time()) {
      cerr << "\n# TEST_CONF : worm_at_stop == -1 but times are unequal times : " << worm_head_it->time()  << "\t" << itn->time() << "\t site : " << worm_head_it->link() << endl;
      throw exception();
    }
  }
  if ( worm_at_stop == 0 && !worm_diag &&!worm_meas_densmat) {
    for (size_t const& j : zc[worm_head_it->link()]) {
      if (!is_not_close(worm_head_it->time(), worm_head_it->get_assoc(j)->time(), tol)) {
        cerr << "\n# TEST_CONF : flag worm_at_stop is set to 0 but should not have been set to 0 : " << worm_head_it->link() << " " << worm_head_it->time() << " " << j << worm_head_it->get_assoc(j)->time() << "\n";
        throw exception();
      }
    }
  }
  if (worm_passes_nb_kink) {
    bool b = false;
    for (size_t const& j : zc[worm_head_it->link()]) {
      SiteIndex adj_site = nb[worm_head_it->link()][j];
      for (Diagram_type::iterator it = operator_string[adj_site].begin(); it != operator_string[adj_site].end(); ++it) if (it->time() == worm_head_it->time()) b = true;
    }
    if (!b) {
      cerr << "\n# TEST_CONF : worm_passes_nb_kink is set but none is found; worm head time and site : " << worm_head_it->time() << "\t" << worm_head_it->link() << endl;
      throw exception();
    }
  }
  double Ep = calc_potential_energy_loc() + calc_potential_energy_nb();
  if (is_not_close(Ep, Epot_tot, 1e-8)) {
    cerr << "# Potential total energies do not match " << Ep << "\t" << Epot_tot << "\n";
    throw exception();
  }
  else {
#ifdef DEBUGMODE
    cout << "# Potential energies OK : " << Ep << "\t" << Epot_tot << "\t nrvertex : " << nrvertex << "\t Nprtcls : " << Nprtcls / Nsites / beta << "\n";
#endif
  }
}
  


double worm::calc_potential_energy_loc() {
  double En = 0.;
  double dt = 0.;
  for (int isite = 0; isite < Nsites; isite++) {
    double t_old = 0.;
    Diagram_type::iterator it1 = operator_string[isite].begin();
    int n1 = it1->before();
    for (;;) {
      dt = it1->time() - t_old;
      En += site_weight_diag(isite, n1) * dt;
      
      n1 = it1->after();
      t_old = it1->time();
      ++it1;
      if (it1 == operator_string[isite].end()) break;
    }
  }
  return (En / beta );
}

double worm::calc_potential_energy_nb() {
  double En = 0.;
  double dt = 0.;
  for (int isite = 0; isite < Nsites; isite++) {
    for (auto const& iz : zc[isite]) {
      Diagram_type::iterator it1 = operator_string[isite].begin();
      int n1 = it1->before();
      SiteType jsite = nb[isite][iz];
      Diagram_type::iterator it2 = operator_string[jsite].begin();
      int n2 = it2->before();
      double t_old = 0.;
      for (;;) {
        for (;;) {
          if (it2 == operator_string[jsite].end()) break;
          if (it2->time() > it1->time()) break;
          dt = it2->time() - t_old;
          En += bond_weight_diag(isite, iz, n1, n2) * dt;
          t_old = it2->time();
          n2 = it2->after();
          ++it2;
        }
        dt = it1->time() - t_old;
        En += bond_weight_diag(isite, iz, n1, n2) * dt;
        n1 = it1->after();
        t_old = it1->time();
        ++it1;
        if (it1 == operator_string[isite].end()) break;
      }
    }
  }
  return (En / 2. / beta);
}


double worm::calc_potential_energy_measure(bool with_chem_pot)
{
  double En = 0.;
  for (SiteType j = 0; j < Nsites; j++) {
    int n = dummy_it[j]->before();
    
    En += site_weight_diag(j, n, with_chem_pot);
    for (size_t const& iz : zc[j]) {
      En += 0.5 * bond_weight_diag(j, iz, n, dummy_it[nb[j][iz]]->before());
    }
  }
  return (En);
}



void worm::find_assoc_insert(const SiteIndex cursite, Diagram_type::iterator  it, const int shift) {
  // it is the iterator to the newly insterted element
  // memory for its associations has been allocated already but the associations must be set correctly here
  // and we need to check on the neighbors if their associations need to be changed

  // part 1 : iterators for the new element located on site cursite
  //std::cout<< "# Welcome to find_assoc_insert " << cursite << "\t" << *it << "\n";
  // we go one element up where we by assumption have a properly associated element
  Diagram_type::iterator ito, itl, itp, itw;
  ito= it;
  ++ito;
  if (ito == operator_string[cursite].end()) ito = operator_string[cursite].begin();

  double t0 = it->time();
  it->time( t0 + shift * dtol*2);

#if defined(DEBUGMODE) && defined(FAI_TRACE)
  bool trace = (dbg_global_call_count >= 940 && dbg_global_call_count <= 960);
#endif

  for (size_t j = 0; j < zcmax; ++j) {
    SiteIndex s = nb[cursite][j];
    if (s == -1) {
        it->set_assoc(j, *(dummy_it.end() - 1));
        continue;
    }
    itl = ito->get_assoc(j);
    itp = itl;
    if (itp == operator_string[s].begin()) itp = operator_string[s].end();
    --itp;
    it->set_assoc(j, itl);
#if defined(DEBUGMODE) && defined(FAI_TRACE)
    if (trace)
      std::cerr << "# FAI1 cursite=" << cursite << " j=" << j << " s=" << s
                 << " it_time=" << it->time() << " ito(site,time,color)=(" << cursite << "," << ito->time() << "," << ito->color() << ")"
                 << " itl(time,color)=(" << itl->time() << "," << itl->color() << ")"
                 << " itp(time,color)=(" << itp->time() << "," << itp->color() << ")\n";
#endif
    while (!t_between(it->time(), itp->time(), itl->time())) {
      itl = itp;
      if (itp == operator_string[s].begin()) itp = operator_string[s].end();
      --itp;
      it->set_assoc(j, itl);
#if defined(DEBUGMODE) && defined(FAI_TRACE)
      if (trace)
        std::cerr << "# FAI1-loop cursite=" << cursite << " j=" << j
                   << " itl(time,color)=(" << itl->time() << "," << itl->color() << ")"
                   << " itp(time,color)=(" << itp->time() << "," << itp->color() << ")\n";
#endif
    }
#if defined(DEBUGMODE) && defined(FAI_TRACE)
    if (trace)
      std::cerr << "# FAI1-result cursite=" << cursite << " j=" << j << " -> assoc(time,color)=("
                 << it->get_assoc(j)->time() << "," << it->get_assoc(j)->color() << ")\n";
#endif
  }


  // part 2 : iterators on the neighbors might have to be set newly in the "opposite" direction
  for (size_t const& j : zc[cursite]) {
    SiteIndex s = nb[cursite][j];
    size_t oppdir = opposite_direction[cursite][j];
    itl = it->get_assoc(j);
    itp = itl;
    if (itp == operator_string[s].begin()) itp = operator_string[s].end();
    --itp;
    itw = itp->get_assoc(oppdir);
    if (itl->time() == it->time()) {
      itl->set_assoc(oppdir, it);
    }
#if defined(DEBUGMODE) && defined(FAI_TRACE)
    if (trace)
      std::cerr << "# FAI2 cursite=" << cursite << " j=" << j << " s=" << s << " oppdir=" << oppdir
                 << " it_time=" << it->time()
                 << " itl(time,color)=(" << itl->time() << "," << itl->color() << ")"
                 << " itp(site,time,color)=(" << s << "," << itp->time() << "," << itp->color() << ")"
                 << " itw(time,color)=(" << itw->time() << "," << itw->color() << ")\n";
#endif
    while ((itp->time() != itw->time())  && ( t_between(it->time(), itp->time(), itw->time()) )) {
      itp->set_assoc(oppdir, it);
#if defined(DEBUGMODE) && defined(FAI_TRACE)
      if (trace)
        std::cerr << "# FAI2-set cursite=" << cursite << " j=" << j << " s=" << s
                   << " itp_now_points(oppdir=" << oppdir << ") to it(time=" << it->time() << ")"
                   << " -- itp(site,time,color)=(" << s << "," << itp->time() << "," << itp->color() << ")\n";
#endif
      if (itp == operator_string[s].begin()) itp = operator_string[s].end();
      --itp;
      itw = itp->get_assoc(oppdir);
#if defined(DEBUGMODE) && defined(FAI_TRACE)
      if (trace)
        std::cerr << "# FAI2-loop cursite=" << cursite << " j=" << j << " s=" << s
                   << " itp(time,color)=(" << itp->time() << "," << itp->color() << ")"
                   << " itw(time,color)=(" << itw->time() << "," << itw->color() << ")\n";
#endif
    }
  }

  it->time(t0);
}





void worm::find_assoc_delete(const SiteIndex cursite, Diagram_type::iterator  it) {
  if (operator_string[cursite].size() == 1) {
    std::cerr <<"# How to erase a list of length one when there must be a dummy?\n";
    return;
  }
 
  Diagram_type::iterator itn=it;
  ++itn;
  if (itn == operator_string[cursite].end()) itn = operator_string[cursite].begin();
  Diagram_type::iterator itp = it;
  if (itp == operator_string[cursite].begin()) itp=operator_string[cursite].end();
  --itp;
  // on nb sites, go down until you find an element that points at the current element
  Diagram_type::iterator it_end, it_begin, itt;
  for (size_t const& j : zc[cursite]) {
    //SiteIndex s = nbsite[j];
    SiteIndex s = nb[cursite][j];
    size_t oppdir = opposite_direction[cursite][j];
    it_end=it->get_assoc(j);
    it_begin=itp->get_assoc(j);
    itt=it_begin;
    if ((itt == it_end) && (itt == dummy_it[s])) {
      for (Diagram_type::iterator itt=operator_string[s].begin(); itt != operator_string[s].end(); ++itt) {
        if (itt->get_assoc(oppdir) == it) itt->set_assoc(oppdir, itn);
      }
    }
    else {
      while (itt != it_end) {
        if (itt->get_assoc(oppdir) == it) itt->set_assoc(oppdir, itn);
        ++itt;
        if (itt==operator_string[s].end()) itt=operator_string[s].begin();
      }
      if (it_end->get_assoc(oppdir) == it) it_end->set_assoc(oppdir, itn);
    } // else
  } //for
}
  

