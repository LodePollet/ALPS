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

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

template <std::size_t ZC>
void worm<ZC>::print_params(std::ostream& os) const {
#ifdef CAN_WINDOW
  os << "# config : CWINDOW                                  : yes\n";
#else
  os << "# config : CWINDOW                                  : no\n";
#endif
  Diagram::print_name(os);
  os << "# run time limit                                    : " << runtimelimit << "\n";
  os << "# statistics were force-reset on restore             : " << reset_statistics << "\n";
  os << "# maximum number of sweeps                          : " << total_sweeps << "\n";
  os << "# maximum number of sweeps for thermalization       : " << thermalization_sweeps << "\n";
  os << "# inverse temperature                               : " << beta << "\n";
  os << "# canonical measurement value                       : " << canonical << "\n";
  os << "# random number seed                                : " << parameters["seed"].template as<size_t>() << "\n";
  os << "# Ntest                                             : " << Ntest<< "\n";
  os << "# Nsave                                             : " << Nsave<< "\n";
  os << "# Nmeasure O(1)                                     : " << Nmeasure << "\n";
  os << "# Nmeasure O(N)                                     : " << Nmeasure2 << "\n";
  os << "# energy shift                                      : " << E_off << "\n";
  os << "# weight worm configurations                        : " << C_worm << "\n";
  os << "# update probability insert worm                    : " << update_prob[update_tag::insertworm]    << "\t" << update_prob_cuml[update_tag::insertworm]    << "\n";
  os << "# update probability move worm                      : " << update_prob[update_tag::moveworm]      << "\t" << update_prob_cuml[update_tag::moveworm]    << "\n";
  os << "# update probability insert kink                    : " << update_prob[update_tag::insertkink]    << "\t" << update_prob_cuml[update_tag::insertkink]    << "\n";
  os << "# update probability delete kink                    : " << update_prob[update_tag::deletekink]    << "\t" << update_prob_cuml[update_tag::deletekink]    << "\n";
  os << "# update probability glue worm                      : " << update_prob[update_tag::glueworm]      << "\t" << update_prob_cuml[update_tag::glueworm]      << "\n";
  
  MyLatt->print_name(os);
  MyLatt->print_params(os);
  // Winding numbers need periodic lattice directions, not translation symmetry.
  size_t n_periodic = 0;
  for (size_t d = 0; d < MyLatt->get_dim(); ++d) n_periodic += MyLatt->is_periodic(d);
  if (MyLatt->get_dim() == 0)
    os << "# no lattice directions (a graph): Winding_number_squared and Stiffness are not measured\n";
  else if (n_periodic == 0)
    os << "# no periodic lattice directions: Stiffness is not measured, the winding numbers are zero\n";
  MyModel->print_params(os);
  if (!corr_measured)
    os << "# WARNING: Density_Matrix and DensDens_CorrFun are not measured: they need a lattice periodic in "
          "every direction, and this one " << (MyLatt->get_dim() == 0 ? "is a graph" : "has open directions") << "\n";
  if (disordered) {
    os << "# couplings from disorder_file " << parameters["disorder_file"].template as<std::string>() << " : "
       << disordered_sites << (disordered_sites == 1 ? " site, " : " sites, ") << disordered_bonds << (disordered_bonds == 1 ? " bond" : " bonds") << " (the others as above)\n";
    os << "# WARNING: with disorder_file, " << (corr_measured ? "Density_Matrix and DensDens_CorrFun are averaged "
          "over translations (over all pairs of sites in a class), and " : "") << "the Green functions are not measured\n";
  }
}


template <std::size_t ZC>
boost::multi_array<double,2> worm<ZC>::serialize_op_string() const {
  size_t maxsize = 0;
  for (auto const& vertexlist : operator_string){
    if (vertexlist.size() > maxsize)
      maxsize = vertexlist.size();
  }
  boost::multi_array<double, 2> op_string_arr(
    boost::extents[operator_string.size()][maxsize*(zcmax + 5) + 1]);

  auto row_it = op_string_arr.begin();

  for (auto const& vertexlist : operator_string){
    auto col_it = (row_it++)->begin();
    *(col_it++) = vertexlist.size();
    for (auto const& vertex : vertexlist){
      *(col_it++) = vertex.before();
      *(col_it++) = vertex.after();
      *(col_it++) = vertex.link();
      *(col_it++) = vertex.time();
      *(col_it++) = vertex.color();
      if (vertex.link() != -1) {
        for (size_t d = 0; d < zcmax; ++d, ++col_it)
          *col_it = vertex.get_assoc_time(d);
      }
    }
  }
  return op_string_arr;
}


template <std::size_t ZC>
void worm<ZC>::save(alps::hdf5::archive & ar) const {
  // Most of the save logic is already implemented in the base class
  alps::mcbase::save(ar);

  // random number engine
  std::ostringstream engine_ss;
  engine_ss << MyGenerator;

  // integers, stored as doubles as by the Eigen vector of before
  std::vector<double> wind_vec(mWinding.begin(), mWinding.end());

  ar["checkpoint/random"] << engine_ss.str();
  ar["checkpoint/sweeps"] << sweeps;
  ar["checkpoint/counter"] << counter;
  ar["checkpoint/update_statistics"] << update_statistics;
  ar["checkpoint/configuration/ZC"] << zcmax;  // the stride of operator_string
  ar["checkpoint/configuration/operator_string"] << serialize_op_string();
  ar["checkpoint/configuration/mWinding"] << wind_vec;
  ar["checkpoint/configuration/nrvertex"] << nrvertex;
  ar["checkpoint/configuration/nr_of_particles"] << number_of_particles;
  ar["checkpoint/configuration/state"] << state;
  ar["checkpoint/configuration/hist_densmat"] << hist_densmat;
#ifdef MATSUBARA_MEAS
  if (Nfreq > 0) {
    ar["checkpoint/configuration/hist_grtau_re"] << hist_grtau_re;
    ar["checkpoint/configuration/hist_grtau_im"] << hist_grtau_im;
    // k-point and frequency metadata (deterministic, but stored for convenience)
    const size_t Lx = MyLatt->get_Ls(0);
    const size_t Ly = (MyLatt->get_dim() > 1 ? MyLatt->get_Ls(1) : 1);
    vector<double> kpoints(2 * (size_t)Nsites);
    for (size_t r = 0; r < (size_t)Nsites; r++) {
      kpoints[2*r]   = 2.0 * M_PI * (r % Lx) / Lx;
      kpoints[2*r+1] = 2.0 * M_PI * (r / Lx) / Ly;
    }
    vector<double> freqs(Nfreq);
    for (size_t n = 0; n < Nfreq; n++) freqs[n] = 2.0 * M_PI * n / beta;
    ar["checkpoint/greenfun_kw/kpoints"] << kpoints;
    ar["checkpoint/greenfun_kw/matsubara_freqs"] << freqs;
    ar["checkpoint/greenfun_kw/flat_index_convention"] << std::string("k_idx * Nfreq + n");
  }
#endif

}


template <std::size_t ZC>
void worm<ZC>::load(alps::hdf5::archive & ar) {
  alps::mcbase::load(ar);

  worm_diag = true;
  worm_at_stop = 0;
  worm_passes_nb_kink = 0;
  worm_dtime = 0.;
  new_measurement = true;
  worm_meas_densmat = false;


  auto find_elem = [&](diagram_iterator begin, diagram_iterator end, 
                       double findTime) -> diagram_iterator
  {
    for(auto it = begin; it != end; ++it) {
        //if (it->time() == findTime)
        //    return it;
        if (std::abs(it->time() - findTime) <dtol) return it; 
    }
    return end;
  };

  std::string engine_str;
  std::vector<double> wind_vec;
  boost::multi_array<double, 2> op_string_arr;

  ar["checkpoint/random"] >> engine_str;
  ar["checkpoint/sweeps"] >> sweeps;
  ar["checkpoint/counter"] >> counter;
  ar["checkpoint/update_statistics"] >> update_statistics;
  // Every element of operator_string holds ZC associations. Checkpoints
  // record ZC since pimc_worm chooses it from the lattice; one of
  // pimc_worm_alps from before, built for PIMC_WORM_ZCMAX, is refused.
  {
    if (!ar.is_data("checkpoint/configuration/ZC"))
      throw std::runtime_error("the checkpoint was written by a pimc_worm_alps built for one number of "
                               "neighbors (PIMC_WORM_ZCMAX), which it does not record; restart the run");
    std::size_t saved_zc = 0;
    ar["checkpoint/configuration/ZC"] >> saved_zc;
    if (saved_zc != zcmax)
      throw std::runtime_error("the checkpoint was written for " + std::to_string(saved_zc)
                               + " neighbors of a site, this lattice runs with " + std::to_string(zcmax)
                               + "; restart the run");
  }
  ar["checkpoint/configuration/operator_string"] >> op_string_arr;
  ar["checkpoint/configuration/mWinding"] >> wind_vec;
  ar["checkpoint/configuration/nrvertex"] >> nrvertex;
  ar["checkpoint/configuration/nr_of_particles"] >> number_of_particles;
  ar["checkpoint/configuration/state"] >> state;
  {
    // Checkpoints written before the classes (b1, b2, r) hold Nsites entries,
    // zero where Density_Matrix was not measured then; the entries are
    // dropped where it is not measured now.
    std::vector<double> saved;
    ar["checkpoint/configuration/hist_densmat"] >> saved;
    if (saved.size() == hist_densmat.size())
      hist_densmat = saved;
    else if (corr_measured && std::any_of(saved.begin(), saved.end(), [](double x) { return x != 0.; }))
      throw std::runtime_error("the checkpoint holds a Density_Matrix of " + std::to_string(saved.size())
                               + " entries, not " + std::to_string(hist_densmat.size())
                               + ": it was written by a pimc_worm with another layout; restart the run");
  }
#ifdef MATSUBARA_MEAS
  if (Nfreq > 0) {
    ar["checkpoint/configuration/hist_grtau_re"] >> hist_grtau_re;
    ar["checkpoint/configuration/hist_grtau_im"] >> hist_grtau_im;
  }
#endif

  std::istringstream engine_ss(engine_str);
  engine_ss >> MyGenerator;

  operator_string.clear();
  for (auto const& row : op_string_arr){
    Diagram vertexlist;
    auto col_it = row.begin() + 1;
    auto end = col_it + *row.begin() * (zcmax + 5);
    while (col_it != end) {
      auto before = StateType(*(col_it++));
      auto after = StateType(*(col_it++));
      auto link = SiteIndex(*(col_it++));
      auto time = *(col_it++);
      auto color = int(*(col_it++));
      vertexlist.insert(vertexlist.end(), Element_t(before, after, link, time, color));
      col_it += zcmax;
    }
    operator_string.push_back(vertexlist);
  }
  Nprtcls = 0;
  for (SiteIndex i = 0; i < Nsites; i++) {
    dummy_it[i] = find_elem(operator_string[i].begin(), operator_string[i].end(), beta);
    Nprtcls += dummy_it[i]->before() * beta;
  }
  dummy_it[Nsites] = find_elem(operator_string[Nsites].begin(), operator_string[Nsites].end(), beta);

  std::cout << "# Restoring existing associations ... ";
  for (SiteIndex i = 0; i < Nsites; i++) {
    for (size_t j = 0; j < zcmax; j++) {
      if (MyLatt->has_neighbor(i,j))
        dummy_it[i]->set_assoc(j, dummy_it[nb[i][j]]);
      else
        dummy_it[i]->set_assoc(j, *(dummy_it.end() - 1));
    }
  }

  for (SiteIndex i = 0; i < Nsites; i++) {
    size_t elem_idx = 0;
    for (auto elem_it = operator_string[i].begin(); elem_it != operator_string[i].end(); ++elem_it, ++elem_idx) {

      std::vector<double> assoc_vec(zcmax);
      auto row_it = op_string_arr.begin() + i;
      auto col_it = row_it->begin() + 1 + elem_idx*(zcmax + 5) + 5;
      std::copy(col_it, col_it + zcmax, assoc_vec.begin());

      for (size_t j = 0; j < zcmax; j++) {
        if (MyLatt->has_neighbor(i,j)) {
            auto assoc_elem_it = find_elem(operator_string[nb[i][j]].begin(), operator_string[nb[i][j]].end(), 
                                           assoc_vec.at(j));
            if (assoc_elem_it != operator_string[nb[i][j]].end())
                elem_it->set_assoc(j, assoc_elem_it);
            else
                throw std::runtime_error("Element not found during reconstruction of associations.");
        }
        else {
            elem_it->set_assoc(j, *(dummy_it.end() - 1));
        }
      }
    }
  }

  if (wind_vec.size() != mWinding.size())
    throw std::runtime_error("the checkpoint holds a winding vector of " + std::to_string(wind_vec.size())
                             + " components instead of " + std::to_string(mWinding.size()));
  for (std::size_t d = 0; d < wind_vec.size(); ++d) {
    if (wind_vec[d] != std::round(wind_vec[d]) || std::abs(wind_vec[d]) > std::numeric_limits<int>::max())
      throw std::runtime_error("the checkpoint holds a winding number that is not an integer");
    mWinding[d] = static_cast<int>(wind_vec[d]);
  }

  worm_head_it = dummy_it[0];
  worm_tail_it = dummy_it[0];

  std::cout << "...done. Computing potential energies...";
  Epot_tot = calc_potential_energy_nb() + calc_potential_energy_loc();
  std::cout << "...done.\n";
  cout << "# Potential Energy tot : " << Epot_tot << endl;
  std::cout << "\n# Finished loading.\n";
  // Statistics are NOT reset here: an alps::params value read at this
  // point (post-restore) can never reflect anything other than what was
  // already stored in the checkpoint itself, since define_parameters()
  // (and therefore any CLI/INI override) is skipped whenever
  // parameters.is_restored() is true -- this is exactly the situation
  // load() is called in. See docs/reset_statistics_on_restore.md: the
  // caller (worm.run.cpp / worm.run_mpi.cpp) checks a separate,
  // manually-parsed --reset-statistics CLI flag and calls
  // force_reset_statistics() explicitly after load() returns, if given.
}

template <std::size_t ZC>
void worm<ZC>::print_conf(std::ostream& os) const {
  os << "\n\n Printing operator string" << std::setprecision(16);
  for (SiteType i = 0; i < Nsites; i++) {
    os << "\nSite : " << i;
    int n = operator_string[i].size();
    int ii = 0;
    for (diagram_const_iterator it = operator_string[i].begin(); it != operator_string[i].end(); ++it, ++ii) {
      it->print();
      if (ii >= n) {
        os << "\n Error with list!\n";
        throw std::runtime_error("print_conf: operator_string iteration exceeded list size");
      }
    }
    os << "\n--------------------\n\n\n";
  }
  os << "\n Worm head iterator time : "<< worm_head_it->time()  << "\n";
  os << "\n Worm tail iterator time : "<< worm_tail_it->time()  << "\n";
  os << "\n worm_at_stop = " << worm_at_stop << "\t worm_passes_nb_kink = " << worm_passes_nb_kink << "\t worm_measdensmat = " << worm_meas_densmat << "\n";
}


template <std::size_t ZC>
void worm<ZC>::print_update_statistics(std::ostream& os) const {
  std::vector<string> name;
  os << setprecision(10);
  name.push_back("INSERT WORM       ");
  name.push_back("MOVE WORM         ");
  name.push_back("INSERT KINK       ");
  name.push_back("DELETE KINK       ");
  name.push_back("GLUE WORM         ");
  os << "\n\n# UPDATE STATISTICS";
  os << "\n" << "# col 1 : all updates"
     << "\n" << "# col 2 : impossible updates"
     << "\n" << "# col 3 : rejected updates"
     << "\n" << "# col 4 : accepted updates"
     << "\n" << "# col 5 : acceptance factor with respect to Metropolis ratio only"
     << "\n" << "# col 6 : acceptance factor with respect to all attempts.\n";
  for (size_t i = 0; i < update_count; i++) {
    os << "\n" << name[i]
       << "\t" << update_statistics[total_attempted][i]
       << "\t" << update_statistics[impossible][i]
       << "\t" << update_statistics[rejected][i]
       << "\t" << update_statistics[accepted][i]
       << "\t" << update_statistics[accepted][i] / (update_statistics[total_attempted][i] - update_statistics[impossible][i])
       << "\t" << update_statistics[accepted][i] / update_statistics[total_attempted][i];
  }
  os << "\n\n";
  double s = 0;
  for (size_t i = 0; i < update_count; i++) {
    s += update_statistics[total_attempted][i];
  }
  os << "# Total number of steps : " << s << "\t or 10^" << log10(s) << "\n";
  
}

