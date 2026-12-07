/* Copyright (C) 2017, 2018, 2019, 2021, 2023, 2024, 2025, 2026 PISM Authors
 *
 * This file is part of PISM.
 *
 * PISM is free software; you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation; either version 3 of the License, or (at your option) any later
 * version.
 *
 * PISM is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License
 * along with PISM; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include <algorithm>

#include "pism/icemodel/IceModel.hh"

#include "pism/util/io/io_helpers.hh"
#include "pism/util/pism_utilities.hh"
#include <memory>

namespace pism {

/*!
 * Process -scalar_vars shortcuts.
 */
static std::set<std::string> process_ts_shortcuts(const Config &config,
                                                  const std::set<std::string> &input) {
  std::set<std::string> result = input;

  if (result.find("ismip6") != result.end()) {
    result.erase("ismip6");
    for (auto v : set_split(config.get_string("output.ISMIP6_ts_variables"), ',')) {
      result.insert(v);
    }
  }

  return result;
}

//! Initializes the code writing scalar time-series.
void IceModel::init_scalar_diagnostics() {

  auto filename = m_config->get_string("output.scalar.file");

  auto times = m_config->get_string("output.scalar.times");
  bool times_set = not times.empty();

  if (times_set xor not filename.empty()) {
    throw RuntimeError(PISM_ERROR_LOCATION,
                       "you need to specity both -scalar_file and -scalar_times"
                       " to save scalar diagnostic time-series.");
  }

  if (filename.empty()) {
    m_available_scalar_diagnostics.clear();
    return;
  }

  // initialize m_ts_times and m_ts_vars
  {
    try {
      *m_scalar_times = m_time->parse_times(times);
    } catch (RuntimeError &e) {
      e.add_context("parsing the -scalar_times argument %s", times.c_str());
      throw;
    }

    // Reporting intervals start no earlier than this run: replace requested times before
    // the start of the run with the start time. Otherwise rates and fluxes for the first
    // interval would be computed using only the part of it covered by this run (e.g. when
    // re-starting and appending to an existing file).
    {
      double epsilon = m_config->get_number("time_stepping.resolution"), // usually one second
          t0         = m_time->current();

      auto &T = *m_scalar_times;
      T.erase(std::remove_if(T.begin(), T.end(), [&](double t) { return t < t0 - epsilon; }),
              T.end());
      if (T.empty() or t0 + epsilon < T.front()) {
        T.insert(T.begin(), t0);
      }
    }

    m_log->message(2, "  saving scalar time-series to '%s'\n", filename.c_str());
    m_log->message(2, "  times requested: %s\n", times.c_str());

    m_scalar_vars = set_split(m_config->get_string("output.scalar.variables"), ',');
    if (not m_scalar_vars.empty()) {
      m_scalar_vars = process_ts_shortcuts(*m_config, m_scalar_vars);
      m_log->message(2, "variables requested: %s\n", set_join(m_scalar_vars, ",").c_str());
    }
  }

  // de-allocate unused scalar diagnostics
  {
    if (m_scalar_vars.empty()) {
      // use all diagnostics
    } else {
    std::vector<std::string> missing;
      TSDiagnosticList diagnostics;
      for (const auto &v : m_scalar_vars) {
        if (m_available_scalar_diagnostics.find(v) != m_available_scalar_diagnostics.end()) {
          diagnostics[v] = m_available_scalar_diagnostics[v];
        } else {
          missing.push_back(v);
        }
      }
      // replace m_available_scalar_diagnostics with requested diagnostics, de-allocating
      // the rest
      m_available_scalar_diagnostics = diagnostics;

      // stop with an error message if some requested diagnostics are not available:
      if (not missing.empty()) {
        throw RuntimeError::formatted(PISM_ERROR_LOCATION,
                                      "requested scalar diagnostics %s are not available",
                                      join(missing, ",").c_str());
      }
    }
  }

  // prepare the output file
  {
    m_scalar_file = std::make_shared<OutputFile>(m_output_writer, filename);
    bool append = m_config->get_flag("output.scalar.append");
    // default behavior is to move the file aside if it exists already; option allows appending
    if (append) {
      m_scalar_file->append();
    } else {
      std::set<VariableMetadata> variables = { config_metadata(*m_config),
                                               m_output_global_attributes };
      for (const auto &d : m_available_scalar_diagnostics) {
        variables.insert(d.second->metadata());
      }

      bool with_time_bounds = true;
      define_time(*m_scalar_file, with_time_bounds);
      define_variables(*m_scalar_file, variables);
    }
  }

  // initialize scalar diagnostics using m_ts_file allocated above:
  for (const auto &d : m_available_scalar_diagnostics) {
    d.second->init(m_scalar_file, m_scalar_times);
  }

}

//! Computes the maximum time-step we can take and still hit all `-scalar_times`.
MaxTimestep IceModel::scalar_diagnostics_max_timestep(double my_t) {

  if ((not m_config->get_flag("time_stepping.hit_scalar_times")) or
      m_available_scalar_diagnostics.empty()) {
    return MaxTimestep("reporting (-scalar_times)");
  }

  double eps = m_config->get_number("time_stepping.resolution");

  return reporting_max_timestep(*m_scalar_times, my_t, eps,
                                "reporting (-scalar_times)");
}

//! Flush scalar time-series.
void IceModel::scalar_diagnostics_flush_buffers() {

  if (m_scalar_file == nullptr) {
    return;
  }

  io::write_config(*m_config, "pism_config", *m_scalar_file);

  // flush all the time-series buffers:
  for (const auto &d : m_available_scalar_diagnostics) {
    d.second->flush();
  }

  // FIXME: update run stats
}

} // end of namespace pism
