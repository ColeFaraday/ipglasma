// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#ifndef SRC_CROSSSECTION_H_
#define SRC_CROSSSECTION_H_

#include <fstream>
#include <string>

#include "Parameters.h"

/// Numbers of trials, i.e. of pairs of nuclei and impact parameter drawn.
struct TrialCounts {
    /// All trials.
    long long trials = 0;
    /// The inelastic ones, whose collision was accepted.
    long long inelastic = 0;
    /// The rejected ones with nucleons that collided off the lattice
    /// (EventState::collisionOffLattice), which a larger lattice could accept.
    long long rejectedOffLattice = 0;
};

/**
 * Whether the trials of a run can give a cross section: they are Bernoulli
 * draws with the success probability
 * \f$\sigma / \pi (b_{\max}^2 - b_{\min}^2)\f$ only for sampled nuclei, one
 * projectile and one target made of nucleons, with \f$b\f$ from the linear
 * distribution, without a fixed \f$N_{\text{part}}\f$, and with the same
 * parameters for all of them.
 * \param[in] param The parameters.
 * \return The setting that prevents it, or "" if there is none.
 */
std::string crossSectionSetupProblem(const Parameters &param);

/**
 * The part of the trials of `crossSectionMode 1` that one MPI rank samples:
 * `crossSectionTrials` is shared out evenly, the first ranks taking one more
 * if it is not a multiple of the number of ranks.
 * \param[in] trials The trials of the run.
 * \param[in] rank MPI rank.
 * \param[in] size Number of MPI ranks.
 * \return The number of trials of the rank.
 */
int trialsOfRank(int trials, int rank, int size);

/// An estimate of the inelastic cross section.
struct CrossSectionEstimate {
    /// \f$\sigma_{\text{inel}}\f$ [mb].
    double sigmaMb = 0.;
    /// Its statistical error [mb].
    double errorMb = 0.;
};

/**
 * The estimate \f$\sigma = \pi (b_{\max}^2 - b_{\min}^2)\,
 * n_{\text{inel}} / n_{\text{trials}}\f$, with its binomial error, from trials
 * with \f$b\f$ from the linear distribution on \f$[b_{\min}, b_{\max}]\f$. It
 * is unbiased for a fixed number of trials; for events that each stop at
 * their first inelastic trial (normal runs), its relative bias is
 * \f$O(1/n_{\text{inel}})\f$.
 * \param[in] counts The trials, at least one.
 * \param[in] bMin Smallest impact parameter [fm].
 * \param[in] bMax Largest impact parameter [fm]; no collision may be possible
 * beyond it.
 * \return The estimate.
 */
CrossSectionEstimate estimateCrossSection(
    const TrialCounts &counts, double bMin, double bMax);

/**
 * Writes `crossSection.json`, the cross section of the run, described in
 * \ref md_OUTPUT "OUTPUT.md".
 * \param[in] param The parameters of the run.
 * \param[in] counts The trials of all MPI ranks, at least one.
 */
void writeCrossSectionFile(const Parameters &param, const TrialCounts &counts);

/**
 * Counts the trials of one MPI rank and, if asked to, records each of them in
 * `crossSectionTrials<rank>.dat`, described in \ref md_OUTPUT "OUTPUT.md".
 */
class CrossSectionLog {
  public:
    /**
     * Opens the trials file, if there is one, and writes its header line.
     * Rank 0 deletes the `crossSection.json` of an earlier run, so that none
     * is left if this run does not write it.
     * \param[in] rank MPI rank, in the file name.
     * \param[in] writeTrials Whether to write the trials file
     * (`writeCrossSectionTrials`).
     */
    CrossSectionLog(int rank, bool writeTrials);
    /**
     * Counts one trial and appends it to the trials file.
     * \param[in] event The state of the trial: `eventId`, `b`, `success`,
     * `Npart`, `Ncoll`, `Qs2minST`, `Tpp` and `collisionOffLattice`.
     */
    void recordTrial(const EventState &event);
    /**
     * The trials recorded so far.
     * \return Their numbers.
     */
    const TrialCounts &counts() const { return counts_; }

  private:
    /// The trials file, not open if it is not written.
    std::ofstream trialsFile_;
    /// The trials so far.
    TrialCounts counts_;
    /// Id of the event of the last trial.
    int eventId_ = -1;
    /// Trials of that event so far.
    long long trialOfEvent_ = 0;
};

#endif  // SRC_CROSSSECTION_H_
