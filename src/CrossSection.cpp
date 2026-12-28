// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#include "CrossSection.h"

#include <cmath>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <string>

std::string crossSectionSetupProblem(const Parameters &param) {
    if (!param.collision.useNucleus) {
        return "useNucleus 0 (no impact parameter is sampled)";
    }
    if (param.wilsonLines.readInitialWilsonLines != 0) {
        return "readInitialWilsonLines "
               + std::to_string(param.wilsonLines.readInitialWilsonLines)
               + " (the nuclei come from the files)";
    }
    if (param.nucleus.useSmoothNucleus) {
        return "useSmoothNucleus 1 (there are no nucleons to collide)";
    }
    if (param.collision.nucleiToAverage > 1) {
        return "nucleiToAverage "
               + std::to_string(param.collision.nucleiToAverage)
               + " (the nucleons of all nuclei averaged over collide)";
    }
    if (!param.collision.sampleBFromLinearDistribution) {
        return "sampleBFromLinearDistribution 0";
    }
    if (param.collision.useFixedNpart != 0) {
        return "useFixedNpart " + std::to_string(param.collision.useFixedNpart)
               + " (collisions with another Npart are rejected)";
    }
    if (!param.collision.crossSectionMode && param.posterior.used()
        && param.posterior.set == -1) {
        return "posteriorSet -1 (another parameter set for every event)";
    }
    return "";
}

int trialsOfRank(int trials, int rank, int size) {
    return trials / size + (rank < trials % size ? 1 : 0);
}

CrossSectionEstimate estimateCrossSection(
    const TrialCounts &counts, double bMin, double bMax) {
    const double areaMb = 10. * M_PI * (bMax * bMax - bMin * bMin);
    const double n = static_cast<double>(counts.trials);
    const double p = static_cast<double>(counts.inelastic) / n;
    CrossSectionEstimate estimate;
    estimate.sigmaMb = areaMb * p;
    estimate.errorMb = areaMb * std::sqrt(p * (1. - p) / n);
    return estimate;
}

void writeCrossSectionFile(const Parameters &param, const TrialCounts &counts) {
    const CollisionParameters &collision = param.collision;
    const CrossSectionEstimate estimate =
        estimateCrossSection(counts, collision.bMin, collision.bMax);
    // null for what the run did not use: sqrtS is only read with some
    // settings (else 0), and seedList replaces the seed
    std::ostringstream sqrtS;
    sqrtS << std::setprecision(17);
    if (collision.sqrtS > 0.) {
        sqrtS << collision.sqrtS;
    } else {
        sqrtS << "null";
    }
    const std::string seed =
        param.random.useSeedList ? "null" : std::to_string(param.random.seed);
    std::ofstream out("crossSection.json");
    out << std::setprecision(17) << "{\n"
        << "  \"format\": \"ipglasma-cross-section\",\n"
        << "  \"version\": 1,\n"
        << "  \"sigma_inel_mb\": " << estimate.sigmaMb << ",\n"
        << "  \"sigma_inel_error_mb\": " << estimate.errorMb << ",\n"
        << "  \"trials\": " << counts.trials << ",\n"
        << "  \"inelastic\": " << counts.inelastic << ",\n"
        << "  \"rejected_off_lattice\": " << counts.rejectedOffLattice << ",\n"
        << "  \"cross_section_mode\": "
        << (collision.crossSectionMode ? "true" : "false") << ",\n"
        << "  \"b_min_fm\": " << collision.bMin << ",\n"
        << "  \"b_max_fm\": " << collision.bMax << ",\n"
        << "  \"projectile\": \"" << collision.projectile << "\",\n"
        << "  \"target\": \"" << collision.target << "\",\n"
        << "  \"sqrt_s_GeV\": " << sqrtS.str() << ",\n"
        << "  \"sigma_NN_mb\": " << collision.sigmaNN << ",\n"
        << "  \"minimum_Qs2_ST\": " << param.colorCharge.minimumQs2ST << ",\n"
        << "  \"posterior_set\": " << param.event.posteriorSet << ",\n"
        << "  \"mpi_ranks\": " << param.run.MPISize << ",\n"
        << "  \"random_seed\": " << seed << "\n"
        << "}\n";
}

CrossSectionLog::CrossSectionLog(int rank, bool writeTrials) {
    // the file of an earlier run, which this one may not replace
    if (rank == 0) std::remove("crossSection.json");
    if (!writeTrials) return;
    trialsFile_.open("crossSectionTrials" + std::to_string(rank) + ".dat");
    trialsFile_ << "# eventId trial b inelastic Npart Ncoll Qs2minST Tpp"
                << std::endl;
}

void CrossSectionLog::recordTrial(const EventState &event) {
    counts_.trials++;
    if (event.success) {
        counts_.inelastic++;
    } else if (event.collisionOffLattice) {
        counts_.rejectedOffLattice++;
    }
    if (event.eventId != eventId_) {
        eventId_ = event.eventId;
        trialOfEvent_ = 0;
    }
    trialOfEvent_++;
    if (!trialsFile_.is_open()) return;
    // flushed (std::endl), so that a stopped run keeps its trials
    trialsFile_ << eventId_ << " " << trialOfEvent_ << " " << event.b << " "
                << event.success << " " << event.Npart << " " << event.Ncoll
                << " " << event.Qs2minST << " " << event.Tpp << std::endl;
}
