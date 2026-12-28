// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "CrossSection.h"
#include "Glauber.h"
#include "Init.h"
#include "InputFile.h"
#include "Lattice.h"
#include "Parameters.h"
#include "PrettyOstream.h"
#include "Random.h"
#include "doctest.h"

namespace {
// The lines of a file that are not comments, split into columns.
std::vector<std::vector<std::string>> readRows(const std::string &fileName) {
    std::vector<std::vector<std::string>> rows;
    std::ifstream in(fileName);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream columns(line);
        std::vector<std::string> row;
        std::string value;
        while (columns >> value) row.push_back(value);
        rows.push_back(row);
    }
    return rows;
}

bool fileExists(const std::string &fileName) {
    return std::ifstream(fileName).good();
}

const char *const kEventFiles[] = {
    "NpartList0.dat", "NcollList0.dat", "NgluonEstimators0.dat",
    "usedParameters0.dat"};

void removeFiles() {
    for (const char *name : kEventFiles) std::remove(name);
    std::remove("crossSectionTrials0.dat");
    std::remove("crossSection.json");
}

// Samples collisions of two identical light nuclei on a small lattice.
struct Sampler {
    Parameters param;
    Glauber glauber;
    Random random;

    // the lattice spacing is 0.5 fm for every L
    Sampler(
        const std::string &nucleus, double bMin, double bMax, bool mode,
        int L = 16) {
        // the example input of the repository with some values replaced
        std::ifstream in(std::string(IPGLASMA_SOURCE_DIR) + "/input");
        const std::vector<std::pair<std::string, std::string>> values = {
            {"projectile", nucleus},           {"target", nucleus},
            {"size", std::to_string(2 * L)},   {"L", std::to_string(L)},
            {"bMin", std::to_string(bMin)},    {"bMax", std::to_string(bMax)},
            {"runEvolution", mode ? "0" : "1"}};
        const std::string name = "ipglasma_test_cross_section_input";
        std::ofstream out(name);
        out << "crossSectionMode " << (mode ? 1 : 0) << "\n";
        if (mode) out << "crossSectionTrials 1\n";
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream words(line);
            std::string key;
            words >> key;
            for (const auto &value : values) {
                if (key == value.first) line = key + " " + value.second;
            }
            out << line << "\n";
        }
        out.close();
        const std::vector<std::string> errors =
            param.readInput(InputFile(name));
        std::remove(name.c_str());
        REQUIRE(errors.empty());
        REQUIRE(param.validationErrors().empty());
        REQUIRE(param.collision.crossSectionMode == mode);
        param.colorCharge.nucleusQsTableFileName =
            std::string(IPGLASMA_SOURCE_DIR) + "/"
            + param.colorCharge.nucleusQsTableFileName;
        param.run.MPIRank = 0;
        param.run.MPISize = 1;
        glauber.initGlauber(
            param.collision.sigmaNN, nucleus, nucleus, 0., false, 0., 0., 0.,
            0., 0., 0., false, 0., 0., 0., 100);
        random.init_genrand64(5);
        random.gslRandomInit(5);
    }

    // crossSectionMode 1
    void sampleTrials(int trials, CrossSectionLog *log) {
        int nn[2] = {param.lattice.size, param.lattice.size};
        param.event.eventId = 0;
        Init init(nn);
        init.setCrossSectionLog(log);
        Lattice lat(&param, param.lattice.size);
        init.sampleTrials(&lat, &param, &random, &glauber, trials);
    }

    // the first event of a normal run, up to its Wilson lines
    void sampleEvent(CrossSectionLog *log) {
        int nn[2] = {param.lattice.size, param.lattice.size};
        param.event.eventId = 0;
        Init init(nn);
        init.setCrossSectionLog(log);
        Lattice lat(&param, param.lattice.size);
        init.init(
            &lat, &param, &random, &glauber,
            InitializationMethod::SampleColorCharges);
    }
};
}  // namespace

TEST_CASE("estimateCrossSection: the accepted fraction of the sampled area") {
    TrialCounts counts;
    counts.trials = 100;
    counts.inelastic = 25;
    // a quarter of the area with 1 < b < 3 fm, 8 pi fm^2 = 80 pi mb
    CrossSectionEstimate estimate = estimateCrossSection(counts, 1., 3.);
    CHECK(estimate.sigmaMb == doctest::Approx(20. * M_PI));
    CHECK(
        estimate.errorMb
        == doctest::Approx(80. * M_PI * std::sqrt(0.25 * 0.75 / 100.)));
    // every trial inelastic: the whole area
    counts.inelastic = 100;
    CHECK(
        estimateCrossSection(counts, 0., 2.).sigmaMb
        == doctest::Approx(40. * M_PI));
    counts.inelastic = 0;
    CHECK(estimateCrossSection(counts, 0., 2.).sigmaMb == 0.);
}

TEST_CASE("trialsOfRank shares out all trials evenly") {
    CHECK(trialsOfRank(100, 0, 1) == 100);
    CHECK(trialsOfRank(2, 3, 4) == 0);
    for (int size : {2, 3, 7}) {
        int sum = 0;
        for (int rank = 0; rank < size; rank++) {
            const int share = trialsOfRank(100, rank, size);
            CHECK(share >= 100 / size);
            CHECK(share <= 100 / size + 1);
            sum += share;
        }
        CHECK(sum == 100);
    }
}

TEST_CASE("crossSectionSetupProblem names the setting that prevents it") {
    Parameters param;
    param.collision.useNucleus = true;
    param.collision.sampleBFromLinearDistribution = true;
    CHECK(crossSectionSetupProblem(param).empty());

    SUBCASE("no nuclei") {
        param.collision.useNucleus = false;
        CHECK(crossSectionSetupProblem(param).find("useNucleus 0") == 0);
    }
    SUBCASE("read Wilson lines") {
        param.wilsonLines.readInitialWilsonLines = 2;
        CHECK(
            crossSectionSetupProblem(param).find("readInitialWilsonLines 2")
            == 0);
    }
    SUBCASE("smooth nuclei") {
        param.nucleus.useSmoothNucleus = true;
        CHECK(crossSectionSetupProblem(param).find("useSmoothNucleus 1") == 0);
    }
    SUBCASE("averaged nuclei") {
        param.collision.nucleiToAverage = 2;
        CHECK(crossSectionSetupProblem(param).find("nucleiToAverage 2") == 0);
    }
    SUBCASE("uniform b") {
        param.collision.sampleBFromLinearDistribution = false;
        CHECK(
            crossSectionSetupProblem(param)
            == "sampleBFromLinearDistribution 0");
    }
    SUBCASE("fixed Npart") {
        param.collision.useFixedNpart = 3;
        CHECK(crossSectionSetupProblem(param).find("useFixedNpart 3") == 0);
    }
    SUBCASE("another posterior set for every event") {
        param.posterior.file = "posterior.csv";
        param.posterior.set = -1;
        CHECK(crossSectionSetupProblem(param).find("posteriorSet -1") == 0);
        // the cross-section mode draws one set for the run
        param.collision.crossSectionMode = true;
        CHECK(crossSectionSetupProblem(param).empty());
        param.collision.crossSectionMode = false;
        param.posterior.set = 3;
        CHECK(crossSectionSetupProblem(param).empty());
    }
}

TEST_CASE(
    "Parameters::validationErrors: crossSectionMode needs trials that give a "
    "cross section") {
    Parameters param;
    param.collision.useNucleus = true;
    param.collision.sampleBFromLinearDistribution = false;
    param.collision.crossSectionMode = true;
    auto mentionsMode = [&]() {
        for (const std::string &error : param.validationErrors()) {
            if (error.find("crossSectionMode 1") == 0) return true;
        }
        return false;
    };
    CHECK(mentionsMode());
    param.collision.sampleBFromLinearDistribution = true;
    CHECK_FALSE(mentionsMode());
    param.collision.sampleBFromLinearDistribution = false;
    param.collision.crossSectionMode = false;
    CHECK_FALSE(mentionsMode());
}

TEST_CASE(
    "crossSectionTrials is required with crossSectionMode 1 and must be "
    "positive") {
    auto mentionsTrials = [](const std::string &lines) {
        const std::string name = "ipglasma_test_cross_section_input";
        {
            std::ifstream in(std::string(IPGLASMA_SOURCE_DIR) + "/input");
            std::ofstream out(name);
            out << lines << in.rdbuf();
        }
        Parameters param;
        bool found = false;
        for (const std::string &error : param.readInput(InputFile(name))) {
            if (error.find("crossSectionTrials") != std::string::npos) {
                found = true;
            }
        }
        std::remove(name.c_str());
        return found;
    };
    CHECK_FALSE(mentionsTrials(""));
    CHECK(mentionsTrials("crossSectionMode 1\n"));
    CHECK(mentionsTrials("crossSectionMode 1\ncrossSectionTrials 0\n"));
    CHECK_FALSE(mentionsTrials("crossSectionMode 1\ncrossSectionTrials 5\n"));
}

TEST_CASE("CrossSectionLog counts the trials and writes them if asked to") {
    removeFiles();
    EventState miss;
    miss.b = 3.5;
    EventState hit;
    hit.b = 1.25;
    hit.success = 1;
    hit.Npart = 5;
    hit.Ncoll = 4;
    hit.Qs2minST = 6.5;
    hit.Tpp = 0.75;
    auto record = [&](bool writeTrials) {
        CrossSectionLog log(0, writeTrials);
        log.recordTrial(miss);
        log.recordTrial(miss);
        log.recordTrial(hit);
        hit.eventId = 4;
        log.recordTrial(hit);
        hit.eventId = 0;
        CHECK(log.counts().trials == 4);
        CHECK(log.counts().inelastic == 2);
    };
    record(false);
    CHECK_FALSE(fileExists("crossSectionTrials0.dat"));
    record(true);
    const auto trials = readRows("crossSectionTrials0.dat");
    REQUIRE(trials.size() == 4);
    using Row = std::vector<std::string>;
    CHECK(trials[0] == Row({"0", "1", "3.5", "0", "0", "0", "0", "0"}));
    CHECK(trials[1][1] == "2");
    CHECK(trials[2] == Row({"0", "3", "1.25", "1", "5", "4", "6.5", "0.75"}));
    // the trials of the next event count from 1 again
    CHECK(trials[3][0] == "4");
    CHECK(trials[3][1] == "1");
    removeFiles();
}

TEST_CASE("CrossSectionLog counts the trials rejected off the lattice") {
    removeFiles();
    CrossSectionLog log(0, false);
    EventState event;
    log.recordTrial(event);
    event.collisionOffLattice = true;
    log.recordTrial(event);
    // an accepted collision is counted anyway
    event.success = 1;
    log.recordTrial(event);
    CHECK(log.counts().trials == 3);
    CHECK(log.counts().inelastic == 1);
    CHECK(log.counts().rejectedOffLattice == 1);
}

TEST_CASE("CrossSectionLog deletes the crossSection.json of an earlier run") {
    removeFiles();
    std::ofstream("crossSection.json") << "{}\n";
    // only rank 0 writes the file
    {
        CrossSectionLog log(1, false);
    }
    CHECK(fileExists("crossSection.json"));
    {
        CrossSectionLog log(0, false);
    }
    CHECK_FALSE(fileExists("crossSection.json"));
    removeFiles();
}

TEST_CASE("writeCrossSectionFile writes null for an unused sqrtS and seed") {
    removeFiles();
    Parameters param;
    param.collision.bMax = 4.;
    param.random.seed = 11;
    TrialCounts counts;
    counts.trials = 1;
    auto written = [&]() {
        writeCrossSectionFile(param, counts);
        std::ifstream in("crossSection.json");
        std::stringstream text;
        text << in.rdbuf();
        return text.str();
    };
    std::string json = written();
    CHECK(json.find("\"sqrt_s_GeV\": null,") != std::string::npos);
    CHECK(json.find("\"random_seed\": 11\n") != std::string::npos);
    param.collision.sqrtS = 5020.;
    param.random.useSeedList = true;
    json = written();
    CHECK(json.find("\"sqrt_s_GeV\": 5020,") != std::string::npos);
    CHECK(json.find("\"random_seed\": null\n") != std::string::npos);
    removeFiles();
}

TEST_CASE("writeCrossSectionFile writes the counts and the estimate") {
    removeFiles();
    Parameters param;
    param.collision.bMin = 0.;
    param.collision.bMax = 4.;
    param.collision.projectile = "p";
    param.collision.target = "Pb";
    param.collision.crossSectionMode = true;
    TrialCounts counts;
    counts.trials = 4;
    counts.inelastic = 2;
    counts.rejectedOffLattice = 1;
    writeCrossSectionFile(param, counts);
    std::ifstream in("crossSection.json");
    std::stringstream text;
    text << in.rdbuf();
    const std::string json = text.str();
    CHECK(json.find("{") == 0);
    CHECK(json.find("\"trials\": 4,") != std::string::npos);
    CHECK(json.find("\"inelastic\": 2,") != std::string::npos);
    CHECK(json.find("\"rejected_off_lattice\": 1,") != std::string::npos);
    CHECK(json.find("\"cross_section_mode\": true,") != std::string::npos);
    CHECK(json.find("\"target\": \"Pb\",") != std::string::npos);
    const std::string key = "\"sigma_inel_mb\": ";
    REQUIRE(json.find(key) != std::string::npos);
    // half of 160 pi mb
    CHECK(
        std::stod(json.substr(json.find(key) + key.size()))
        == doctest::Approx(80. * M_PI));
    removeFiles();
}

TEST_CASE(
    "Init::sampleTrials records the given number of trials and writes no "
    "event files") {
    removeFiles();
    Sampler sampler("O", 0., 12., /*mode=*/true);
    TrialCounts counts;
    {
        CrossSectionLog log(0, true);
        sampler.sampleTrials(100, &log);
        counts = log.counts();
    }
    CHECK(counts.trials == 100);
    const auto trials = readRows("crossSectionTrials0.dat");
    REQUIRE(trials.size() == 100);
    long long accepted = 0;
    int unwounded = 0;
    for (std::size_t i = 0; i < trials.size(); i++) {
        REQUIRE(trials[i].size() == 8);
        CHECK(trials[i][0] == "0");
        CHECK(trials[i][1] == std::to_string(i + 1));
        // the lattice vector can be longer than bMax by half a diagonal
        CHECK(std::stod(trials[i][2]) <= 12. + 0.5 * std::sqrt(0.5));
        if (trials[i][3] == "1") {
            accepted++;
            CHECK(std::stoi(trials[i][4]) >= 2);
            CHECK(std::stod(trials[i][6]) > 0.);
            CHECK(std::stod(trials[i][7]) > 0.);
        } else if (trials[i][4] == "0") {
            // no wounded nucleons: the lattice quantities are not computed
            unwounded++;
            CHECK(trials[i][5] == "0");
            CHECK(trials[i][6] == "0");
            CHECK(trials[i][7] == "0");
        }
    }
    CHECK(accepted == counts.inelastic);
    CHECK(accepted > 0);
    CHECK(unwounded > 0);
    for (const char *name : kEventFiles) CHECK_FALSE(fileExists(name));
    removeFiles();
}

TEST_CASE("Init::sampleTrials notices a lattice too small for the nuclei") {
    removeFiles();
    auto sample = [](int L) {
        Sampler sampler("O", 0., 12., /*mode=*/true, L);
        CrossSectionLog log(0, false);
        sampler.sampleTrials(200, &log);
        return log.counts();
    };
    const TrialCounts large = sample(24);
    const TrialCounts small = sample(6);
    CHECK(large.rejectedOffLattice == 0);
    // the same trials, of which the small lattice loses peripheral ones
    CHECK(small.rejectedOffLattice > 0);
    CHECK(small.inelastic < large.inelastic);
    CHECK(small.inelastic + small.rejectedOffLattice >= large.inelastic);
}

TEST_CASE("crossSectionMode draws the same trials as a normal run") {
    // with the same random numbers, an event stops at its first inelastic
    // trial, up to which the trials are the same
    removeFiles();
    {
        Sampler sampler("O", 0., 12., /*mode=*/false);
        CrossSectionLog log(0, true);
        sampler.sampleEvent(&log);
        CHECK(log.counts().inelastic == 1);
    }
    CHECK(fileExists("NpartList0.dat"));
    const auto normal = readRows("crossSectionTrials0.dat");
    REQUIRE_FALSE(normal.empty());
    CHECK(normal.back()[3] == "1");
    removeFiles();
    {
        Sampler sampler("O", 0., 12., /*mode=*/true);
        CrossSectionLog log(0, true);
        sampler.sampleTrials(static_cast<int>(normal.size()), &log);
    }
    CHECK(readRows("crossSectionTrials0.dat") == normal);
    removeFiles();
}

TEST_CASE("PrettyOstream::showInfo turns the info messages off and on") {
    std::ostringstream captured;
    std::streambuf *const terminal = std::cout.rdbuf(captured.rdbuf());
    PrettyOstream messager;
    PrettyOstream::showInfo(false);
    messager.info("hidden");
    messager.warning("a warning");
    PrettyOstream::showInfo(true);
    messager.info("shown");
    std::cout.rdbuf(terminal);
    CHECK(captured.str().find("hidden") == std::string::npos);
    CHECK(captured.str().find("a warning") != std::string::npos);
    CHECK(captured.str().find("shown") != std::string::npos);
}
