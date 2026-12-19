#include "model.h"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <cstdio>
#include <cstdlib>

namespace {

void mutation_row(const Params& p, int g, std::array<double, N_GENO>& row) {
    row.fill(0.0);
    int cyp = cyp_of(g), msh6 = msh6_of(g), dh = dhodh_of(g);
    double boost = msh6 ? p.k_mut : 1.0;

    // Only cyp51A wild type can pick up a resistance allele. Reversion is left
    // out: losing a tandem repeat is possible but unmeasured and selection would
    // swamp it anyway.
    if (cyp == CYP_WT) {
        row[geno_index(CYP_TR34,  msh6, dh)] += p.mu0 * p.tr34_mult * boost;
        row[geno_index(CYP_TR46,  msh6, dh)] += p.mu0 * p.tr46_mult * boost;
        row[geno_index(CYP_G54,   msh6, dh)] += p.mu0 * p.g54_mult  * boost;
        row[geno_index(CYP_M172V, msh6, dh)] += p.mu0 * p.m172_mult * boost;
        row[geno_index(CYP_NONCYP, msh6, dh)] += p.mu0 * p.noncyp_mult * boost;
    }
    if (dh == 0) row[geno_index(cyp, msh6, 1)] += p.mu0 * p.dhodh_mult * boost;

    // No transitions at the msh6 locus. It is standing variation set in the
    // initial condition; the clade frequency is not something the azole era
    // creates.
    double leaving = 0.0;
    for (int h = 0; h < N_GENO; ++h) leaving += row[h];
    row[g] = 1.0 - leaving;
}

double intrinsic_fitness(const Params& p, int g) {
    double w = 1.0;
    switch (cyp_of(g)) {
        case CYP_TR34:  w *= p.w_tr34; break;
        case CYP_TR46:  w *= p.w_tr46; break;
        case CYP_G54:   w *= p.w_g54;  break;
        case CYP_M172V: w *= p.w_m172; break;
        case CYP_NONCYP: w *= p.w_noncyp; break;
        default: break;
    }
    if (msh6_of(g))  w *= p.w_msh6;
    if (dhodh_of(g)) w *= p.w_dhodh;
    return w;
}

double survival(double exposure, double mic, double hill) {
    if (exposure <= 0.0) return 1.0;
    return 1.0 / (1.0 + std::pow(exposure / mic, hill));
}

} // namespace

Result run_model(const Params& p,
                 const std::array<Schedule, 5>& agri,
                 const Schedule& dhodh_drug,
                 double t_start, double t_end)
{
    std::vector<std::array<double, N_GENO>> M(N_GENO);
    for (int g = 0; g < N_GENO; ++g) mutation_row(p, g, M[g]);

    // Both patches start at the same clade composition: wild type at cyp51A,
    // msh6-G233A already segregating at its observed frequency.
    double x[N_PATCH][N_GENO];
    for (int q = 0; q < N_PATCH; ++q) {
        for (int g = 0; g < N_GENO; ++g) x[q][g] = 0.0;
        x[q][geno_index(CYP_WT, 1, 0)] = p.msh6_init;
        x[q][geno_index(CYP_WT, 0, 0)] = 1.0 - p.msh6_init;
    }

    const double share[N_PATCH] = { p.phi, 1.0 - p.phi };
    Result out;
    double dt = 1.0 / p.generations_per_year;

    for (double t = t_start; t <= t_end + 1e-9; t += dt) {
        double agri_level[5];
        for (int k = 0; k < 5; ++k) agri_level[k] = agri[k].at(t);
        double D_hot = dhodh_drug.at(t);

        for (int q = 0; q < N_PATCH; ++q) {
            double D = (q == 0) ? D_hot : 0.0;

            double wx[N_GENO], norm = 0.0;
            for (int g = 0; g < N_GENO; ++g) {
                int c = cyp_of(g);
                // Every compound in the field acts at once, each against this
                // allele's own MIC for it. A spore has to get through all of them.
                double kill = 1.0;
                if (q == 0) {
                    for (int k = 0; k < 5; ++k)
                        kill *= survival(agri_level[k], p.mic[c][TEBU + k], p.hill);
                }
                double w = intrinsic_fitness(p, g) * kill
                         * survival(D, dhodh_of(g) ? p.mic_dhodh_mut : p.mic_dhodh_wt, p.hill);
                wx[g] = w * x[q][g];
                norm += wx[g];
            }
            if (norm <= 0.0) continue;
            for (int g = 0; g < N_GENO; ++g) wx[g] /= norm;

            double nx[N_GENO];
            for (int g = 0; g < N_GENO; ++g) nx[g] = 0.0;
            for (int g = 0; g < N_GENO; ++g) {
                if (wx[g] <= 0.0) continue;
                for (int h = 0; h < N_GENO; ++h)
                    if (M[g][h] > 0.0) nx[h] += wx[g] * M[g][h];
            }
            for (int g = 0; g < N_GENO; ++g) x[q][g] = nx[g];
        }

        // Spore exchange. Conidia travel, so the sprayed patch is continually
        // reseeded with wild type from the bulk and the bulk picks up resistant
        // spores from the hotspots. This is what stops either patch fixing, and
        // it is why the observed prevalence sits in the percent range instead of
        // at 0 or 1.
        if (p.mig > 0.0) {
            double mixed[N_GENO];
            for (int g = 0; g < N_GENO; ++g)
                mixed[g] = share[0] * x[0][g] + share[1] * x[1][g];
            for (int q = 0; q < N_PATCH; ++q)
                for (int g = 0; g < N_GENO; ++g)
                    x[q][g] = (1.0 - p.mig) * x[q][g] + p.mig * mixed[g];
        }

        double frac = std::fmod(t - t_start, 1.0);
        if (frac < dt * 0.5 || (1.0 - frac) < dt * 0.5) {
            std::array<double, N_GENO> mixed{};
            for (int g = 0; g < N_GENO; ++g)
                mixed[g] = share[0] * x[0][g] + share[1] * x[1][g];

            double hot_res = 0.0, mix_res = 0.0, tr34 = 0.0, dhm = 0.0;
            double tr34_tot = 0.0, tr34_msh6 = 0.0;
            for (int g = 0; g < N_GENO; ++g) {
                if (cyp_of(g) != CYP_WT) { hot_res += x[0][g]; mix_res += mixed[g]; }
                if (cyp_of(g) == CYP_TR34) {
                    tr34 += mixed[g];
                    tr34_tot += mixed[g];
                    if (msh6_of(g)) tr34_msh6 += mixed[g];
                }
                if (dhodh_of(g)) dhm += mixed[g];
            }

            // For each medical azole, the share of the reservoir a patient
            // inhales that would not be cleared by that drug. This is the output
            // that matters: not "resistance" in the abstract but which drug is
            // gone.
            std::array<double, N_CLINICAL> lost{};
            for (int cz = 0; cz < N_CLINICAL; ++cz) {
                double bad = 0.0;
                for (int g = 0; g < N_GENO; ++g)
                    if (p.mic[cyp_of(g)][cz] >= 8.0) bad += mixed[g];
                lost[cz] = bad;
            }
            out.clinical_lost.push_back(lost);

            out.year.push_back(t);
            out.mixed.push_back(mixed);
            out.hotspot_resistant.push_back(hot_res);
            out.mixed_resistant.push_back(mix_res);
            double noncyp = 0.0;
            for (int g = 0; g < N_GENO; ++g) if (cyp_of(g) == CYP_NONCYP) noncyp += mixed[g];
            out.tr34_share.push_back(mix_res > 0 ? tr34 / mix_res : 0.0);
            out.noncyp_share.push_back(mix_res > 0 ? noncyp / mix_res : 0.0);
            out.msh6_in_tr34.push_back(tr34_tot > 0 ? tr34_msh6 / tr34_tot : 0.0);
            out.dhodh_mut.push_back(dhm);
        }
    }
    return out;
}

double time_to_threshold(const Result& r, const std::vector<double>& series, double threshold)
{
    for (size_t i = 0; i < series.size(); ++i) {
        if (series[i] >= threshold) {
            if (i == 0) return r.year[0];
            double y0 = series[i-1], y1 = series[i];
            double f = (threshold - y0) / (y1 - y0);
            return r.year[i-1] + f * (r.year[i] - r.year[i-1]);
        }
    }
    return -1.0;
}


// Parameters that are fixed rather than fitted can be overridden from the
// environment, so the sensitivity sweep can vary them without touching the
// command line every other tool depends on.
static double env_or(const char* name, double fallback) {
    const char* v = std::getenv(name);
    return v ? std::atof(v) : fallback;
}

bool load_mic_matrix(const char* path, Params& p) {
    std::ifstream f(path);
    if (!f) return false;
    // default everything to no resistance so a missing row is obvious
    for (int a = 0; a < N_CYP; ++a)
        for (int c = 0; c < N_COMPOUND; ++c) p.mic[a][c] = 1.0;

    std::string line;
    bool header_seen = false;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (!header_seen) { header_seen = true; continue; }
        std::stringstream ss(line);
        std::string cell;
        std::getline(ss, cell, ',');
        int a = -1;
        for (int i = 0; i < N_CYP; ++i) if (cell == CYP_NAME[i]) a = i;
        if (a < 0) continue;
        for (int c = 0; c < N_COMPOUND; ++c) {
            if (!std::getline(ss, cell, ',')) break;
            p.mic[a][c] = std::atof(cell.c_str());
        }
    }
    // apply any environment overrides to the fixed parameters
    p.k_mut     = env_or("AFP_KMUT",     p.k_mut);
    p.msh6_init = env_or("AFP_MSH6INIT", p.msh6_init);
    p.hill      = env_or("AFP_HILL",     p.hill);
    p.generations_per_year = (int)env_or("AFP_GENS", p.generations_per_year);
    p.mic_dhodh_mut = env_or("AFP_MICDHODH", p.mic_dhodh_mut);
    double scale = env_or("AFP_MICSCALE", 1.0);
    if (scale != 1.0)
        for (int a = 1; a < N_CYP; ++a)
            for (int c = 0; c < N_COMPOUND; ++c)
                if (p.mic[a][c] > 1.0) p.mic[a][c] *= scale;
    return true;
}

std::array<Schedule, 5> load_deployment(const char* path) {
    std::array<Schedule, 5> out;
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "cannot open %s\n", path); return out; }
    std::string line;
    bool header_seen = false;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (!header_seen) { header_seen = true; continue; }
        std::stringstream ss(line);
        std::string cell;
        std::getline(ss, cell, ',');
        double yr = std::atof(cell.c_str());
        for (int k = 0; k < 5; ++k) {
            if (!std::getline(ss, cell, ',')) break;
            out[k].year.push_back(yr);
            out[k].level.push_back(std::atof(cell.c_str()));
        }
    }
    return out;
}
