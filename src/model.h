#pragma once
#include <array>
#include <vector>
#include <string>
#include <cmath>

// Genotype space.
//
// Three loci. cyp51A is categorical because the alleles are alternatives at one
// locus, not independent features you can stack. msh6 and DHODH are binary.
// 5 * 2 * 2 = 20 genotypes, small enough to hold the transition matrix dense.

// CYP_NONCYP is not a cyp51A allele at all: it is wild-type cyp51A with
// resistance conferred elsewhere, by hmg1 or by efflux overexpression. It sits
// at this locus because in a clinical isolate it is an alternative to carrying
// a cyp51A allele, not something stacked on top of one. Leaving it out was the
// fourth version's known gap: Buil 2019 reports roughly 15% of recent Dutch
// resistant isolates with wild-type cyp51A, and Danish national surveillance
// independently puts it at 19.7% (13 of 66), so those isolates were being
// forced into TR34/L98H, which is why TR34 came out overpredicted.
enum Cyp51A { CYP_WT = 0, CYP_TR34 = 1, CYP_TR46 = 2, CYP_G54 = 3, CYP_M172V = 4, CYP_NONCYP = 5 };
constexpr int N_CYP = 6;
constexpr int N_GENO = N_CYP * 2 * 2;
constexpr int N_PATCH = 2;          // 0 = sprayed hotspot, 1 = untreated bulk

// Compounds. The first four are the medical triazoles; the next five are the
// agricultural DMIs that Snelders 2012 found structurally similar to them and
// cross-selecting. Keeping them separate is the point of this version: the
// question is which field compound erodes which clinical drug.
enum Compound { ITC = 0, VRC, POS, ISA, TEBU, PROPI, EPOXI, DIFEN, BROMU };
constexpr int N_COMPOUND = 9;
constexpr int N_CLINICAL = 4;
const char* const COMPOUND_NAME[N_COMPOUND] = {
    "itraconazole", "voriconazole", "posaconazole", "isavuconazole",
    "tebuconazole", "propiconazole", "epoxiconazole", "difenoconazole", "bromuconazole"
};

inline int geno_index(int cyp, int msh6, int dhodh) { return (cyp * 2 + msh6) * 2 + dhodh; }
inline int cyp_of(int g)   { return g / 4; }
inline int msh6_of(int g)  { return (g / 2) % 2; }
inline int dhodh_of(int g) { return g % 2; }

const char* const CYP_NAME[N_CYP] = { "WT", "TR34/L98H", "TR46/Y121F/T289A", "G54", "M172V", "non-cyp51A" };

struct Params {
    // Mutation, per spore per generation. mu0 is the measured rate; the rest are
    // multiples of it so the sweep stays interpretable.
    double mu0        = 2.78e-10;
    double tr34_mult  = 1.0;        // free: tandem repeat formation has never been measured
    double tr46_mult  = 0.3;
    double g54_mult   = 1.0;
    double m172_mult  = 0.5;
    double noncyp_mult = 1.0;    // free: hmg1 plus efflux, no measured rate
    double dhodh_mult = 1.0;

    double k_mut = 4.6;             // msh6-G233A mutation rate multiplier

    // msh6-G233A is standing variation, not something that appears during the
    // azole era. Bottery 2024 finds it in 85% of clade A and 3 of 95 clade B
    // isolates, so it predates the spraying and sits at high frequency in one
    // clade. Trying to generate it de novo under selection was the first
    // version's mistake: a modifier with no direct fitness effect does not rise
    // in a deterministic model, and the linkage came out at zero.
    double msh6_init = 0.85;

    // Intrinsic fitness relative to wild type, no drug present.
    double w_tr34 = 1.00;           // the parameter the literature argues about
    double w_tr46 = 1.00;
    double w_g54  = 0.98;
    double w_m172 = 0.99;
    double w_noncyp = 0.99;      // efflux overexpression is usually costly
    double w_msh6 = 1.00;           // measured: no detectable cost
    double w_dhodh = 1.00;

    // Azole kill: Hill curve in exposure against the allele's MIC for that
    // specific compound. A single MIC per allele was the version-two mistake.
    // The alleles are not uniformly resistant: TR46 resists voriconazole and
    // isavuconazole while staying workable on posaconazole, and G54 resists
    // itraconazole and posaconazole while leaving voriconazole susceptible.
    // Collapsing that to one number made TR46 four times too common and put the
    // allele rank order in the wrong sequence.
    std::array<std::array<double, N_COMPOUND>, N_CYP> mic{};
    double hill = 2.0;

    // Exposure is in units of the wild-type MIC, so mic_dhodh_wt is 1 by
    // definition. The mutant value was a guess of 32 until we checked it
    // against Buil 2022: wild-type olorofim MICs run 0.016-0.063 mg/L across
    // seven parent strains, while every G119 mutant came in at >8 mg/L, so the
    // true fold-resistance is at least 130x and probably 250-500x. Raising the
    // value from 32 to 258 changes nothing, because the model saturates near
    // 8x: above that the mutant already survives peak exposure essentially
    // intact. The measurement's value is in ruling out the regime below 8x,
    // which is the only one where this parameter moves the forecast.
    double mic_dhodh_wt = 1.0;
    double mic_dhodh_mut = 258.0;

    // Spatial structure. Without this the model drives resistance to fixation,
    // which is what version one did: uniform exposure over the whole reservoir
    // leaves nowhere for wild type to persist. Real azole exposure is
    // concentrated in a small share of the reservoir (compost, bulb waste,
    // woodchip), and the bulk is untouched.
    double phi = 0.08;              // share of the reservoir that gets sprayed
    double mig = 0.02;              // spore exchange between patches per generation

    double clinical_azole = 0.0;
    int generations_per_year = 12;
};

struct Schedule {
    std::vector<double> year;
    std::vector<double> level;

    double at(double t) const {
        if (year.empty()) return 0.0;
        if (t <= year.front()) return level.front();
        if (t >= year.back())  return level.back();
        for (size_t i = 1; i < year.size(); ++i) {
            if (t <= year[i]) {
                double f = (t - year[i-1]) / (year[i] - year[i-1]);
                return level[i-1] + f * (level[i] - level[i-1]);
            }
        }
        return level.back();
    }
};

struct Result {
    std::vector<double> year;
    std::vector<std::array<double, N_CLINICAL>> clinical_lost;  // resistant share per medical azole
    std::vector<std::array<double, N_GENO>> mixed;   // whole reservoir, patch-weighted
    std::vector<double> hotspot_resistant;  // what soil sampling near farms picks up
    std::vector<double> mixed_resistant;    // what patients actually inhale
    std::vector<double> tr34_share;
    std::vector<double> noncyp_share;
    std::vector<double> msh6_in_tr34;
    std::vector<double> dhodh_mut;
};

// agri holds one schedule per agricultural compound, indexed TEBU..BROMU minus TEBU.
Result run_model(const Params& p,
                 const std::array<Schedule, 5>& agri,
                 const Schedule& dhodh_drug,
                 double t_start, double t_end);

bool load_mic_matrix(const char* path, Params& p);
std::array<Schedule, 5> load_deployment(const char* path);

double time_to_threshold(const Result& r, const std::vector<double>& series, double threshold);
