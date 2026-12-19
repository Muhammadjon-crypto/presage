#include "model.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#ifdef _OPENMP
#include <omp.h>
#endif

// Ipflufenoquin and the other agricultural DHODH inhibitors are approved and in
// use now, so the clock starts in the mid twenties. These three are the decision
// the model exists to inform.
static Schedule dhodh_scenario(const std::string& name, double peak) {
    Schedule s;
    if (name == "none") { s.year = {2020, 2100}; s.level = {0.0, 0.0}; }
    else if (name == "slow") {
        s.year  = {2020, 2026, 2035, 2050, 2100};
        s.level = {0.0, 0.0, 0.25 * peak, 0.35 * peak, 0.35 * peak};
    } else {
        s.year  = {2020, 2026, 2035, 2045, 2100};
        s.level = {0.0, 0.05 * peak, 0.55 * peak, 1.00 * peak, 1.00 * peak};
    }
    return s;
}

// The 2010 snapshot turned out not to identify the model: parameter sets
// differing by nine orders of magnitude scored the same to six decimals. A
// single survey says where the system is, never how it got there, and an
// evolutionary model is a claim about how it got there. So the fit is now
// against a trajectory.
struct TrajPoint { bool period; double y0, y1, value, weight; };

struct Targets {
    std::vector<TrajPoint> traj;
    // allele composition among resistant patients, same Dutch cohort
    double tr34_share = 0.706, tr34_w = 1.0;
    double tr46_share = 0.055, tr46_w = 1.0;
    double point_share = 0.09, point_w = 0.4;   // G54 + M172V, derived not counted
    double noncyp_share = 0.15, noncyp_w = 1.0; // wild-type cyp51A, efflux/hmg1
    bool load_alleles(const char* path) {
        std::ifstream f(path);
        if (!f) return false;
        std::string line; bool header = false;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            if (!header) { header = true; continue; }
            std::stringstream ss(line); std::string k, v, w;
            std::getline(ss, k, ','); std::getline(ss, v, ','); std::getline(ss, w, ',');
            double val = std::atof(v.c_str()), wt = std::atof(w.c_str());
            if (k == "tr34") { tr34_share = val; tr34_w = wt; }
            else if (k == "tr46") { tr46_share = val; tr46_w = wt; }
            else if (k == "point_mutations") { point_share = val; point_w = wt; }
            else if (k == "noncyp") { noncyp_share = val; noncyp_w = wt; }
        }
        return true;
    }
    bool load(const char* path) {
        std::ifstream f(path);
        if (!f) return false;
        std::string line; bool header = false;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            if (!header) { header = true; continue; }
            std::stringstream ss(line); std::string c;
            TrajPoint p{};
            std::getline(ss, c, ','); p.period = (c == "period");
            std::getline(ss, c, ','); p.y0 = std::atof(c.c_str());
            std::getline(ss, c, ','); p.y1 = std::atof(c.c_str());
            std::getline(ss, c, ','); p.value = std::atof(c.c_str());
            std::getline(ss, c, ','); p.weight = std::atof(c.c_str());
            traj.push_back(p);
        }
        return !traj.empty();
    }
};

static size_t index_at(const Result& r, double y) {
    size_t k = 0; double best = 1e18;
    for (size_t i = 0; i < r.year.size(); ++i) {
        double d = std::fabs(r.year[i] - y);
        if (d < best) { best = d; k = i; }
    }
    return k;
}

static double score_run(const Result& r, const Targets& t) {
    if (r.year.empty()) return 1e18;
    auto le = [](double got, double want) {
        return std::pow(std::log(std::max(got, 1e-12) / std::max(want, 1e-12)), 2.0);
    };

    double s = 0.0;
    for (const auto& p : t.traj) {
        double got;
        if (p.period) {
            // average the model over the reporting window rather than reading
            // the midpoint, because the published figure is a 5-year proportion
            double sum = 0.0; int n = 0;
            for (size_t i = 0; i < r.year.size(); ++i)
                if (r.year[i] >= p.y0 && r.year[i] <= p.y1) { sum += r.mixed_resistant[i]; ++n; }
            if (n == 0) return 1e18;
            got = sum / n;
        } else {
            got = r.mixed_resistant[index_at(r, p.y0)];
        }
        s += p.weight * le(got, p.value);
    }

    // allele composition among resistant spores at the end of the series.
    // Three groups, because that is what the Dutch cohort reports: TR34 and
    // TR46 counted, the point mutations only as a derived remainder once the
    // non-cyp51A mechanisms are taken out. This model has no non-cyp51A state,
    // which is a real gap and the reason the third group carries less weight.
    size_t k = index_at(r, 2016.0);
    double res = 0.0, tr34 = 0.0, tr46 = 0.0, pts = 0.0, ncy = 0.0;
    for (int g = 0; g < N_GENO; ++g) {
        int c = cyp_of(g);
        if (c == CYP_WT) continue;
        res += r.mixed[k][g];
        if (c == CYP_TR34) tr34 += r.mixed[k][g];
        else if (c == CYP_TR46) tr46 += r.mixed[k][g];
        else if (c == CYP_NONCYP) ncy += r.mixed[k][g];
        else pts += r.mixed[k][g];
    }
    if (res > 0) {
        s += t.tr34_w  * le(tr34 / res, t.tr34_share);
        s += t.tr46_w  * le(tr46 / res, t.tr46_share);
        s += t.point_w * le(pts  / res, t.point_share);
        s += t.noncyp_w * le(ncy / res, t.noncyp_share);
    }
    return s;
}

static void write_series(const char* path, const Result& r) {
    std::ofstream f(path);
    f << "year,hotspot_resistant,mixed_resistant,tr34_share,noncyp_share,msh6_in_tr34,dhodh_mut";
    for (int g = 0; g < N_GENO; ++g)
        f << ",g" << g << "_" << CYP_NAME[cyp_of(g)]
          << (msh6_of(g) ? "+msh6" : "") << (dhodh_of(g) ? "+dhodh" : "");
    f << "\n";
    f.precision(10);
    for (size_t i = 0; i < r.year.size(); ++i) {
        f << r.year[i] << "," << r.hotspot_resistant[i] << "," << r.mixed_resistant[i]
          << "," << r.tr34_share[i] << "," << r.noncyp_share[i] << "," << r.msh6_in_tr34[i] << "," << r.dhodh_mut[i];
        for (int g = 0; g < N_GENO; ++g) f << "," << r.mixed[i][g];
        f << "\n";
    }
}

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "scenario";

    if (mode == "scenario") {
        std::string which = (argc > 2) ? argv[2] : "azole-like";
        const char* out = (argc > 3) ? argv[3] : "scenario.csv";
        Params p;
        if (!load_mic_matrix("config/mic_matrix.csv", p)) { std::fprintf(stderr, "cannot read config/mic_matrix.csv\n"); return 1; }
        if (argc > 7) {   // optional calibrated values from the sweep
            p.w_tr34 = atof(argv[4]); p.tr34_mult = atof(argv[5]);
            p.phi = atof(argv[6]);    p.mig = atof(argv[7]);
        }
        // Let the hypermutator multiplier be overridden so the counterfactual
        // (what if the agricultural lineage were not a hypermutator) can be run
        // against the same calibration.
        if (argc > 8) p.k_mut = atof(argv[8]);
        if (argc > 10) { p.tr46_mult = atof(argv[9]); p.g54_mult = atof(argv[10]); }
        if (argc > 11) p.m172_mult = atof(argv[11]);
        if (argc > 12) p.noncyp_mult = atof(argv[12]);
        Result r = run_model(p, load_deployment("config/deployment.csv"), dhodh_scenario(which, 1.0), 1970.0, 2100.0);
        write_series(out, r);

        Targets tg; (void)(tg.load("config/trajectory_nl.csv") && tg.load_alleles("config/alleles_nl.csv"));
        std::printf("  Netherlands trajectory, model against Buil 2019:\n");
        for (const auto& pt : tg.traj) {
            double got;
            if (pt.period) {
                double sum = 0.0; int n = 0;
                for (size_t i = 0; i < r.year.size(); ++i)
                    if (r.year[i] >= pt.y0 && r.year[i] <= pt.y1) { sum += r.mixed_resistant[i]; ++n; }
                got = n ? sum / n : 0.0;
            } else got = r.mixed_resistant[index_at(r, pt.y0)];
            std::printf("    %-11s observed %.4f   model %.4f\n",
                        pt.period ? "period" : "year", pt.value, got);
        }
        size_t k = index_at(r, 2016.0);
        std::printf("  msh6 linkage (held out) %.4f\n", r.msh6_in_tr34[k]);
        std::printf("  2010 share of inhaled spores not cleared by each medical azole:\n");
        for (int cz = 0; cz < N_CLINICAL; ++cz)
            std::printf("    %-15s %.4f\n", COMPOUND_NAME[cz], r.clinical_lost[k][cz]);
        double t5 = time_to_threshold(r, r.dhodh_mut, 0.05);
        std::printf("  DHODH resistance reaches 5%%: %s\n",
                    t5 < 0 ? "not before 2050" : std::to_string(t5).c_str());
        return 0;
    }

    if (mode == "sweep") {
        const char* out = (argc > 2) ? argv[2] : "sweep.csv";
        // Relative allele frequency is set by relative mutation supply, so TR46 and G54
// cannot stay at invented values while TR34 is fitted: the sweep just pushes
// TR34 below them to satisfy prevalence and the rank order inverts. All three
// are free here. w_tr34 is coarse because it has already been profiled.
        const int NW = 5, NM = 11, N46 = 11, N54 = 11, NP = 15, NG = 15;

        struct Row { double w, mu, mu46, mu54, phi, mig, hot, mix, tr34, msh6, score; };
        std::vector<Row> rows(static_cast<size_t>(NW) * NM * N46 * N54 * NP * NG);

        auto agri = load_deployment("config/deployment.csv");
        Schedule dh = dhodh_scenario("none", 1.0);
        Targets tg; (void)(tg.load("config/trajectory_nl.csv") && tg.load_alleles("config/alleles_nl.csv"));

        Params base; load_mic_matrix("config/mic_matrix.csv", base);

        #pragma omp parallel for collapse(2) schedule(dynamic)
        for (int i = 0; i < NW; ++i) {
            for (int j = 0; j < NM; ++j) {
                for (int u = 0; u < N46; ++u) {
                for (int v = 0; v < N54; ++v) {
                for (int a = 0; a < NP; ++a) {
                for (int b = 0; b < NG; ++b) {
                    Params p = base;
                    p.w_tr34    = 0.94 + (1.02 - 0.94) * i / (NW - 1);   // narrowed: already profiled to 0.96-1.03
                    p.tr34_mult = std::pow(10.0, -2.0 + 4.0 * j / (NM - 1));
                    p.tr46_mult = std::pow(10.0, -3.0 + 3.0 * u / (N46 - 1));
                    p.g54_mult  = std::pow(10.0, -2.0 + 3.0 * v / (N54 - 1));
                    p.phi       = std::pow(10.0, -4.0 + 3.9 * a / (NP - 1));   // 1e-4 to 0.79
                    p.mig       = std::pow(10.0, -4.0 + 3.98 * b / (NG - 1));  // 1e-4 to 0.95, was hitting the ceiling

                    Result r = run_model(p, agri, dh, 1970.0, 2024.0);
                    size_t idx = (((((static_cast<size_t>(i) * NM + j) * N46 + u) * N54 + v) * NP + a) * NG + b);
                    if (r.year.empty()) {
                        rows[idx] = {p.w_tr34,p.tr34_mult,p.tr46_mult,p.g54_mult,p.phi,p.mig,0,0,0,0,1e18};
                        continue;
                    }
                    size_t k = index_at(r, 2016.0);
                    rows[idx] = { p.w_tr34, p.tr34_mult, p.tr46_mult, p.g54_mult, p.phi, p.mig,
                                  r.hotspot_resistant[k], r.mixed_resistant[k],
                                  r.tr34_share[k], r.msh6_in_tr34[k], score_run(r, tg) };
                }}}}
            }
        }

        std::ofstream f(out);
        f << "w_tr34,tr34_mult,tr46_mult,g54_mult,phi,mig,hotspot_2010,mixed_2010,tr34_share_2010,msh6_in_tr34_2010,score\n";
        f.precision(10);
        Row best = rows[0];
        for (const auto& r : rows) {
            f << r.w << "," << r.mu << "," << r.mu46 << "," << r.mu54 << "," << r.phi << ","
              << r.mig << "," << r.hot << "," << r.mix << "," << r.tr34 << "," << r.msh6
              << "," << r.score << "\n";
            if (r.score < best.score) best = r;
        }
        std::printf("sweep -> %s  (%zu points)\n", out, rows.size());
        std::printf("  best: w_tr34=%.4f mu34=%.4g mu46=%.4g mu54=%.4g phi=%.4g mig=%.4g score=%.5g\n",
                    best.w, best.mu, best.mu46, best.mu54, best.phi, best.mig, best.score);
        std::printf("  at best: hotspot %.4f  mixed %.4f  tr34 share %.3f  msh6 linkage %.3f\n",
                    best.hot, best.mix, best.tr34, best.msh6);
        return 0;
    }

    if (mode == "score") {
        // Evaluate one parameter vector and print its score. Exists so an
        // optimiser can drive the model from outside instead of me grinding
        // finer and finer grids, which was starting to produce artifacts:
        // a narrowed grid that no longer contained the previous optimum came
        // back with a worse fit and a different best point.
        if (argc < 8) { std::fprintf(stderr, "score w mu34 mu46 mu54 phi mig [mu172] [muNoncyp]\n"); return 1; }
        Params p;
        if (!load_mic_matrix("config/mic_matrix.csv", p)) return 1;
        p.w_tr34    = atof(argv[2]);
        p.tr34_mult = atof(argv[3]);
        p.tr46_mult = atof(argv[4]);
        p.g54_mult  = atof(argv[5]);
        p.phi       = atof(argv[6]);
        p.mig       = atof(argv[7]);
        if (argc > 8) p.m172_mult = atof(argv[8]);
        if (argc > 9) p.noncyp_mult = atof(argv[9]);
        auto agri = load_deployment("config/deployment.csv");
        Schedule dh = dhodh_scenario("none", 1.0);
        Result r = run_model(p, agri, dh, 1970.0, 2024.0);
        Targets tg; (void)(tg.load("config/trajectory_nl.csv") && tg.load_alleles("config/alleles_nl.csv"));
        if (r.year.empty()) { std::printf("1e18\n"); return 0; }
        std::printf("%.10g\n", score_run(r, tg));
        return 0;
    }

    std::fprintf(stderr, "usage: %s [scenario <none|slow|azole-like> <out.csv> [w mu phi mig] | sweep <out.csv>]\n", argv[0]);
    return 1;
}
