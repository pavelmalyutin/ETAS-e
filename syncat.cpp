#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <chrono>
#include <random>
#include <stdexcept>
#include <numeric>

#ifdef _OPENMP
#include <omp.h>
#endif

// ============================================================
// CONSTANTS
// ============================================================

static const double PI      = 3.14159265358979323846;
static const double DEG2RAD = PI / 180.0;
static const double EARTH_R = 6371.0; // km

// ============================================================
// DATA STRUCTURES
// ============================================================

/// Single earthquake event in the catalog
struct Event {
    double t;       // time (days since epoch)
    double mag;     // moment magnitude Mw
    double lon;     // longitude (degrees)
    double lat;     // latitude  (degrees)
    double depth;   // depth (km)
    int    gen;     // generation (0 = background)
    int    parent;  // index of parent event (-1 for background)
};

/// Spatial table: each node stores lon, lat, b-value and a CDF over magnitudes
struct SpaceMagTable {
    std::vector<double> lon, lat, b;
    std::vector<std::vector<double>> cdf; // cdf[node][mag_bin]
    std::vector<double> mags;             // magnitude bin centres
    int N = 0;
};

/// Spatial table: lon, lat, scalar value (productivity or A-parameter)
struct SpaceScalarTable {
    std::vector<double> lon, lat, val;
    int N = 0;
};

/// Spatial table: fault azimuth CDF per node
struct FaultAzTable {
    std::vector<double> lon, lat;
    std::vector<bool>   isotropic; // true → draw az uniformly
    std::vector<std::vector<double>> cdf; // cdf[node][az_bin]
    std::vector<double> azimuths;
    int N = 0;
};

// ============================================================
// RANDOM NUMBER UTILITIES  (single mt19937 engine per thread)
// ============================================================

/// Returns a thread-local Mersenne Twister seeded from hardware entropy
static std::mt19937& rng() {
    thread_local std::mt19937 engine(std::random_device{}());
    return engine;
}

/// Uniform draw on (0, 1]  (never exactly 0)
static double rand01() {
    static thread_local std::uniform_real_distribution<double> dist(1e-13, 1.0);
    return dist(rng());
}

/// Standard normal draw
static double randNorm(double mean = 0.0, double sigma = 1.0) {
    static thread_local std::normal_distribution<double> dist(0.0, 1.0);
    return mean + sigma * dist(rng());
}

/// Poisson draw
static int randPoisson(double lambda) {
    if (lambda <= 0.0) return 0;
    std::poisson_distribution<int> dist(lambda);
    return dist(rng());
}

// ============================================================
// MAGNITUDE DISTRIBUTION
// ============================================================

/// Draw magnitude from truncated Gutenberg-Richter distribution
static double randGR(double Mc, double b, double Mmax) {
    double m;
    do {
        m = Mc - std::log10(rand01()) / b;
    } while (m > Mmax);
    // Round to nearest 0.1
    return std::round(m * 10.0) / 10.0;
}

// ============================================================
// DEPTH MODEL  (Weibull distribution)
// ============================================================

static double weibullCDF(double x, double A = 14.7, double B = 1.81) {
    return 1.0 - std::exp(-std::pow(x / A, B));
}

/// Sample depth (km) based on rupture half-width and Weibull model
static double sampleDepth(double mag) {
    double RW = std::ceil(std::pow(10.0, -1.01 + 0.32 * mag) / 2.0);
    double lo  = weibullCDF(RW);
    double u   = lo + rand01() * (1.0 - lo); // uniform above lower bound
    // Invert numerically (integer grid)
    for (int k = static_cast<int>(RW) + 1; k < 100; ++k) {
        if (u < weibullCDF(k)) return static_cast<double>(k - 1);
    }
    return 50.0; // fallback
}

// ============================================================
// SPHERICAL GEOMETRY
// ============================================================

/// Great-circle distance (km) between two geographic points
static double sphereDist(double lon1, double lat1, double lon2, double lat2) {
    double dLat = (lat2 - lat1) * DEG2RAD * 0.5;
    double dLon = (lon2 - lon1) * DEG2RAD * 0.5;
    double a = std::sin(dLat) * std::sin(dLat)
             + std::cos(lat1 * DEG2RAD) * std::cos(lat2 * DEG2RAD)
             * std::sin(dLon) * std::sin(dLon);
    a = std::max(0.0, std::min(1.0, a));
    return EARTH_R * 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a));
}

/// Find index of nearest grid node to (lon, lat)
static int nearestNode(const std::vector<double>& glon,
                       const std::vector<double>& glat,
                       double lon, double lat)
{
    int best = 0;
    double bestD = 1e18;
    for (int j = 0; j < static_cast<int>(glat.size()); ++j) {
        double d = sphereDist(lon, lat, glon[j], glat[j]);
        if (d < bestD) { bestD = d; best = j; }
    }
    return best;
}

/// Move a point by (dx, dy) km in local flat-Earth approximation
static void shiftPoint(double lon0, double lat0, double dx, double dy,
                       double& lonOut, double& latOut)
{
    lonOut = lon0 + dx / (111.0 * std::cos(lat0 * DEG2RAD));
    latOut = lat0 + dy / 111.0;
}

// ============================================================
// TABLE LOADERS
// ============================================================

static SpaceMagTable loadSpaceMagTable(const std::string& fname, int nMags) {
    SpaceMagTable sp;
    sp.mags.resize(nMags);
    for (int k = 0; k < nMags; ++k)
        sp.mags[k] = 4.0 + 0.1 * k;

    std::ifstream f(fname);
    if (!f) throw std::runtime_error("Cannot open: " + fname);

    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        double lon, lat, b;
        if (!(iss >> lon >> lat >> b)) continue;
        sp.lon.push_back(lon);
        sp.lat.push_back(lat);
        sp.b.push_back(b);
        std::vector<double> row(nMags);
        for (int k = 0; k < nMags; ++k) iss >> row[k];
        sp.cdf.push_back(row);
    }
    sp.N = static_cast<int>(sp.lon.size());
    return sp;
}

static SpaceScalarTable loadScalarTable(const std::string& fname) {
    SpaceScalarTable sp;
    std::ifstream f(fname);
    if (!f) throw std::runtime_error("Cannot open: " + fname);
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        double lon, lat, val;
        if (!(iss >> lon >> lat >> val)) continue;
        sp.lon.push_back(lon); sp.lat.push_back(lat); sp.val.push_back(val);
    }
    sp.N = static_cast<int>(sp.lon.size());
    return sp;
}

static FaultAzTable loadFaultAzTable(const std::string& fname) {
    FaultAzTable faz;
    // Fixed azimuth bins: 0, 20, 40 … 160
    for (int j = 0; j <= 8; ++j) faz.azimuths.push_back(20.0 * j);

    std::ifstream f(fname);
    if (!f) throw std::runtime_error("Cannot open: " + fname);
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        double lon, lat; int iso;
        if (!(iss >> lon >> lat >> iso)) continue;
        faz.lon.push_back(lon); faz.lat.push_back(lat);
        faz.isotropic.push_back(iso == 1);
        std::vector<double> row(9);
        for (int k = 0; k < 9; ++k) iss >> row[k];
        faz.cdf.push_back(row);
    }
    faz.N = static_cast<int>(faz.lon.size());
    return faz;
}

// ============================================================
// SPATIAL SAMPLING HELPERS
// ============================================================

/// Draw lon/lat from SpaceMagTable for a given magnitude
static void sampleLocation(const SpaceMagTable& sp, double mag,
                            double& lon, double& lat)
{
    // Find nearest magnitude bin
    int k = static_cast<int>((mag - sp.mags.front()) / 0.1 + 0.5);
    k = std::max(0, std::min(k, static_cast<int>(sp.mags.size()) - 1));

    double u = rand01();
    int j = sp.N - 1;
    for (int i = 1; i < sp.N; ++i) {
        if (sp.cdf[i - 1][k] <= u && u < sp.cdf[i][k]) { j = i; break; }
    }
    lon = sp.lon[j];
    lat = sp.lat[j];
}

/// Sample aftershock azimuth from FaultAzTable (returns -1 for isotropic)
static double sampleFaultAz(const FaultAzTable& faz, double lon, double lat) {
    int k = nearestNode(faz.lon, faz.lat, lon, lat);
    if (faz.isotropic[k]) return -1.0;

    double u = rand01();
    const auto& row = faz.cdf[k];
    for (int j = 1; j < 9; ++j) {
        if (row[j - 1] <= u && u < row[j]) return faz.azimuths[j];
    }
    return faz.azimuths.back();
}

/// Place aftershock epicentre around mainshock using elliptical scatter
static void makeAftershockEpicenter(double mlon, double mlat, double az,
                                     double RL, double RW,
                                     double& outLon, double& outLat)
{
    double xx = RW * randNorm();
    double yy = RL * randNorm();

    if (az < 0.0) {
        // Isotropic: random azimuth
        std::uniform_real_distribution<double> uaz(0.0, 180.0);
        az = uaz(rng());
    }

    double a = az * DEG2RAD;
    double rx =  xx * std::cos(a) + yy * std::sin(a);
    double ry = -xx * std::sin(a) + yy * std::cos(a);

    shiftPoint(mlon, mlat, rx, ry, outLon, outLat);
}

// ============================================================
// OMORI-UTSU PRODUCTIVITY
// ============================================================

/// Compute K coefficient for Omori-Utsu law
static double calcK(double c, double p, double tstart, double tend, int N) {
    double p1 = 1.0 - p;
    double acp;
    if (std::abs(p1) < 1e-6)
        acp = std::log((tend + c) / (tstart + c));
    else
        acp = (std::pow(tend + c, p1) - std::pow(tstart + c, p1)) / p1;
    return N / acp;
}

// ============================================================
// MODEL PARAMETERS  (read from file)
// ============================================================

struct ModelParams {
    double BLam;        // background Poisson rate (events/day)
    double bB;          // b-value for background
    double Mmax;        // maximum magnitude
    double Mc;          // completeness magnitude
    int    nMags = 46;  // number of magnitude bins in spatial tables
    double tstart;      // aftershock window start (days)
    double tend;        // aftershock window end   (days)
    bool   expModel;    // true → exponential productivity model
    double b;           // b-value for aftershocks
    double c;           // Omori c parameter (days)
    double p;           // Omori p exponent
    double dM;          // productivity magnitude offset
    double dAftMmax;    // max aftershock mag = mainshock mag + dAftMmax
    unsigned int tmax;  // catalog length (days)

    std::string magLt6File, magGeq6File;
    std::string faultAzFile, faultAzAsFile;
    std::string prodFile;
};

static ModelParams readParams(const std::string& fname) {
    ModelParams p;
    std::ifstream f(fname);
    if (!f) throw std::runtime_error("Cannot open parameter file: " + fname);

    int itmp;
    f >> p.BLam >> p.bB >> p.Mmax >> p.Mc;
    f >> p.magLt6File >> p.magGeq6File;
    f >> p.faultAzFile >> p.faultAzAsFile;
    f >> p.prodFile;
    f >> p.tstart >> p.tend;
    f >> itmp; p.expModel = (itmp != 0);
    f >> p.b >> p.c >> p.p >> p.dM >> p.dAftMmax >> p.tmax;

    if (!f) throw std::runtime_error("Parameter file is incomplete: " + fname);
    return p;
}

// ============================================================
// CATALOG GENERATOR
// ============================================================

class CatalogGenerator {
public:
    explicit CatalogGenerator(const std::string& paramFile) {
        params_ = readParams(paramFile);
        loadTables();
    }

    /// Run the simulation and return the full event catalog
    std::vector<Event> run() {
        generateBackground();
        generateAftershocks();
        sortByTime();
        return catalog_;
    }

private:
    ModelParams       params_;
    SpaceMagTable     magLt6_, magGeq6_;
    FaultAzTable      faultAz_, faultAzAs_;
    SpaceScalarTable  prod_;

    std::vector<Event> catalog_;

    // ----------------------------------------------------------
    void loadTables() {
        std::cout << "Loading spatial tables...\n";
        magLt6_   = loadSpaceMagTable(params_.magLt6File,   params_.nMags);
        magGeq6_  = loadSpaceMagTable(params_.magGeq6File,  params_.nMags);
        faultAz_  = loadFaultAzTable(params_.faultAzFile);
        faultAzAs_= loadFaultAzTable(params_.faultAzAsFile);
        prod_     = loadScalarTable(params_.prodFile);
        std::cout << "  mag<6  nodes: " << magLt6_.N  << "\n"
                  << "  mag>=6 nodes: " << magGeq6_.N << "\n"
                  << "  prod   nodes: " << prod_.N    << "\n";
    }

    // ----------------------------------------------------------
    void generateBackground() {
        std::cout << "Generating background seismicity...\n";
        catalog_.reserve(200000);

        double t = 0.0;
        while (true) {
            t -= std::log(rand01()) / params_.BLam;
            if (t > params_.tmax) break;

            Event ev;
            ev.t      = t;
            ev.mag    = randGR(params_.Mc, params_.bB, params_.Mmax);
            ev.gen    = 0;
            ev.parent = -1;
            ev.depth  = sampleDepth(ev.mag);

            const SpaceMagTable& sp = (ev.mag < 5.5) ? magLt6_ : magGeq6_;
            sampleLocation(sp, ev.mag, ev.lon, ev.lat);

            // Small spatial jitter (±0.05°)
            ev.lon += (rand01() - 0.5) * 0.1;
            ev.lat += (rand01() - 0.5) * 0.1;

            catalog_.push_back(ev);
        }
        std::cout << "  Background events: " << catalog_.size() << "\n";
    }

    // ----------------------------------------------------------
    void generateAftershocks() {
        std::cout << "Generating aftershocks...\n";
        int gen = 0;
        std::size_t genStart = 0;

        while (true) {
            std::size_t genEnd = catalog_.size();
            if (genStart == genEnd) break;

            std::vector<Event> newEvents;
            newEvents.reserve(genEnd - genStart);

            for (std::size_t k = genStart; k < genEnd; ++k) {
                const Event& parent = catalog_[k];
                triggerAftershocks(parent, static_cast<int>(k), gen + 1, newEvents);
            }

            if (newEvents.empty()) break;

            // Filter events outside time window
            for (auto& ev : newEvents) {
                if (ev.t <= params_.tmax)
                    catalog_.push_back(ev);
            }

            genStart = genEnd;
            ++gen;

            double rate = static_cast<double>(catalog_.size()) / params_.tmax;
            std::cout << "  Generation " << gen
                      << "  total events: " << catalog_.size()
                      << "  rate: " << std::fixed << std::setprecision(2)
                      << rate << " /day\n";
        }
    }

    // ----------------------------------------------------------
    void triggerAftershocks(const Event& parent, int parentIdx,
                             int gen, std::vector<Event>& out)
    {
        // Local productivity from spatial table
        int node = nearestNode(prod_.lon, prod_.lat, parent.lon, parent.lat);
        double lam = prod_.val[node];
        if (lam < 1e-3) return;

        // Expected number of aftershocks
        double lamEff = lam * std::pow(10.0, params_.b * (parent.mag - params_.dM - params_.Mc));
        int nn = randPoisson(lamEff);
        if (nn < 1) return;

        // Rupture dimensions for spatial scatter
        double RA = std::pow(10.0, -3.49 + 0.91 * parent.mag);
        double az = sampleFaultAz(faultAzAs_, parent.lon, parent.lat);
        double RL, RW;
        if (az < 0.0) {
            RW = std::sqrt(RA / PI);
            RL = RW;
        } else {
            RL = 0.5 * std::pow(10.0, -2.44 + 0.59 * parent.mag);
            RW = RA / (RL * PI);
        }
        if (RW > RL) std::swap(RL, RW);

        double aftMmax = std::min(parent.mag + params_.dAftMmax, params_.Mmax);
        double tMaxMag = 0.5 * std::pow(10.0, parent.mag / 2.0);
        double molK    = calcK(params_.c, params_.p, params_.tstart, params_.tend, nn);

        double rt = 0.0;
        double L  = molK * std::pow(params_.c, -params_.p);
        int    na = 0;

        while (na < nn) {
            rt -= std::log(rand01()) / L;
            if (rt >= tMaxMag) break;
            L = molK * std::pow(params_.c + rt, -params_.p);

            Event ev;
            ev.t      = rt + parent.t;
            ev.mag    = randGR(params_.Mc, params_.b, aftMmax);
            ev.depth  = sampleDepth(ev.mag);
            ev.gen    = gen;
            ev.parent = parentIdx;
            makeAftershockEpicenter(parent.lon, parent.lat, az, RL, RW,
                                    ev.lon, ev.lat);
            out.push_back(ev);
            ++na;
        }
    }

    // ----------------------------------------------------------
    void sortByTime() {
        std::sort(catalog_.begin(), catalog_.end(),
                  [](const Event& a, const Event& b) { return a.t < b.t; });
    }
};

// ============================================================
// OUTPUT
// ============================================================

static void saveCatalog(const std::vector<Event>& catalog,
                        const std::string& fname,
                        double year0 = 2050.0)
{
    std::ofstream f(fname);
    if (!f) throw std::runtime_error("Cannot open output file: " + fname);

    f << std::fixed;
    f << "INDEX\tYEAR\tLON\tLAT\tDEPTH\tMAG\tGEN\tPARENT\n";
    for (std::size_t k = 0; k < catalog.size(); ++k) {
        const auto& ev = catalog[k];
        double year = ev.t / 365.0 + year0;
        f << k << "\t"
          << std::setprecision(6) << year  << "\t"
          << std::setprecision(4) << ev.lon << "\t"
          << ev.lat   << "\t"
          << std::setprecision(1) << ev.depth << "\t"
          << std::setprecision(1) << ev.mag   << "\t"
          << ev.gen    << "\t"
          << ev.parent << "\n";
    }
    std::cout << "Saved " << catalog.size() << " events to " << fname << "\n";
}

// ============================================================
// MAIN
// ============================================================

int main(int argc, char** argv) {
    std::string paramFile = "syncatpar.txt";
    std::string outFile   = "outcat.txt";

    if (argc >= 2) paramFile = argv[1];
    if (argc >= 3) outFile   = argv[2];

    std::cout << "========================================\n"
              << "  ETAS Synthetic Catalog Generator\n"
              << "========================================\n"
              << "  Parameter file : " << paramFile << "\n"
              << "  Output file    : " << outFile   << "\n"
              << "========================================\n";

    auto t0 = std::chrono::high_resolution_clock::now();

    try {
        CatalogGenerator gen(paramFile);
        auto catalog = gen.run();
        saveCatalog(catalog, outFile);
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }

    auto t1  = std::chrono::high_resolution_clock::now();
    auto sec = std::chrono::duration_cast<std::chrono::seconds>(t1 - t0).count();
    std::cout << "Done in " << sec << " s\n";
    return 0;
}
