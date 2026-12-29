// A single-threaded, CPU-only coverage oracle. Input is packed by audit.py.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

using Point = std::array<double, 3>;
using Pair = std::array<int32_t, 2>;
using Clock = std::chrono::steady_clock;

template<class T>
std::vector<T> read_array(int count) {
    std::vector<T> a(count);
    if (std::fread(a.data(), sizeof(T), count, stdin) != size_t(count))
        throw std::runtime_error("incomplete input");
    return a;
}

static double distance2(const Point& a, const Point& b, const Point& box) {
    double d2 = 0;
    for (int k = 0; k < 3; ++k) {
        double x = a[k] - b[k];
        x -= box[k]*std::nearbyint(x/box[k]);
        d2 += x*x;
    }
    return d2;
}

struct List {
    std::vector<Point> center;
    std::vector<double> radius;
    std::vector<Pair> pairs;
};

double seconds(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

int main() {
    auto header = read_array<int32_t>(3);
    const int n = header[0], arms = header[1], exc = header[2];
    if (n < 1 || n > 20000 || arms < 1 || arms > 7 || exc < 0 || exc > n*n)
        throw std::runtime_error("invalid header");
    const auto box = read_array<Point>(1)[0];
    const double q = read_array<double>(1)[0];
    const auto pure = read_array<uint8_t>(n);
    // The top bit marks a topology exception. Low bits are outstanding hits,
    // one per algorithm. Each valid pair must be reported exactly once per arm.
    std::vector<uint8_t> mask(n*n);
    for (auto [i,j] : read_array<Pair>(exc)) {
        if (i >= j || i < 0 || j >= n || mask[i*n+j])
            throw std::runtime_error("invalid exclusion");
        mask[i*n+j] = 128;
    }
    auto cutoff = [&](int i, int j) { return pure[i] || pure[j] ? q : 1.; };
    std::vector<List> lists(arms);
    for (int step = 1; step <= 12; ++step) {
        auto x = read_array<Point>(n);
        auto start = Clock::now();
        int hits = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i+1; j < n; ++j) {
                if (mask[i*n+j] == 128) continue;
                // Independent orthorhombic minimum image for the exhaustive scan.
                double d2 = 0;
                for (int k = 0; k < 3; ++k) {
                    double r = x[i][k] - x[j][k];
                    r -= box[k]*std::floor(r/box[k]+0.5);
                    d2 += r*r;
                }
                double rcut = (!pure[i] && !pure[j]) ? 1. : q;
                if (d2 < rcut*rcut) {
                    mask[i*n+j] = (1 << arms)-1;
                    ++hits;
                }
            }
        }
        double oracle_s = seconds(start);
        for (int pos = 0; pos < arms; ++pos) {
            int arm = (pos + step-1) % arms;
            auto& list = lists[arm];
            double build_s = 0;
            if (step == 1 || step == 6) {
                list.center = read_array<Point>(n);
                list.radius = read_array<double>(n);
                start = Clock::now();
                list.pairs.clear();
                for (int i = 0; i < n; ++i) {
                    for (int j = i+1; j < n; ++j) {
                        if (mask[i*n+j] == 128) continue;
                        double r = cutoff(i,j) + 2e-5 + list.radius[i] + list.radius[j];
                        if (distance2(list.center[i], list.center[j], box) <= r*r)
                            list.pairs.push_back({i,j});
                    }
                }
                build_s = seconds(start);
            }
            int main_hits = 0, found = 0, extra = 0, overflow = 0;
            auto consume = [&](int i, int j) {
                auto& slot = mask[i*n+j];
                if (!(slot & (1 << arm)))
                    throw std::runtime_error("spurious or duplicate hit");
                slot ^= 1 << arm;
                ++found;
            };
            start = Clock::now();
            std::vector<uint8_t> outside(n);
            for (int i = 0; i < n; ++i) {
                double r = list.radius[i];
                outside[i] = distance2(x[i], list.center[i], box) > r*r;
                overflow += outside[i];
            }
            for (auto [i,j] : list.pairs) {
                double r = cutoff(i,j);
                if (distance2(x[i], x[j], box) >= r*r) continue;
                ++main_hits;
                if (!outside[i] && !outside[j]) consume(i,j);
            }
            double main_s = seconds(start);
            start = Clock::now();
            for (int a = 0; a < n; ++a) {
                if (!outside[a]) continue;
                for (int b = 0; b < n; ++b) {
                    if (b == a || (b < a && outside[b])) continue;
                    ++extra;
                    int i = std::min(a,b), j = std::max(a,b);
                    double r = cutoff(i,j);
                    if (mask[i*n+j] != 128 && distance2(x[i], x[j], box) < r*r)
                        consume(i,j);
                }
            }
            double extra_s = seconds(start);
            if (found != hits || main_hits > hits || extra != overflow*(2*n-overflow-1)/2)
                throw std::runtime_error("incomplete or inconsistent coverage");
            std::printf("%d,%d,%d,%zu,%d,%d,%d,%d,%.9f,%.9f,%.9f,%.9f\n",
                        step,arm,hits,list.pairs.size(),overflow,extra,hits-main_hits,hits-found,
                        oracle_s,build_s,main_s,extra_s);
        }
    }
    if (std::getchar() != EOF) throw std::runtime_error("unexpected bytes");
}
