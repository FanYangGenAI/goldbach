#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <set>
#include <vector>

using std::cout;
using std::vector;

int main(int argc, char** argv) {
    const int limit = argc > 1 ? std::stoi(argv[1]) : 100000;
    const int start = argc > 2 ? std::stoi(argv[2]) : 10;
    int step = argc > 3 ? std::stoi(argv[3]) : 2;
    const int sample_count = argc > 4 ? std::stoi(argv[4]) : 0;
    if (step & 1) ++step;
    vector<int> spf(limit + 1), omega(limit + 1), bigomega(limit + 1);
    vector<int8_t> prime(limit + 1, true), unitary(limit + 1, 1);
    prime[0] = prime[1] = false;
    for (int i = 2; i <= limit; ++i) {
        if (!spf[i]) {
            spf[i] = i;
            if ((int64_t)i * i <= limit)
                for (int64_t j = (int64_t)i * i; j <= limit; j += i)
                    if (!spf[j]) spf[j] = i;
        }
        if (spf[i] != i) prime[i] = false;
        int m = i / spf[i];
        bigomega[i] = bigomega[m] + 1;
        omega[i] = omega[m] + (m % spf[i] != 0);
        unitary[i] = (omega[i] & 1) ? -1 : 1;
    }

    // 2*C_2, the normalization used in the research notes.
    long double two_c2 = 2.0L;
    for (int p = 3; p <= limit; p += 2)
        if (prime[p]) two_c2 *= 1.0L - 1.0L / ((long double)(p - 1) * (p - 1));

    long double max_ratio = -1e100L, min_ratio = 1e100L;
    long double max_hg = 0, max_dn = 0, min_hg = 0, min_dn = 0;
    int max_n = 0, min_n = 0;
    long long violations = 0, total = 0;
    int first = start + (start & 1);
    vector<int> targets;
    if (!sample_count) {
        for (int n = first; n <= limit; n += step) targets.push_back(n);
    } else {
        std::set<int> chosen;
        uint64_t state = 0x9e3779b97f4a7c15ULL;
        const uint64_t slots = (limit - first) / 2 + 1;
        while ((int)chosen.size() < sample_count) {
            state += 0x9e3779b97f4a7c15ULL;
            uint64_t z0 = state;
            z0 = (z0 ^ (z0 >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z0 = (z0 ^ (z0 >> 27)) * 0x94d049bb133111ebULL;
            z0 ^= z0 >> 31;
            chosen.insert(first + 2 * (z0 % slots));
        }
        targets.assign(chosen.begin(), chosen.end());
    }
    for (int n : targets) {
        const long double y = std::pow((long double)n, 8.0L / 87.0L);
        const long double c = std::cbrt((long double)n);
        const long double z = std::pow((long double)n, 1.0L / 6.0L);
        long long twice_h1g = 0, h2g = 0;
        int lo = 2 * n / 5 + 1, hi = 3 * n / 5;
        for (int q = lo; q <= hi; ++q) {
            int p = n - q;
            if (spf[q] <= y) continue;
            if (prime[p]) {
                int a = 0, v = q;
                while (v > 1) {
                    int r = spf[v];
                    if ((long double)r > y && (long double)r <= c) ++a;
                    v /= r;
                }
                twice_h1g += (2 - a) * unitary[q];
            }
            if (bigomega[q] == 3) {
                int r = spf[q], v = q / r;
                int s = spf[v];
                if ((long double)r > y && (long double)r <= c &&
                    (long double)s > c && (long double)spf[p] > z)
                    h2g += unitary[p];
            }
        }
        const long double hg = 0.5L * twice_h1g - 0.5L * h2g;
        long double singular = two_c2;
        int v = n;
        while (v > 1) {
            int r = spf[v];
            while (v % r == 0) v /= r;
            if (r > 2) singular *= (long double)(r - 1) / (r - 2);
        }
        long double dn = singular * n / (5.0L * std::log((long double)n) * std::log((long double)n));
        long double ratio = hg / dn;
        if (ratio > max_ratio)
            max_ratio = ratio, max_n = n, max_hg = hg, max_dn = dn;
        if (ratio < min_ratio)
            min_ratio = ratio, min_n = n, min_hg = hg, min_dn = dn;
        if (ratio > 0.36L) ++violations;
        ++total;
    }
    cout << std::setprecision(12)
         << "limit " << limit << "\n"
         << "start_step " << first << " " << step << "\n"
         << "sample_count " << sample_count << "\n"
         << "max_Hg_over_D " << (double)max_ratio << " at_N " << max_n << "\n"
         << "max_Hg_D " << (double)max_hg << " " << (double)max_dn << "\n"
         << "min_Hg_over_D " << (double)min_ratio << " at_N " << min_n << "\n"
         << "min_Hg_D " << (double)min_hg << " " << (double)min_dn << "\n"
         << "violations_of_0.36 " << violations << " of " << total << "\n";
}
