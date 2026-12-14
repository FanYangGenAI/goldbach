#include <algorithm>
#include <array>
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
    long double trunc_max_ratio = -1e100L, trunc_min_ratio = 1e100L;
    int trunc_max_n = 0, trunc_min_n = 0;
    long long trunc_violations = 0;
    long double independent_max_ratio = -1e100L;
    long double independent_min_ratio = 1e100L;
    int independent_max_n = 0, independent_min_n = 0;
    long long independent_violations = 0;
    long long liouville_decomposition_mismatches = 0;
    long double max_optimistic_gap_ratio = -1e100L;
    long double min_optimistic_gap_ratio = 1e100L;
    int max_optimistic_gap_n = 0, min_optimistic_gap_n = 0;
    long long optimistic_successes = 0;
    long double max_sector_relaxed_gap_ratio = -1e100L;
    long double min_sector_relaxed_gap_ratio = 1e100L;
    int max_sector_relaxed_gap_n = 0, min_sector_relaxed_gap_n = 0;
    long long sector_relaxed_successes = 0;
    long long endpoint_layer_mismatches = 0;
    long long combined_identity_mismatches = 0;
    long long combined_target_successes = 0;
    long double combined_min_ratio = 1e100L;
    long double combined_max_ratio = -1e100L;
    int combined_min_n = 0, combined_max_n = 0;
    std::array<long double, 4> combined_min_parts{}, combined_max_parts{};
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
        long long twice_h1g = 0, twice_h1g_trunc = 0, h2g = 0;
        long long gold = 0;
        long long twice_h1lambda_trunc = 0, h2lambda = 0;
        long long e0 = 0, e1 = 0, b_count = 0;
        long long vplus = 0, vminus = 0;
        std::array<long long, 6> endpoint_layers{};
        constexpr int sector_bins = 64;
        std::array<long long, sector_bins> sector_c{};
        auto sector_index = [n](int r) {
            const long double b0 = 8.0L / 87.0L;
            const long double c0 = 1.0L / 3.0L;
            long double x = std::log((long double)r) / std::log((long double)n);
            int k = (int)((x - b0) * sector_bins / (c0 - b0));
            return std::max(0, std::min(sector_bins - 1, k));
        };
        int lo = 2 * n / 5 + 1, hi = 3 * n / 5;
        for (int q = lo; q <= hi; ++q) {
            int p = n - q;
            if (prime[p] && prime[q]) ++gold;
            if (spf[q] <= y) continue;
            if (prime[p]) {
                int a = 0, v = q, medium_prime = 0;
                while (v > 1) {
                    int r = spf[v];
                    if ((long double)r > y && (long double)r <= c)
                        ++a, medium_prime = r;
                    v /= r;
                }
                twice_h1g += (2 - a) * unitary[q];
                if (a <= 1) twice_h1g_trunc += (2 - a) * unitary[q];
                if (a <= 1) {
                    int lambda_q = (bigomega[q] & 1) ? -1 : 1;
                    twice_h1lambda_trunc += (2 - a) * lambda_q;
                    if (bigomega[q] == 2) {
                        if (a == 0) ++e0;
                        if (a == 1) {
                            ++e1;
                            ++sector_c[sector_index(medium_prime)];
                        }
                    }
                }
            }
            if (bigomega[q] == 3) {
                int r = spf[q], v = q / r;
                int s = spf[v];
                if ((long double)r > y && (long double)r <= c &&
                    (long double)s > c && (long double)spf[p] > z) {
                    h2g += unitary[p];
                    int lambda_p = (bigomega[p] & 1) ? -1 : 1;
                    h2lambda += lambda_p;
                    if (prime[p]) ++b_count;
                    if (!prime[p] && lambda_p > 0) {
                        ++vplus;
                        --sector_c[sector_index(r)];
                    }
                    if (!prime[p] && lambda_p < 0) {
                        ++vminus;
                        ++sector_c[sector_index(r)];
                    }
                    if (!prime[p] && bigomega[p] < 6)
                        ++endpoint_layers[bigomega[p]];
                }
            }
        }
        const long double hg = 0.5L * twice_h1g - 0.5L * h2g;
        const long double hg_trunc =
            0.5L * twice_h1g_trunc - 0.5L * h2g;
        const long long twice_hlambda_trunc =
            twice_h1lambda_trunc - h2lambda;
        const long long twice_q_minus_gold =
            2 * e0 + e1 - vplus + vminus - 2 * gold;
        if (twice_hlambda_trunc != twice_q_minus_gold)
            ++liouville_decomposition_mismatches;
        if (vplus != endpoint_layers[2] + endpoint_layers[4] ||
            vminus != endpoint_layers[3] + endpoint_layers[5])
            ++endpoint_layer_mismatches;
        long double singular = two_c2;
        int v = n;
        while (v > 1) {
            int r = spf[v];
            while (v % r == 0) v /= r;
            if (r > 2) singular *= (long double)(r - 1) / (r - 2);
        }
        long double dn = singular * n / (5.0L * std::log((long double)n) * std::log((long double)n));
        const long long combined =
            2 * e0 + e1 + b_count + 2 * endpoint_layers[3];
        const long long exchange_total = b_count + endpoint_layers[2] +
            endpoint_layers[3] + endpoint_layers[4] + endpoint_layers[5];
        if (2 * e0 + e1 - endpoint_layers[2] - endpoint_layers[4] +
                endpoint_layers[3] + endpoint_layers[5] !=
            combined + 2 * endpoint_layers[5] - exchange_total)
            ++combined_identity_mismatches;
        const long double combined_ratio = combined / dn;
        const std::array<long double, 4> combined_parts = {
            2.0L * e0 / dn, (long double)e1 / dn,
            (long double)b_count / dn,
            2.0L * endpoint_layers[3] / dn};
        if (combined_ratio < combined_min_ratio) {
            combined_min_ratio = combined_ratio;
            combined_min_n = n;
            combined_min_parts = combined_parts;
        }
        if (combined_ratio > combined_max_ratio) {
            combined_max_ratio = combined_ratio;
            combined_max_n = n;
            combined_max_parts = combined_parts;
        }
        if (combined_ratio <= 2.2088L) ++combined_target_successes;
        // Upper enclosure of K(t)=A-J+t(J-4*beta).  Hence if even
        // max_t (K_upper(t)D-Q_t) is negative, no t in [0,1/2]
        // works for this finite target within the current family.
        const long double A_hi = 6.102643957003766L;
        const long double J_lo = 9.301885940740272L;
        const long double beta_lo = 0.540879783006101L;
        const long double slope_hi = J_lo - 4.0L * beta_lo;
        const long double gap_t0 = (A_hi - J_lo) * dn - e0;
        const long double gap_t12 =
            (A_hi - J_lo + 0.5L * slope_hi) * dn
            - (e0 + 0.5L * (e1 - vplus + vminus));
        const long double optimistic_gap_ratio =
            std::max(gap_t0, gap_t12) / dn;
        if (optimistic_gap_ratio > max_optimistic_gap_ratio)
            max_optimistic_gap_ratio = optimistic_gap_ratio,
            max_optimistic_gap_n = n;
        if (optimistic_gap_ratio < min_optimistic_gap_ratio)
            min_optimistic_gap_ratio = optimistic_gap_ratio,
            min_optimistic_gap_n = n;
        if (optimistic_gap_ratio > 0) ++optimistic_successes;
        // A deliberately stronger relaxation: choose, separately for each N,
        // the 16 most favorable of 64 equal exponent bins plus 0.3478875 of
        // the next bin, set their weight to zero, and charge no main-term
        // loss.  This uses the full rigorous width budget from the sector
        // note, while allowing an unrealistically targeted fractional bin.
        auto sorted_sector_c = sector_c;
        std::sort(sorted_sector_c.begin(), sorted_sector_c.end(),
                  std::greater<long long>());
        long double removable = 0;
        for (int k = 0; k < 16 && sorted_sector_c[k] > 0; ++k)
            removable += sorted_sector_c[k];
        if (sorted_sector_c[16] > 0)
            removable += 0.347887539842173L * sorted_sector_c[16];
        const long double relaxed_q =
            e0 + 0.5L * (e1 - vplus + vminus - removable);
        const long double K_half_upper = 0.369941420621429L;
        const long double sector_relaxed_gap_ratio =
            K_half_upper - relaxed_q / dn;
        if (sector_relaxed_gap_ratio > max_sector_relaxed_gap_ratio)
            max_sector_relaxed_gap_ratio = sector_relaxed_gap_ratio,
            max_sector_relaxed_gap_n = n;
        if (sector_relaxed_gap_ratio < min_sector_relaxed_gap_ratio)
            min_sector_relaxed_gap_ratio = sector_relaxed_gap_ratio,
            min_sector_relaxed_gap_n = n;
        if (sector_relaxed_gap_ratio > 0) ++sector_relaxed_successes;
        long double ratio = hg / dn;
        long double trunc_ratio = hg_trunc / dn;
        long double independent_ratio = (hg_trunc + gold) / dn;
        if (ratio > max_ratio)
            max_ratio = ratio, max_n = n, max_hg = hg, max_dn = dn;
        if (ratio < min_ratio)
            min_ratio = ratio, min_n = n, min_hg = hg, min_dn = dn;
        if (ratio > 0.36L) ++violations;
        if (trunc_ratio > trunc_max_ratio)
            trunc_max_ratio = trunc_ratio, trunc_max_n = n;
        if (trunc_ratio < trunc_min_ratio)
            trunc_min_ratio = trunc_ratio, trunc_min_n = n;
        if (trunc_ratio > 0.36L) ++trunc_violations;
        if (independent_ratio > independent_max_ratio)
            independent_max_ratio = independent_ratio, independent_max_n = n;
        if (independent_ratio < independent_min_ratio)
            independent_min_ratio = independent_ratio, independent_min_n = n;
        if (independent_ratio > 0.36L) ++independent_violations;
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
    cout << "trunc_max_Hg_over_D " << (double)trunc_max_ratio
         << " at_N " << trunc_max_n << "\n"
         << "trunc_min_Hg_over_D " << (double)trunc_min_ratio
         << " at_N " << trunc_min_n << "\n"
         << "trunc_violations_of_0.36 " << trunc_violations
         << " of " << total << "\n";
    cout << "independent_max_over_D " << (double)independent_max_ratio
         << " at_N " << independent_max_n << "\n"
         << "independent_min_over_D " << (double)independent_min_ratio
         << " at_N " << independent_min_n << "\n"
         << "independent_violations_of_0.36 " << independent_violations
         << " of " << total << "\n"
         << "liouville_decomposition_mismatches "
         << liouville_decomposition_mismatches << "\n"
         << "optimistic_gap_ratio_range "
         << (double)min_optimistic_gap_ratio << " " << min_optimistic_gap_n
         << " " << (double)max_optimistic_gap_ratio << " "
         << max_optimistic_gap_n << "\n"
         << "optimistic_parameter_successes " << optimistic_successes
         << " of " << total << "\n"
         << "sector_relaxed_gap_ratio_range "
         << (double)min_sector_relaxed_gap_ratio << " "
         << min_sector_relaxed_gap_n << " "
         << (double)max_sector_relaxed_gap_ratio << " "
         << max_sector_relaxed_gap_n << "\n"
         << "sector_relaxed_successes " << sector_relaxed_successes
         << " of " << total << "\n"
         << "endpoint_layer_mismatches " << endpoint_layer_mismatches
         << "\n"
         << "combined_target_ratio_range " << (double)combined_min_ratio
         << " " << combined_min_n << " " << (double)combined_max_ratio
         << " " << combined_max_n << "\n"
         << "combined_min_parts_2E0_E1_B_2V3 "
         << (double)combined_min_parts[0] << " "
         << (double)combined_min_parts[1] << " "
         << (double)combined_min_parts[2] << " "
         << (double)combined_min_parts[3] << "\n"
         << "combined_max_parts_2E0_E1_B_2V3 "
         << (double)combined_max_parts[0] << " "
         << (double)combined_max_parts[1] << " "
         << (double)combined_max_parts[2] << " "
         << (double)combined_max_parts[3] << "\n"
         << "combined_target_successes " << combined_target_successes
         << " of " << total << "\n"
         << "combined_identity_mismatches "
         << combined_identity_mismatches << "\n";
}
