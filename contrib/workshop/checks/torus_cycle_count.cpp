// Exact prefix-score certificate for TORUS_OBSERVATION.md.
// Build with c++ -O3 -std=c++17 checks/torus_cycle_count.cpp -o count
#include <algorithm>
#include <cstdlib>
#include <utility>
#include <cstdint>
#include <iostream>
#include <vector>

using Count = std::int64_t;
using List = std::vector<int>;

// An ordering of the second half is traversed backwards. Its partial
// sums are negatives of the full prefixes, excluding the midpoint.
template<class Visit>
void halves(List& values, bool reverse, int target, Visit visit) {
    do {
        int s = 0, a = 0, b = 0;
        const int length = int(values.size()) - int(reverse);
        for (int i = 0; i < length; ++i) {
            s += values[i];
            a += s;
            b += s*s;
        }
        if (b <= target) visit(a, b);
    } while (std::next_permutation(values.begin(), values.end()));
}

// Count all ramp permutations at the supplied score.
Count count(int d, int score) {
    std::vector<std::pair<int,int>> moments;
    int target = 0;
    for (int a = -d*64; a <= d*64; ++a) {
        if (a*a > (d-1)*score) continue;
        if ((score+a*a) % d) continue;
        int b = (score+a*a)/d;
        if ((b-d/2) % 4) continue;  // exactly d/2 odd prefixes
        moments.emplace_back(a,b);
        target = std::max(target,b);
    }
    if (moments.empty()) return 0;

    // For d <= 16 every prefix has magnitude at most 64.
    const int stride = target+1;
    std::vector<int> freq(1025*stride);
    List touched;
    const auto key = [=](int a, int b) { return (512+a)*stride+b; };
    List mask(d, 0);
    std::fill(mask.begin()+d/2, mask.end(), 1);
    Count total = 0;
    do {
        if (mask[0]) break; // rotate by d/2 to recover the other half
        List left, right;
        for (int i = 0; i < d; ++i)
            (mask[i] ? right : left).push_back(2*i-d+1);
        halves(left, false, target, [&](int a, int b) {
            const int idx = key(a, b);
            if (freq[idx]++ == 0) touched.push_back(idx);
        });
        halves(right, true, target, [&](int a, int b) {
            for (auto [sum, squares] : moments)
                if (squares >= b && std::abs(sum+a) <= 512)
                    total += freq[key(sum+a, squares-b)];
        });
        for (int idx : touched) freq[idx] = 0;
        touched.clear();
    } while (std::next_permutation(mask.begin(), mask.end()));
    return 2*total;
}

Count direct(int d, int target) {
    List c;
    for (int i = 0; i < d; ++i) c.push_back(2*i-d+1);
    Count total = 0;
    do {
        int score = 0;
        for (int i = 0; i < d; ++i) {
            int sum = 0;
            for (int j = i; j < d-1; ++j) {
                sum += c[j];
                score += sum*sum;
            }
        }
        if (score == target) ++total;
    } while (std::next_permutation(c.begin()+1, c.end()));
    return d*total;
}

int main() {
    for (int d : {4, 6, 8, 10, 12, 16}) {
        int target = d == 10 ? 2161 : d*d*d*d/4;
        const Count raw = count(d, target);
        if (d <= 10 && raw != direct(d, target)) return 1;
        if (d == 16 && raw/2 != 5584272800LL) return 1;
        if (raw % (2*d)) return 1;
        std::cout << d << ' ' << target << ' ' << raw/2 << std::endl;
    }
}
