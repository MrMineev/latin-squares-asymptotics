// Counting Hamiltonian decompositions of K_n (n odd).
//   ./hamdec exact n            exact count (feasible for n <= 11)
//   ./hamdec mc n samples seed  unbiased sequential Monte Carlo estimate
// Both use H(K_n) = ((n-1)!/2) / m * N(C),  m = (n-1)/2, where N(C) is the number of
// (unordered) Hamiltonian decompositions of K_n minus a fixed Hamiltonian cycle C.
// Limits: n <= 31 (32-bit adjacency masks); the Monte Carlo DP uses 2^(n-1)*(n-1) floats
// (single precision, relative error ~1e-6, far below the sampling error).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef unsigned int u32;
typedef unsigned long long u64;
static int n;

struct Graph { u32 adj[32]; };

static inline void delEdge(Graph& g, int a, int b) { g.adj[a] &= ~(1u << b); g.adj[b] &= ~(1u << a); }
static inline void addEdge(Graph& g, int a, int b) { g.adj[a] |= (1u << b); g.adj[b] |= (1u << a); }

static bool isHamCycle(const Graph& g) { // g is 2-regular
    int prev = -1, cur = 0, len = 0;
    do {
        u32 nb = g.adj[cur];
        int a = __builtin_ctz(nb), b = __builtin_ctz(nb & (nb - 1));
        int nxt = (a == prev) ? b : a;
        prev = cur; cur = nxt; ++len;
    } while (cur != 0);
    return len == n;
}

// Enumerate all Hamiltonian cycles of g through the edge {0, lowest neighbour of 0}.
template <class F> static void hcThroughEdge(const Graph& g, F&& f) {
    int path[32];
    int a = __builtin_ctz(g.adj[0]);
    path[0] = 0; path[1] = a;
    u32 full = (n == 32) ? ~0u : ((1u << n) - 1);
    function<void(int, u32)> rec = [&](int len, u32 vis) {
        int v = path[len - 1];
        if (len == n) { if (g.adj[v] & 1u) f(path); return; }
        u32 cand = g.adj[v] & ~vis;
        // prune: every unvisited vertex needs >= 2 neighbours among unvisited + {v, 0}
        u32 unv = full & ~vis;
        while (cand) {
            int u = __builtin_ctz(cand); cand &= cand - 1;
            u32 nv = vis | (1u << u);
            u32 rest = unv & ~(1u << u);
            bool ok = true;
            u32 avail = rest | (1u << u) | 1u;
            for (u32 r = rest; r; r &= r - 1) {
                int w = __builtin_ctz(r);
                if (__builtin_popcount(g.adj[w] & avail) < 2) { ok = false; break; }
            }
            if (!ok) continue;
            path[len] = u;
            rec(len + 1, nv);
        }
    };
    rec(2, 1u | (1u << a));
}

// number of unordered decompositions of a 4-regular graph into 2 Hamiltonian cycles
static u64 dec2(const Graph& g) {
    u64 cnt = 0;
    hcThroughEdge(g, [&](const int* p) {
        Graph h = g;
        for (int i = 0; i < n; i++) delEdge(h, p[i], p[(i + 1) % n]);
        if (isHamCycle(h)) ++cnt;
    });
    return cnt;
}

// number of unordered Hamiltonian decompositions of a d-regular graph
static u64 decExact(const Graph& g, int d) {
    if (d == 0) return 1;
    if (d == 2) return isHamCycle(g) ? 1 : 0;
    if (d == 4) return dec2(g);
    u64 cnt = 0;
    hcThroughEdge(g, [&](const int* p) {
        Graph h = g;
        for (int i = 0; i < n; i++) delEdge(h, p[i], p[(i + 1) % n]);
        cnt += decExact(h, d - 2);
    });
    return cnt;
}

static Graph complementOfCycle() {
    Graph g;
    for (int i = 0; i < n; i++) g.adj[i] = ((1u << n) - 1) & ~(1u << i);
    for (int i = 0; i < n; i++) delEdge(g, i, (i + 1) % n);
    return g;
}

// ---- DP over subsets: count / uniformly sample Hamiltonian cycles ----
struct HcDP {
    int k; vector<float> f; // k = n-1 non-root vertices, root = n-1
    HcDP() : k(n - 1), f((size_t)(1u << (n - 1)) * (n - 1)) {}
    double run(const Graph& g) { // returns number of undirected Hamiltonian cycles
        int root = n - 1; u32 fullm = (1u << k) - 1;
        u32 adjm[32];
        for (int v = 0; v < k; v++) adjm[v] = g.adj[v] & fullm;
        for (u32 mask = 1; mask <= fullm; mask++) {
            float* row = &f[(size_t)mask * k];
            if ((mask & (mask - 1)) == 0) {
                int v = __builtin_ctz(mask);
                for (int j = 0; j < k; j++) row[j] = 0;
                row[v] = (g.adj[root] >> v) & 1u;
                continue;
            }
            for (int u = 0; u < k; u++) {
                if (!((mask >> u) & 1u)) { row[u] = 0; continue; }
                const float* prow = &f[(size_t)(mask ^ (1u << u)) * k];
                float s = 0;
                for (u32 c = adjm[u] & mask; c; c &= c - 1) s += prow[__builtin_ctz(c)];
                row[u] = s;
            }
        }
        double tot = 0; const float* row = &f[(size_t)fullm * k];
        for (int v = 0; v < k; v++) if ((g.adj[root] >> v) & 1u) tot += row[v];
        return tot / 2;
    }
    template <class R> void sample(const Graph& g, R& rng, int* cyc) {
        int root = n - 1; u32 mask = (1u << k) - 1;
        cyc[0] = root; int prev = root;
        for (int pos = 1; pos < n; pos++) {
            const float* row = &f[(size_t)mask * k];
            double tot = 0; u32 cand = g.adj[prev] & mask;
            for (u32 c = cand; c; c &= c - 1) tot += row[__builtin_ctz(c)];
            double x = uniform_real_distribution<double>(0, tot)(rng);
            int pick = -1;
            for (u32 c = cand; c; c &= c - 1) {
                int v = __builtin_ctz(c);
                if (row[v] <= 0) continue;
                pick = v; x -= row[v];
                if (x < 0) break;
            }
            cyc[pos] = pick; mask ^= (1u << pick); prev = pick;
        }
    }
};

static long double lgammaL(double x) { return lgammal(x); }

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: hamdec exact n | hamdec mc n samples [seed] [threads]\n"); return 1; }
    string mode = argv[1]; n = atoi(argv[2]);
    if (n < 3 || n > 31 || n % 2 == 0) { fprintf(stderr, "n must be odd, 3 <= n <= 31\n"); return 1; }
    int m = (n - 1) / 2;
    long double lnPref = lgammaL(n) - logl(2.0L) - logl((long double)m); // ln[((n-1)!/2)/m]
    if (mode == "exact") {
        Graph g0 = complementOfCycle();
        u64 N;
        if (n <= 7) N = decExact(g0, n - 3);
        else {
            vector<Graph> subs;
            hcThroughEdge(g0, [&](const int* p) {
                Graph h = g0;
                for (int i = 0; i < n; i++) delEdge(h, p[i], p[(i + 1) % n]);
                subs.push_back(h);
            });
            N = 0;
            #pragma omp parallel for schedule(dynamic, 16) reduction(+ : N)
            for (size_t i = 0; i < subs.size(); i++) N += decExact(subs[i], n - 5);
        }
        unsigned __int128 H = N; // H = (n-2)! * N
        for (int i = 2; i <= n - 2; i++) H *= i;
        string s; if (H == 0) s = "0";
        while (H) { s += char('0' + (int)(H % 10)); H /= 10; }
        reverse(s.begin(), s.end());
        printf("n=%d N(C)=%llu H=%s\n", n, N, s.c_str());
        return 0;
    }
    if (mode != "mc" || argc < 4 || n < 5 || atoi(argv[3]) < 2) {
        fprintf(stderr, "mc needs n >= 5 and samples >= 2\n"); return 1;
    }
    int samples = atoi(argv[3]); u64 seed = argc > 4 ? atoll(argv[4]) : 1;
    int threads = argc > 5 ? atoi(argv[5]) : omp_get_max_threads();
    vector<double> lw(samples, -1e300); // log of weight (estimate of ordered count of G0)
    vector<vector<double>> lc(samples); // per-step log counts
    #pragma omp parallel num_threads(threads)
    {
        HcDP dp; int cyc[32];
        #pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < samples; s++) {
            mt19937_64 rng(seed * 1000003ULL + s);
            Graph g = complementOfCycle();
            double l = 0; bool dead = false;
            for (int d = n - 3; d > 4; d -= 2) {
                double c = dp.run(g);
                if (c <= 0) { dead = true; break; }
                l += log(c); lc[s].push_back(log(c));
                dp.sample(g, rng, cyc);
                for (int i = 0; i < n; i++) delEdge(g, cyc[i], cyc[(i + 1) % n]);
            }
            if (dead) continue;
            u64 D = (n >= 7) ? 2 * dec2(g) : (isHamCycle(g) ? 1 : 0);
            if (n >= 7) lc[s].push_back(D ? log((double)D) : -1e300);
            if (D == 0) continue;
            lw[s] = l + log((double)D);
        }
    }
    // ordered count of G0 estimated by mean of exp(lw); unordered = / (m-1)!
    double mx = *max_element(lw.begin(), lw.end());
    long double sum = 0, sum2 = 0; int zeros = 0;
    for (double x : lw) { if (x < -1e299) { zeros++; continue; } long double w = expl(x - mx); sum += w; sum2 += w * w; }
    long double mean = sum / samples, var = (sum2 / samples - mean * mean) / (samples - 1);
    long double lnH = lnPref + mx + logl(mean) - lgammaL(m); // /(m-1)!
    long double rel = sqrtl(var) / mean;
    printf("n=%d samples=%d zeros=%d lnH=%.6Lf relSE=%.5Lf log10H=%.5Lf\n", n, samples, zeros, lnH, rel, lnH / logl(10.0L));
    // mean log count per step (diagnostic)
    size_t steps = 0; for (auto& v : lc) steps = max(steps, v.size());
    printf("steps(mean ln count, degree):");
    for (size_t j = 0; j < steps; j++) {
        double a = 0; int c = 0;
        for (auto& v : lc) if (v.size() > j && v[j] > -1e299) { a += v[j]; c++; }
        printf(" d=%d:%.4f", n - 3 - 2 * (int)j, c ? a / c : 0.0);
    }
    printf("\n");
}
