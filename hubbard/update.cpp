// Heat bath at a cut just to the left of D_l K. One transformed spin suffices.
// The Python reference consumes the same uniforms in the same site order.
#include <cmath>
#include <vector>

extern "C" int heatbath(int n, double *g, double *s, const double *random,
                        double field) {
    const double up = std::exp(2 * field);
    std::vector<double> line(n);
    int accepted = 0;
    for (int i = 0; i < n; ++i) {
        double prefactor = (s[i] > 0) ? up : (1 / up);
        double gamma = 1 / prefactor - 1;
        double r = 1 + gamma * (1 - g[i*n+i]);
        double ratio = prefactor * r * r;
        if (random[i] >= ratio / (1 + ratio)) continue;
        ++accepted;
        s[i] = -s[i];
        for (int j = 0; j < n; ++j)
            line[j] = ((i == j) - g[i*n+j]) * (gamma / r);
        for (int k = 0; k < n; ++k) {
            double factor = g[k*n+i];
            for (int j = 0; j < n; ++j) g[k*n+j] -= factor * line[j];
        }
    }
    return accepted;
}
