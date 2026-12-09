#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

int main(int argc, char** argv) {
    const int N = 3, M = 1 << N, NCELL = 16;
    const int NTRAJ = (argc > 1) ? std::stoi(argv[1]) : 1500;
    const double h = 0.0625, s = 0.7, TMAX = 12.0, x0 = 0.1325;
    const std::array<double,4> D = {0.7, 1.2, 0.5, 1.0};
    const std::array<double,3> alpha = {1.3, 0.6, 0.9};
    const std::array<double,3> beta = {0.8, 1.1, 0.4};
    const std::uint64_t seed = 20261207ULL;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    std::array<int,NCELL> layer{};
    for (int i=0;i<NCELL;i++) layer[i] = i/4;
    const double xleft = (1.5)*h; // cell 1 center = 0.09375
    const double xright = (2.5)*h; // cell 2 center = 0.15625
    const int cellL = 1, cellR = 2;
    const double wL = (xright-x0)/h, wR = 1.0-wL;

    std::ofstream out("n3_gate_mc_raw.csv");
    out << "initial_gate,cell,current_gate,mean_discounted_occupation,se_discounted_occupation\n";
    out << std::setprecision(17);

    for (int g0=0;g0<M;g0++) {
        std::vector<double> sum(NCELL*M,0.0), sumsq(NCELL*M,0.0);
        for (int tr=0;tr<NTRAJ;tr++) {
            int cell = (U(rng)<wL) ? cellL : cellR;
            int gate = g0;
            double t=0.0;
            std::vector<double> occ(NCELL*M,0.0);
            while (t<TMAX) {
                std::array<double,10> rates{};
                std::array<int,10> next_cell{}, next_gate{};
                int ne=0;
                for (int r=0;r<N;r++) {
                    int bit = (gate >> (N-1-r)) & 1;
                    rates[ne] = bit ? alpha[r] : beta[r];
                    next_cell[ne] = cell;
                    next_gate[ne] = gate ^ (1 << (N-1-r));
                    ne++;
                }
                if (cell>0) {
                    int jl=layer[cell-1], jr=layer[cell];
                    double rate=0.0;
                    if (jl==jr) rate=D[jl]/(h*h);
                    else {
                        int r=jl;
                        int bit=(gate>>(N-1-r))&1;
                        if (bit) rate=1.0/(h*(h/(2.0*D[jl])+h/(2.0*D[jr])));
                    }
                    if (rate>0) { rates[ne]=rate; next_cell[ne]=cell-1; next_gate[ne]=gate; ne++; }
                }
                if (cell<NCELL-1) {
                    int jl=layer[cell], jr=layer[cell+1];
                    double rate=0.0;
                    if (jl==jr) rate=D[jl]/(h*h);
                    else {
                        int r=jl;
                        int bit=(gate>>(N-1-r))&1;
                        if (bit) rate=1.0/(h*(h/(2.0*D[jl])+h/(2.0*D[jr])));
                    }
                    if (rate>0) { rates[ne]=rate; next_cell[ne]=cell+1; next_gate[ne]=gate; ne++; }
                }
                double total=0.0;
                for (int k=0;k<ne;k++) total+=rates[k];
                if (!(total>0.0)) break;
                double dt=-std::log(std::max(U(rng),1e-300))/total;
                if (t+dt>TMAX) dt=TMAX-t;
                const int idx=cell*M+gate;
                occ[idx] += (std::exp(-s*t)-std::exp(-s*(t+dt)))/s;
                t+=dt;
                if (t>=TMAX) break;
                double pick=U(rng)*total, acc=0.0;
                int chosen=ne-1;
                for (int k=0;k<ne;k++) { acc+=rates[k]; if (pick<=acc) { chosen=k; break; } }
                cell=next_cell[chosen]; gate=next_gate[chosen];
            }
            for (int k=0;k<NCELL*M;k++) { sum[k]+=occ[k]; sumsq[k]+=occ[k]*occ[k]; }
        }
        for (int cell=0;cell<NCELL;cell++) {
            for (int gate=0;gate<M;gate++) {
                int k=cell*M+gate;
                double mean=sum[k]/NTRAJ;
                double var=(sumsq[k]/NTRAJ-mean*mean);
                if (var<0) var=0;
                double se=std::sqrt(var/NTRAJ);
                out << g0 << ',' << cell << ',' << gate << ',' << mean << ',' << se << '\n';
            }
        }
    }
    out.close();
    std::cerr << "NTRAJ=" << NTRAJ << " seed=" << seed << " h=" << h << " TMAX=" << TMAX << "\n";
    return 0;
}
