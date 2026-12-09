#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

int main(int argc, char** argv) {
    const int N=3, M=1<<N, NCELL=16;
    const int NTRAJ=(argc>1)?std::stoi(argv[1]):10000;
    const double h=0.0625, x0=0.1325;
    const std::array<double,4> D={0.7,1.2,0.5,1.0};
    const std::array<double,3> alpha={1.3,0.6,0.9};
    const std::array<double,3> beta={0.8,1.1,0.4};
    const std::uint64_t seed=20261208ULL;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0,1.0);
    std::array<int,NCELL> layer{};
    for(int i=0;i<NCELL;i++) layer[i]=i/4;
    const int cellL=1, cellR=2;
    const double xleft=(cellL+0.5)*h, xright=(cellR+0.5)*h;
    const double wL=(xright-x0)/h;
    std::ofstream out("n3_fpt_mc_raw.csv");
    out<<"initial_gate,trajectory,hit_time\n"<<std::setprecision(17);
    for(int g0=0;g0<M;g0++) {
        for(int tr=0;tr<NTRAJ;tr++) {
            int cell=(U(rng)<wL)?cellL:cellR;
            int gate=g0;
            double t=0.0;
            bool absorbed=false;
            while(!absorbed) {
                std::array<double,8> rates{};
                std::array<int,8> next_cell{},next_gate{};
                std::array<int,8> is_absorb{};
                int ne=0;
                for(int r=0;r<N;r++) {
                    int bit=(gate>>(N-1-r))&1;
                    rates[ne]=bit?alpha[r]:beta[r];
                    next_cell[ne]=cell;
                    next_gate[ne]=gate^(1<<(N-1-r));
                    is_absorb[ne]=0;
                    ne++;
                }
                if(cell>0) {
                    int jl=layer[cell-1], jr=layer[cell];
                    double rate=0.0;
                    if(jl==jr) rate=D[jl]/(h*h);
                    else {
                        int r=jl;
                        int bit=(gate>>(N-1-r))&1;
                        if(bit) rate=1.0/(h*(h/(2.0*D[jl])+h/(2.0*D[jr])));
                    }
                    if(rate>0.0) {
                        rates[ne]=rate; next_cell[ne]=cell-1; next_gate[ne]=gate; is_absorb[ne]=0; ne++;
                    }
                }
                if(cell<NCELL-1) {
                    int jl=layer[cell], jr=layer[cell+1];
                    double rate=0.0;
                    if(jl==jr) rate=D[jl]/(h*h);
                    else {
                        int r=jl;
                        int bit=(gate>>(N-1-r))&1;
                        if(bit) rate=1.0/(h*(h/(2.0*D[jl])+h/(2.0*D[jr])));
                    }
                    if(rate>0.0) {
                        rates[ne]=rate; next_cell[ne]=cell+1; next_gate[ne]=gate; is_absorb[ne]=0; ne++;
                    }
                } else {
                    rates[ne]=2.0*D[N]/(h*h);
                    next_cell[ne]=cell; next_gate[ne]=gate; is_absorb[ne]=1; ne++;
                }
                double total=0.0;
                for(int k=0;k<ne;k++) total+=rates[k];
                double dt=-std::log(std::max(U(rng),1e-300))/total;
                t+=dt;
                double pick=U(rng)*total,acc=0.0;
                int chosen=ne-1;
                for(int k=0;k<ne;k++) { acc+=rates[k]; if(pick<=acc){chosen=k;break;} }
                if(is_absorb[chosen]) absorbed=true;
                else {cell=next_cell[chosen];gate=next_gate[chosen];}
            }
            out<<g0<<','<<tr<<','<<t<<'\n';
        }
    }
    out.close();
    std::cerr<<"NTRAJ="<<NTRAJ<<" seed="<<seed<<" h="<<h<<"\n";
    return 0;
}
