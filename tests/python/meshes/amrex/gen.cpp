// The program that wrote the plotfiles beside it, with AMReX 26.12:
//
//     c++ -std=c++20 -DAMREX_SPACEDIM=2 gen.cpp -o gen2 -lamrex_2d
//     ./gen2 t.name=plt2d t.nodal=1 vismf.headerversion=1
//
// README.md lists the arguments of each.

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_MultiFab.H>
#include <AMReX_VisMF.H>
#include <fstream>
using namespace amrex;
int main(int argc, char** argv) {
    amrex::Initialize(argc, argv);
    {
        ParmParse pp("t");
        std::string name = "plt00000";
        pp.query("name", name);
        int ng = 0;
        pp.query("ghost", ng);
        int lo0 = 0;
        pp.query("lo", lo0);
        int nlev = 3;
        pp.query("levels", nlev);
        int nodal = 0;
        pp.query("nodal", nodal);
        std::string vname = "x velocity";
        pp.query("var", vname);
        int maxg = 4;
        pp.query("grid", maxg);
        RealBox rb;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            rb.setLo(d, -1.0 + 0.25 * d);
            rb.setHi(d, 1.0 + 0.25 * d);
        }
        Array<int, AMREX_SPACEDIM> per{};
        Vector<Geometry> geom(nlev);
        Vector<BoxArray> ba(nlev);
        Vector<MultiFab> mf(nlev);
        Vector<const MultiFab*> pm;
        Vector<IntVect> rr;
        Box dom(IntVect(lo0), IntVect(lo0 + 7));
        for (int l = 0; l < nlev; ++l) {
            geom[l].define(dom, rb, 0, per);
            if (l == 0) {
                ba[l].define(dom);
                ba[l].maxSize(maxg);
            }
            if (l > 0) {
                BoxList bl;
                IntVect a = dom.smallEnd();
                int n = dom.length(0);
                Box b1(a + IntVect(n / 4), a + IntVect(n / 2 - 1));
                Box b2 = b1;
                b2.shift(0, n / 4);
                bl.push_back(b1);
                if (l == 1)
                    bl.push_back(b2);
                ba[l].define(bl);
            }
            DistributionMapping dm(ba[l]);
            mf[l].define(ba[l], dm, 2, ng);
            mf[l].setVal(-7.0);
            auto plo = geom[l].ProbLoArray();
            auto dx = geom[l].CellSizeArray();
            for (MFIter it(mf[l]); it.isValid(); ++it) {
                auto f = mf[l].array(it);
                LoopOnCpu(it.validbox(), [&](int i, int j, int k) {
                    Real x = (i + 0.5) * dx[0] + plo[0];
                    Real y = AMREX_SPACEDIM > 1 ? (j + 0.5) * dx[1] + plo[1] : 0;
                    Real z = AMREX_SPACEDIM > 2 ? (k + 0.5) * dx[2] + plo[2] : 0;
                    f(i, j, k, 0) = 1 + x + 2 * y + 4 * z;
                    f(i, j, k, 1) = l + x * y / 3.0;
                });
            }
            pm.push_back(&mf[l]);
            if (l + 1 < nlev) {
                rr.push_back(IntVect(2));
                dom.refine(2);
            }
        }
        Vector<int> steps(nlev, 5);
        WriteMultiLevelPlotfile(name, nlev, pm, {"density", vname}, geom, 0.125, steps, rr);
        // A nodal field, named and listed as AMR-Wind does.
        if (nodal) {
            std::ofstream h(name + "/Header", std::ios::app);
            h << "1\n" << AMREX_SPACEDIM << "\n";
            for (int d = 0; d < AMREX_SPACEDIM; ++d)
                h << "amrexvec_nu_" << "xyz"[d] << "\n";
            for (int l = 0; l < nlev; ++l) {
                MultiFab nd(amrex::convert(ba[l], IntVect(1)), mf[l].DistributionMap(),
                            AMREX_SPACEDIM, 0);
                auto dx = geom[l].CellSizeArray();
                auto plo = geom[l].ProbLoArray();
                for (MFIter it(nd); it.isValid(); ++it) {
                    auto f = nd.array(it);
                    LoopOnCpu(it.validbox(), AMREX_SPACEDIM, [&](int i, int j, int k, int n) {
                        int x[3] = {i, j, k};
                        f(i, j, k, n) = plo[n] + x[n] * dx[n];
                    });
                }
                std::string path = "Level_" + std::to_string(l) + "/nu_nd";
                VisMF::Write(nd, name + "/" + path);
                h << path << "\n";
            }
        }
    }
    amrex::Finalize();
}
