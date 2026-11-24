#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TNtuple.h>
#include <TParameter.h>
#include <TRandom.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>

// <Ncoll> per centrality class of PbPb collisions from a Glauber MC (TGlauberMC v3.2, external/runglauber_v3.2.C; see
// README.md). Centrality is the percentile of the impact parameter b among the events with at least one
// nucleon-nucleon collision (the total hadronic PbPb cross section, 0-100%), 0 the most central, as the CMS hiBin.
// Every class holds the same number of events, so the <Ncoll> of a wider class is the mean of its hiBin values.
//
//   glauber/Ncoll_PbPb_<TAG>.root
//       hNcoll_hiBin   <Ncoll> in the 200 classes of 0.5% (hiBin)
//       hNcoll_cent    <Ncoll> in the 100 classes of 1% (CentBin = hiBin/2 of the flat trees)
//       sigmaNN [mb], nucleus, minDistance [fm], nEvents, seed
//
// TGlauberMC compiled first, then this macro:
// root -l -b -q -e '.L external/runglauber_v3.2.C+' 'NcollTable.C("5p36TeV", 68.3, 1000000)'   (nominal, see README.md)
void NcollTable(TString TAG, double sigmaNN, int nEvents, TString nucleus = "Pb", double minDistance = 0.4,
                unsigned seed = 65539)
{
    gRandom->SetSeed(seed);
    TGlauberMC glauber(nucleus, nucleus, sigmaNN);
    glauber.SetMinDistance(minDistance);
    glauber.SetDetail(0);  // Npart, Ncoll, B: no eccentricities, areas or lengths
    glauber.SetCalcArea(0);
    glauber.SetCalcLength(0);
    glauber.SetCalcCore(0);
    glauber.Run(nEvents);
    std::cout << "[NcollTable] " << nucleus << nucleus << " sigmaNN = " << sigmaNN << " mb: PbPb hadronic x-sect = "
              << glauber.GetTotXSect() << " +- " << glauber.GetTotXSectErr() << " b" << std::endl;

    TNtuple* events = glauber.GetNtuple();
    float b = 0.0f, ncoll = 0.0f;
    events->SetBranchAddress("B", &b);
    events->SetBranchAddress("Ncoll", &ncoll);
    std::vector<float> impact(nEvents), collisions(nEvents);
    for (int i = 0; i < nEvents; ++i) {
        events->GetEntry(i);
        impact[i] = b;
        collisions[i] = ncoll;
    }
    std::vector<int> order(nEvents);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) { return impact[i] < impact[j]; });

    TH1D hiBin("hNcoll_hiBin", ";hiBin (0.5% classes, 0 = most central);#LTN_{coll}#GT", 200, 0, 200);
    TH1D cent("hNcoll_cent", ";Centrality (%);#LTN_{coll}#GT", 100, 0, 100);
    for (TH1D* h : {&hiBin, &cent}) {
        const int nClasses = h->GetNbinsX();
        for (int c = 0; c < nClasses; ++c) {
            const int first = static_cast<long long>(nEvents) * c / nClasses;
            const int last = static_cast<long long>(nEvents) * (c + 1) / nClasses;
            double sum = 0.0, sum2 = 0.0;
            for (int k = first; k < last; ++k) {
                sum += collisions[order[k]];
                sum2 += collisions[order[k]] * collisions[order[k]];
            }
            const double n = last - first;
            const double mean = sum / n;
            h->SetBinContent(c + 1, mean);
            h->SetBinError(c + 1, std::sqrt((sum2 / n - mean * mean) / n));  // statistical error of the mean
        }
    }

    TFile out(Form("Ncoll_PbPb_%s.root", TAG.Data()), "RECREATE");
    hiBin.Write();
    cent.Write();
    TParameter<double>("sigmaNN", sigmaNN).Write();
    TNamed("nucleus", nucleus.Data()).Write();
    TParameter<double>("minDistance", minDistance).Write();
    TParameter<int>("nEvents", nEvents).Write();
    TParameter<int>("seed", seed).Write();
    TNamed("centrality", "percentile of b among events with >= 1 NN collision, 0 = most central").Write();
    TNamed("generator", "TGlauberMC v3.2 (https://tglaubermc.hepforge.org)").Write();
    std::cout << "[NcollTable] written " << out.GetName() << ": <Ncoll> 0-100% = " << cent.Integral() / 100.0
              << ", hiBin 0 = " << hiBin.GetBinContent(1) << ", hiBin 199 = " << hiBin.GetBinContent(200) << std::endl;
}
