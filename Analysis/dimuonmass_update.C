#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "Math/Vector4Dfwd.h"
#include "Math/Vector4D.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TStyle.h"


using namespace ROOT::VecOps;

// function to computer mother particle invariant mass
// args: vectors of muon candidate information
// passed by reference for computational efficiency 
// passed as constants to preserve original vectors
// output: float of reconstructed invariant mass 



RVec<double> invariantmasses(const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi, const RVec<float>& mass, const RVec<int>& charge)
{
    RVec<double> masses;

    // loop over unique muon pairs
    for (size_t i = 0; i < pt.size(); ++i)
    {
        for (size_t j = i + 1; j < pt.size(); ++j)
        {
            // require opposite charges
            if (charge[i] * charge[j] < 0)
            {
                // construct four-vectors
                ROOT::Math::PtEtaPhiMVector m1(pt[i], eta[i], phi[i], mass[i]);

                ROOT::Math::PtEtaPhiMVector m2(pt[j], eta[j], phi[j], mass[j]);

                double m = (m1 + m2).mass();
                masses.push_back(m);
            }
        }
    }

    return masses;
}




void dimuonmass_update()
{

    // implicit multithreading means ROOT manages the parallel processing automatically
    ROOT::EnableImplicitMT();

    // create dataframe, interface for analyzing data organized in columns, rows corresponding to events
    // useful as it records operations but executes later
    // and read in data
    // args: TTree containing event level information, root file containing data itself 
    // can refeer to individual branches by their name 

    // use remote root file location (lives on CERN's EOS storage system)
    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");
    
    // use local root file location 
    //ROOT::RDataFrame df("Events","Run2012BC_DoubleMuParked_Muons.root");

    // Filter() function selects events satisfying specific condition
    // args: filter condition on branch of TTree, descriptive label for filter operation in cut flow report
    // select events with nMuon == 2
    auto df_2mu = df.Filter("nMuon >= 2","Events with two or more reconstructed muons");

    // Define() function creates new column 
    // args: new column reference, function that acts on all events, branches that are passed into the function (supplied in order!)
    // create new column for reconstructed invariant mass of filtered dimuon events
    auto df_mass = df_2mu.Define("Dimuon_mass", invariantmasses, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge"});

    // select events with at least one oppositely charged pair
    auto df_os = df_mass.Filter("Dimuon_mass.size() > 0","Events with at least one opposite-sign dimuon pair");

    // request cut flow report for filters in analysis to summarize how many events pass each selection 
    auto report = df_os.Report();

    // create histogram 
    // bin width should be chosen in relation to detector resolution and physical width of resonances
    // 10 MeV binning
    const auto bins = 30000;
    const auto low = 0.25;
    const auto up = 300.0;

    // Histo1D() function
    // args: histogram name, histogram title, number of bins, lower bound, upper bound, dataframe columns to plot
    auto hist = df_os.Histo1D({"", "", bins, low, up},"Dimuon_mass");
    auto h_upsilon = df_os.Histo1D({"Upsilon", "", 600, 8.0, 12.0},"Dimuon_mass");
    auto h_jpsi = df_os.Histo1D({"Jpsi", "", 600, 2.8, 3.4},"Dimuon_mass");
    auto h_z = df_os.Histo1D({"z", "", 1000, 80.0, 100.0},"Dimuon_mass");


    // draw canvas, plot, add labels, save
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(42);
    auto c = new TCanvas("c", "", 800, 700);
    c->SetLogx();
    c->SetLogy();
    hist->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    hist->GetXaxis()->SetTitleSize(0.04);
    hist->GetYaxis()->SetTitle("Yield");
    hist->GetYaxis()->SetTitleSize(0.04);
    hist->DrawClone();
    TLatex label;
    label.SetTextAlign(22);
    label.DrawLatex(0.5, 1.5e5, "#eta");
    label.DrawLatex(0.77, 2.5e5, "#rho,#omega");
    label.DrawLatex(1.20, 2.0e5, "#phi");
    label.DrawLatex(4.40, 3.0e5, "J/#psi");
    label.DrawLatex(4.50, 8.0e4, "#psi'");
    label.DrawLatex(13.0, 5.0e4, "Y(1,2,3S)");
    label.DrawLatex(91.0, 2e4, "Z");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonmass_update.pdf");


    // print cut-flow report
    report->Print();

    // compute efficiencies and print statistics 
    auto n_total = df.Count();
    auto n_2mu = df_2mu.Count();
    auto n_os = df_os.Count();

    std::cout << "Total events: " << *n_total << std::endl;
    std::cout << "Number of events with 2 or more muons: " << *n_2mu << std::endl;
    std::cout << "Number of events with at least one opposite-sign dimuon pair: " << *n_os << std::endl;

    double efficiency_2mu = double(*n_2mu) / double(*n_total);
    double efficiency_os = double(*n_os) / double(*n_2mu);
    double efficiency_total = double(*n_os) / double(*n_total);

    std::cout << "Efficiency of nMuon >= 2: " << efficiency_2mu << std::endl;
    std::cout << "Efficiency of opposite-charge selection: " << efficiency_os << std::endl;
    std::cout << "Total selection efficiency: " << efficiency_total << std::endl;




    // ============================================================
    // Upsilon resonances: zoomed histogram
    // ============================================================

    c->Clear(); 
    c->SetLogx(0);
    c->SetLogy(0);
    h_upsilon->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon->GetXaxis()->SetTitleSize(0.04);
    h_upsilon->GetYaxis()->SetTitle("Yield");
    h_upsilon->GetYaxis()->SetTitleSize(0.04);
    h_upsilon->DrawClone();
    label.SetNDC(false);
    label.SetTextAlign(22);
    label.SetTextSize(0.04);
    label.DrawLatex(9.15, 17.0e3, "Y(1S)");
    label.DrawLatex(10.02, 13.0e3, "Y(2S)");
    label.DrawLatex(10.36, 12.0e3, "Y(3S)");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Upsilon_update.pdf");

    // ============================================================
    // J/psi resonance: zoomed histogram + Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_jpsi->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_jpsi->GetXaxis()->SetTitleSize(0.04);
    h_jpsi->GetYaxis()->SetTitle("Yield");
    h_jpsi->GetYaxis()->SetTitleSize(0.04);
    //TF1 *fit_jpsi = new TF1("fit_jpsi", "gaus", 2.95, 3.20);
    TF1 *fit_jpsi = new TF1("fit_jpsi","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",2.8,3.4); 
    fit_jpsi->SetLineColor(kRed);
    fit_jpsi->SetLineWidth(2);
    fit_jpsi->SetParameters(h_jpsi->GetMaximum(),3.0969,0.03);
    h_jpsi->Fit(fit_jpsi, "R");
    double jpsi_mean  = fit_jpsi->GetParameter(1);
    double jpsi_sigma = fit_jpsi->GetParameter(2);
    double jpsi_fwhm  = 2.355 * jpsi_sigma;
    h_jpsi->Draw();
    fit_jpsi->Draw("SAME");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.82, Form("#mu = %.5f GeV", jpsi_mean));
    label.DrawLatex(0.15, 0.76, Form("#sigma = %.5f GeV", jpsi_sigma));
    label.DrawLatex(0.15, 0.70, Form("FWHM = %.5f GeV", jpsi_fwhm));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Jpsi_fit_update.pdf");

    // ============================================================
    // Z resonance: zoomed histogram + Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);
    h_z->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_z->GetXaxis()->SetTitleSize(0.04);
    h_z->GetYaxis()->SetTitle("Candidates");
    h_z->GetYaxis()->SetTitleSize(0.04);
    //TF1 *fit_z = new TF1("fit_z", "gaus", 85.0, 97.0);
    TF1 *fit_z = new TF1("fit_z","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",80.0,100.0); 
    fit_z->SetLineColor(kRed);
    fit_z->SetLineWidth(2);
    fit_z->SetParameters(h_z->GetMaximum(),91.188,2.0);
    h_z->Fit(fit_z, "R");
    double z_mean  = fit_z->GetParameter(1);
    double z_sigma = fit_z->GetParameter(2);
    double z_fwhm  = 2.355 * z_sigma;
    h_z->Draw();
    fit_z->Draw("SAME");
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.82, Form("#mu = %.3f GeV", z_mean));
    label.DrawLatex(0.15, 0.76, Form("#sigma = %.3f GeV", z_sigma));
    label.DrawLatex(0.15, 0.70, Form("FWHM = %.3f GeV", z_fwhm));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92,"#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");
    c->SaveAs("dimuonSpectrum_Z_fit_update.pdf");

}


int main() 
{
    dimuonmass_update();
}