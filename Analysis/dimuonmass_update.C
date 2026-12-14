#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "Math/Vector4Dfwd.h"
#include "Math/Vector4D.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TF1.h"
#include "TLegend.h"
#include <iostream>


using namespace ROOT::VecOps;


// function to computer mother particle invariant mass
// args: vectors of muon candidate information
// passed by reference for computational efficiency
// passed as constants to preserve original vectors
// output: vector of reconstructed invariant masses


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

                double m = (m1 + m2).M();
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
    // can refer to individual branches by their name

    // use remote root file location (lives on CERN's EOS storage system)
    ROOT::RDataFrame df("Events","root://eospublic.cern.ch//eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/Run2012BC_DoubleMuParked_Muons.root");

    // use local root file location
    //ROOT::RDataFrame df("Events","Run2012BC_DoubleMuParked_Muons.root");


    // ============================================================
    // Exactly 2 muons, opposite charge
    // ============================================================

    // select events with exactly 2 reconstructed muons
    auto df_exactly2 = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");

    // create new column for reconstructed invariant mass
    auto df_mass_exactly2 = df_exactly2.Define("Dimuon_mass", invariantmasses,
                                               {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge"});

    // select events with an opposite-sign dimuon pair
    auto df_os_exactly2 = df_mass_exactly2.Filter("Dimuon_mass.size() > 0",
                                                  "Exactly two muons, opposite-sign pair");


    // ============================================================
    // 2 or more muons, all opposite-sign pairs
    // ============================================================

    // select events with at least 2 reconstructed muons
    auto df_2mu = df.Filter("nMuon >= 2","Events with two or more reconstructed muons");

    // create new column containing all opposite-sign dimuon pair masses
    auto df_mass = df_2mu.Define("Dimuon_mass", invariantmasses,
                                {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge"});

    // select events with at least one opposite-sign dimuon pair
    auto df_os = df_mass.Filter("Dimuon_mass.size() > 0",
                                "Events with at least one opposite-sign dimuon pair");


    // request cut flow reports for both selections
    auto report = df_os.Report();
    auto report_exactly2 = df_os_exactly2.Report();


    // ============================================================
    // Create histograms
    // ============================================================

    // bin width should be chosen in relation to detector resolution and physical width of resonances
    // 10 MeV binning
    const auto bins = 30000;
    const auto low = 0.25;
    const auto up = 300.0;


    // inclusive selection: 2 or more muons, all opposite-sign pairs
    auto hist = df_os.Histo1D({"h_all", "", bins, low, up},"Dimuon_mass");

    auto h_upsilon = df_os.Histo1D({"h_upsilon", "", 600, 8.0, 12.0},"Dimuon_mass");
    auto h_jpsi = df_os.Histo1D({"h_jpsi", "", 600, 2.8, 3.4},"Dimuon_mass");
    auto h_z = df_os.Histo1D({"h_z", "", 1000, 80.0, 100.0},"Dimuon_mass");


    // exactly 2 muons, opposite-sign pair
    auto hist_exactly2 = df_os_exactly2.Histo1D({"h_all_exactly2", "", bins, low, up},"Dimuon_mass");

    auto h_upsilon_exactly2 = df_os_exactly2.Histo1D({"h_upsilon_exactly2", "", 600, 8.0, 12.0},"Dimuon_mass");
    auto h_jpsi_exactly2 = df_os_exactly2.Histo1D({"h_jpsi_exactly2", "", 600, 2.8, 3.4},"Dimuon_mass");
    auto h_z_exactly2 = df_os_exactly2.Histo1D({"h_z_exactly2", "", 1000, 80.0, 100.0},"Dimuon_mass");


    // ============================================================
    // Main dimuon mass spectrum: overlay both selections
    // ============================================================

    // draw canvas, plot, add labels, save
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(42);

    auto c = new TCanvas("c", "", 800, 700);
    c->SetLogx();
    c->SetLogy();

    // 2 or more muons, all opposite-sign pairs
    hist->SetLineColor(kRed);
    hist->SetLineWidth(1);
    hist->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    hist->GetXaxis()->SetTitleSize(0.04);
    hist->GetYaxis()->SetTitle("Opposite-sign dimuon pairs");
    hist->GetYaxis()->SetTitleSize(0.04);
    hist->Draw("HIST");

    // exactly 2 muons, opposite-sign pair
    hist_exactly2->SetLineColor(kBlue);
    hist_exactly2->SetLineWidth(1);
    hist_exactly2->Draw("HIST SAME");

    // add legend
    TLegend* legend = new TLegend(0.48, 0.75, 0.89, 0.88);
    legend->AddEntry(hist.GetPtr(), "#geq 2 muons, all OS pairs", "l");
    legend->AddEntry(hist_exactly2.GetPtr(), "Exactly 2 muons, OS", "l");
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->Draw();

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


    // ============================================================
    // Print cut-flow reports and selection statistics
    // ============================================================

    report->Print();
    report_exactly2->Print();

    // compute efficiencies and print statistics
    auto n_total = df.Count();
    auto n_2mu = df_2mu.Count();
    auto n_os = df_os.Count();
    auto n_exactly2 = df_exactly2.Count();
    auto n_os_exactly2 = df_os_exactly2.Count();

    std::cout << "Total events: " << *n_total << std::endl;
    std::cout << "Number of events with 2 or more muons: " << *n_2mu << std::endl;
    std::cout << "Number of events with at least one opposite-sign dimuon pair: " << *n_os << std::endl;
    std::cout << "Number of events with exactly 2 muons: " << *n_exactly2 << std::endl;
    std::cout << "Number of events with exactly 2 muons and opposite charge: " << *n_os_exactly2 << std::endl;

    double efficiency_2mu = double(*n_2mu) / double(*n_total);
    double efficiency_os = double(*n_os) / double(*n_2mu);
    double efficiency_total = double(*n_os) / double(*n_total);
    double efficiency_exactly2 = double(*n_os_exactly2) / double(*n_total);

    std::cout << "Efficiency of nMuon >= 2: " << efficiency_2mu << std::endl;
    std::cout << "Efficiency of at least one opposite-sign pair, given nMuon >= 2: " << efficiency_os << std::endl;
    std::cout << "Total efficiency of nMuon >= 2 with an opposite-sign pair: " << efficiency_total << std::endl;
    std::cout << "Efficiency of exactly 2 muons with opposite charge: " << efficiency_exactly2 << std::endl;




    // ============================================================
    // Upsilon resonances: zoomed histogram
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    h_upsilon->SetLineColor(kBlue);
    h_upsilon->SetLineWidth(2);
    h_upsilon->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon->GetXaxis()->SetTitleSize(0.04);
    h_upsilon->GetYaxis()->SetTitle("Opposite-sign dimuon pairs");
    h_upsilon->GetYaxis()->SetTitleSize(0.04);
    h_upsilon->Draw("HIST");

    h_upsilon_exactly2->SetLineColor(kRed);
    h_upsilon_exactly2->SetLineWidth(2);
    h_upsilon_exactly2->Draw("HIST SAME");

    TLegend* legend_upsilon = new TLegend(0.55, 0.75, 0.89, 0.88);
    legend_upsilon->AddEntry(h_upsilon.GetPtr(), "#geq 2 muons, all OS pairs", "l");
    legend_upsilon->AddEntry(h_upsilon_exactly2.GetPtr(), "Exactly 2 muons, OS", "l");
    legend_upsilon->SetBorderSize(0);
    legend_upsilon->SetFillStyle(0);
    legend_upsilon->Draw();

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
    h_jpsi->GetYaxis()->SetTitle("Opposite-sign dimuon pairs");
    h_jpsi->GetYaxis()->SetTitleSize(0.04);

    TF1 *fit_jpsi = new TF1("fit_jpsi","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",2.8,3.4);
    fit_jpsi->SetLineColor(kBlack);
    fit_jpsi->SetLineWidth(2);
    fit_jpsi->SetParameters(h_jpsi->GetMaximum(),3.0969,0.03,0,0,0);
    h_jpsi->Fit(fit_jpsi, "R");

    double jpsi_mean  = fit_jpsi->GetParameter(1);
    double jpsi_sigma = fit_jpsi->GetParameter(2);
    double jpsi_fwhm  = 2.355 * jpsi_sigma;

    h_jpsi->SetLineColor(kBlue);
    h_jpsi->SetLineWidth(2);
    h_jpsi->Draw("HIST");

    h_jpsi_exactly2->SetLineColor(kRed);
    h_jpsi_exactly2->SetLineWidth(2);
    h_jpsi_exactly2->Draw("HIST SAME");

    fit_jpsi->Draw("SAME");

    TLegend* legend_jpsi = new TLegend(0.55, 0.72, 0.89, 0.88);
    legend_jpsi->AddEntry(h_jpsi.GetPtr(), "#geq 2 muons, all OS pairs", "l");
    legend_jpsi->AddEntry(h_jpsi_exactly2.GetPtr(), "Exactly 2 muons, OS", "l");
    legend_jpsi->AddEntry(fit_jpsi, "Gaussian + quadratic background fit", "l");
    legend_jpsi->SetBorderSize(0);
    legend_jpsi->SetFillStyle(0);
    legend_jpsi->Draw();

    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.62, Form("#mu = %.5f GeV", jpsi_mean));
    label.DrawLatex(0.15, 0.56, Form("#sigma = %.5f GeV", jpsi_sigma));
    label.DrawLatex(0.15, 0.50, Form("FWHM = %.5f GeV", jpsi_fwhm));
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
    h_z->GetYaxis()->SetTitle("Opposite-sign dimuon pairs");
    h_z->GetYaxis()->SetTitleSize(0.04);

    TF1 *fit_z = new TF1("fit_z","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",80.0,100.0);
    fit_z->SetLineColor(kBlack);
    fit_z->SetLineWidth(2);
    fit_z->SetParameters(h_z->GetMaximum(),91.188,2.0,0,0,0);
    h_z->Fit(fit_z, "R");

    double z_mean  = fit_z->GetParameter(1);
    double z_sigma = fit_z->GetParameter(2);
    double z_fwhm  = 2.355 * z_sigma;

    h_z->SetLineColor(kBlue);
    h_z->SetLineWidth(2);
    h_z->Draw("HIST");

    h_z_exactly2->SetLineColor(kRed);
    h_z_exactly2->SetLineWidth(2);
    h_z_exactly2->Draw("HIST SAME");

    fit_z->Draw("SAME");

    TLegend* legend_z = new TLegend(0.55, 0.72, 0.89, 0.88);
    legend_z->AddEntry(h_z.GetPtr(), "#geq 2 muons, all OS pairs", "l");
    legend_z->AddEntry(h_z_exactly2.GetPtr(), "Exactly 2 muons, OS", "l");
    legend_z->AddEntry(fit_z, "Gaussian + quadratic background fit", "l");
    legend_z->SetBorderSize(0);
    legend_z->SetFillStyle(0);
    legend_z->Draw();

    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.04);
    label.DrawLatex(0.15, 0.62, Form("#mu = %.3f GeV", z_mean));
    label.DrawLatex(0.15, 0.56, Form("#sigma = %.3f GeV", z_sigma));
    label.DrawLatex(0.15, 0.50, Form("FWHM = %.3f GeV", z_fwhm));
    label.DrawLatex(0.10, 0.92, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.92, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("dimuonSpectrum_Z_fit_update.pdf");

}


int main()
{
    dimuonmass_update();
}