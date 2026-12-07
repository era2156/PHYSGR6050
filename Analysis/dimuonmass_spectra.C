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
#include "TMath.h"
#include <vector>
#include <string>


using namespace ROOT::VecOps;

// function to computer mother particle invariant mass
// args: vectors of muon candidate information
// passed by reference for computational efficiency 
// passed as constants to preserve original vectors
// output: float of reconstructed invariant mass 

float invariantmass(const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi, const RVec<float>& mass)
{
    // construct two muon candidate four vector objects using the four vector class PtEtaPhiMVector 
    ROOT::Math::PtEtaPhiMVector m1(pt[0], eta[0], phi[0], mass[0]);
    ROOT::Math::PtEtaPhiMVector m2(pt[1], eta[1], phi[1], mass[1]);

    // add four vectors and compute mass with relativistic kinematic operations of four vector class
    return(m1+m2).mass(); 
}

// relativistic Gaussian Breit-Wigner convolution 
// args: independent variable m, Breit-Wigner peak position M, Breit-Wigner intrinsic width, Gaussianresolution
double relBWGaussianConvolution(double m, double M, const double xmin, const double xmax, double Gamma,double sigma)
{
    // number of integration steps (must be even)
    const int N = 1000;

    // integration step size
    const double h = (xmax - xmin) / N;

    double integral = 0.0;

    for (int i = 0; i <= N; i++)
    {
        double mp = xmin + i*h;

        // relativistic Breit-Wigner
        double numerator = M*M*Gamma*Gamma;
        double denominator = pow(mp*mp - M*M, 2) + pow(mp, 4)*Gamma*Gamma/(M*M);
        double BW = numerator / denominator;

        // gaussian 
        double G = exp(-pow(m-mp, 2)/(2*sigma*sigma))/ (sqrt(2.0*TMath::Pi())*sigma);

        // convolution integrand
        double integrand = BW * G;

        // Simpson's rule
        if (i == 0 || i == N)
        {
            integral += integrand;
        }
        else if (i % 2 == 0)
        {
            integral += 2.0*integrand;
        }
        else
        {
            integral += 4.0*integrand;
        }
    }

    integral *= h/3.0;
    return integral;
}


// display fit parameters and uncertainties in normalized device coordinates.
// for an intrinsic Breit-Wigner width, calculate tau = hbar/Gamma.
// written with help of AI for timeliness 
void DrawFitSummary(TF1 *fit, const std::vector<std::string>& parameterLabels, int gammaIndex = -1, double x = 0.15,double y = 0.84)
{
    constexpr double hbar_GeV_s = 6.582119569e-25;
    TLatex text;
    text.SetNDC(true);
    text.SetTextFont(42);
    text.SetTextSize(0.030);
    text.SetTextAlign(11);

    double lineY = y;
    for (int i = 0; i < static_cast<int>(parameterLabels.size()); ++i)
    {
        text.DrawLatex(x, lineY, Form("%s = %.5g #pm %.2g", parameterLabels[i].c_str(),fit->GetParameter(i), fit->GetParError(i)));
        lineY -= 0.043;
    }

    if (fit->GetNDF() > 0)
    {
        text.DrawLatex(x, lineY,Form("#chi^{2}/ndf = %.2f/%d = %.2f", fit->GetChisquare(),fit->GetNDF(), fit->GetChisquare()/fit->GetNDF()));
        lineY -= 0.043;
    }

    if (gammaIndex >= 0)
    {
        const double gamma = fit->GetParameter(gammaIndex);
        const double gammaErr = fit->GetParError(gammaIndex);
        if (gamma > 0.0)
        {
            const double tau = hbar_GeV_s/gamma;
            const double tauErr = tau*gammaErr/gamma;
            text.DrawLatex(x, lineY,Form("#tau = #hbar/#Gamma = (%.3g #pm %.2g) s", tau, tauErr));
        }
    }
}

void dimuonmass_spectra()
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
    auto df_2mu = df.Filter("nMuon == 2","Events with exactly two reconstructed muons");

    // select events with two oppositely charged muons
    auto df_os = df_2mu.Filter("Muon_charge[0] != Muon_charge[1]","Events with two muons of opposite charge");

    // Define() function creates new column 
    // args: new column reference, function that acts on all events, branches that are passed into the function (supplied in order!)
    // create new column for reconstructed invariant mass of filtered dimuon events
    auto df_mass = df_os.Define("Dimuon_mass", invariantmass, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});

    // request cut flow report for filters in analysis to summarize how many events pass each selection 
    auto report = df_mass.Report();

    // create all resonance histograms from the reconstructed-mass dataframe
    auto h_eta = df_mass.Histo1D({"eta", "#eta; m_{#mu#mu} (GeV); Events", 200, 0.50, 0.60},"Dimuon_mass");
    auto h_rho = df_mass.Histo1D({"rho", "#rho(770); m_{#mu#mu} (GeV); Events", 500, 0.60, 0.95},"Dimuon_mass");
    auto h_omega = df_mass.Histo1D({"omega", "#omega(782); m_{#mu#mu} (GeV); Events", 500, 0.74, 0.82},"Dimuon_mass");
    auto h_phi = df_mass.Histo1D({"phi", "#phi(1020); m_{#mu#mu} (GeV); Events", 200, 0.99, 1.05},"Dimuon_mass");
    auto h_jpsi = df_mass.Histo1D({"Jpsi", "J/#psi; m_{#mu#mu} (GeV); Events", 600, 2.8, 3.4},"Dimuon_mass");
    auto h_psi2s = df_mass.Histo1D({"psi2s", "#psi(2S); m_{#mu#mu} (GeV); Events", 200, 3.55, 3.85},"Dimuon_mass");
    auto h_upsilon1s = df_mass.Histo1D({"upsilon1s", "Y(1S); m_{#mu#mu} (GeV); Events", 160, 9.15, 9.70},"Dimuon_mass");
    auto h_upsilon2s = df_mass.Histo1D({"upsilon2s", "Y(2S); m_{#mu#mu} (GeV); Events", 140, 9.80, 10.25},"Dimuon_mass");
    auto h_upsilon3s = df_mass.Histo1D({"upsilon3s", "Y(3S); m_{#mu#mu} (GeV); Events", 120, 10.20, 10.55},"Dimuon_mass");
    auto h_z = df_mass.Histo1D({"z", "Z; m_{#mu#mu} (GeV); Events", 1000, 80.0, 100.0},"Dimuon_mass");

    // initialize canvas, plot style, and labels
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(42);

    auto c = new TCanvas("c", "", 800, 700);
    TLatex label;
    label.SetTextAlign(22);
    label.SetTextSize(0.04);

    // print cut-flow report
    report->Print();

    // compute efficiencies and print statistics 
    auto n_total = df.Count();
    auto n_2mu = df_2mu.Count();
    auto n_os = df_os.Count();

    std::cout << "Total events: " << *n_total << std::endl;
    std::cout << "Number of events with exactly 2 muons: " << *n_2mu << std::endl;
    std::cout << "Number of events with opposite-sign dimuons: " << *n_os << std::endl;

    double efficiency_2mu = double(*n_2mu) / double(*n_total);
    double efficiency_os = double(*n_os) / double(*n_2mu);
    double efficiency_total = double(*n_os) / double(*n_total);

    std::cout << "Efficiency of nMuon == 2: " << efficiency_2mu << std::endl;
    std::cout << "Efficiency of opposite-charge selection: " << efficiency_os << std::endl;
    std::cout << "Total selection efficiency: " << efficiency_total << std::endl;

    // ============================================================
    // Eta meson: Gaussian fit (detector-resolution dominated)
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_eta = new TF1("fit_eta","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",0.50, 0.60);
    fit_eta->SetParameters(h_eta->GetMaximum(), 0.548, 0.005, 0.0, 0.0, 0.0);
    fit_eta->SetParLimits(1, 0.53, 0.56);
    fit_eta->SetParLimits(2, 0.0001, 0.03);
    fit_eta->SetLineColor(kRed);
    fit_eta->SetLineWidth(2);

    h_eta->Fit(fit_eta, "R");

    double eta_mass = fit_eta->GetParameter(1);
    double eta_sigma = fit_eta->GetParameter(2);

    h_eta->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_eta->GetYaxis()->SetTitle("Candidates");
    h_eta->GetXaxis()->SetTitleSize(0.04);
    h_eta->GetYaxis()->SetTitleSize(0.04);
    h_eta->Draw("E");
    fit_eta->Draw("SAME");

    DrawFitSummary(fit_eta, {"Amplitude", "M_{#eta} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Eta_fit.pdf");

    // ============================================================
    // Rho meson: relativistic Breit-Wigner fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    //TF1 *fit_rho = new TF1("fit_rho","[0]*([1]*[1]*[2]*[2])/((x*x-[1]*[1])*(x*x-[1]*[1])""+ x*x*x*x*[2]*[2]/([1]*[1])) + [3] + [4]*x + [5]*x*x",0.60, 0.95);

    TF1 *fit_rho = new TF1(
        "fit_omega",
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(
                x[0], p[1], 0.6, 0.95, p[2], p[3]);

            return p[0] * convolution
                 + p[4] + p[5] * x[0] + p[6] * x[0] * x[0];
        },
        0.6, 0.95, 7);

    fit_rho->SetParameters(h_rho->GetMaximum(), 0.775, 0.149, 0.0, 0.0, 0.0);
    fit_rho->SetParLimits(1, 0.65, 0.90);
    fit_rho->SetParLimits(2, 0.01, 0.40);
    fit_rho->SetLineColor(kRed);
    fit_rho->SetLineWidth(2);

    h_rho->Fit(fit_rho, "R");

    double rho_mass = fit_rho->GetParameter(1);
    double rho_width = fit_rho->GetParameter(2);

    h_rho->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_rho->GetYaxis()->SetTitle("Candidates");
    h_rho->GetXaxis()->SetTitleSize(0.04);
    h_rho->GetYaxis()->SetTitleSize(0.04);
    h_rho->Draw("E");
    fit_rho->Draw("SAME");

    DrawFitSummary(fit_rho, {"Amplitude", "M_{#rho} (GeV)", "#Gamma_{#rho} (GeV)"}, 2);
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Rho_fit.pdf");

    // ============================================================
    // Omega meson: relativistic Breit-Wigner convolved with Gaussian
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_omega = new TF1(
        "fit_omega",
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(
                x[0], p[1], 0.65, 0.95, p[2], p[3]);

            return p[0] * convolution
                 + p[4] + p[5] * x[0] + p[6] * x[0] * x[0];
        },
        0.74, 0.82, 7);

    fit_omega->SetParameters(1000.0, 0.782, 0.0085, 0.005, 0.0, 0.0, 0.0);
    fit_omega->SetParLimits(1, 0.76, 0.80);
    fit_omega->SetParLimits(2, 0.001, 0.05);
    fit_omega->SetParLimits(3, 0.0001, 0.03);
    fit_omega->SetLineColor(kRed);
    fit_omega->SetLineWidth(2);

    h_omega->Fit(fit_omega, "R");

    double omega_mass = fit_omega->GetParameter(1);
    double omega_width = fit_omega->GetParameter(2);
    double omega_resolution = fit_omega->GetParameter(3);

    h_omega->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_omega->GetYaxis()->SetTitle("Candidates");
    h_omega->GetXaxis()->SetTitleSize(0.04);
    h_omega->GetYaxis()->SetTitleSize(0.04);
    h_omega->Draw("E");
    fit_omega->Draw("SAME");

    DrawFitSummary(fit_omega, {"Amplitude", "M_{#omega} (GeV)", "#Gamma_{#omega} (GeV)", "#sigma_{det} (GeV)"}, 2);
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Omega_convolution_fit.pdf");

    // ============================================================
    // Phi meson: Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_phi = new TF1(
        "fit_phi",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        0.99, 1.05);

    fit_phi->SetParameters(h_phi->GetMaximum(), 1.0195, 0.005, 0.0, 0.0, 0.0);
    fit_phi->SetParLimits(1, 1.00, 1.04);
    fit_phi->SetParLimits(2, 0.0001, 0.03);
    fit_phi->SetLineColor(kRed);
    fit_phi->SetLineWidth(2);

    h_phi->Fit(fit_phi, "R");

    double phi_mass = fit_phi->GetParameter(1);
    double phi_sigma = fit_phi->GetParameter(2);

    h_phi->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_phi->GetYaxis()->SetTitle("Candidates");
    h_phi->GetXaxis()->SetTitleSize(0.04);
    h_phi->GetYaxis()->SetTitleSize(0.04);
    h_phi->Draw("E");
    fit_phi->Draw("SAME");

    DrawFitSummary(fit_phi, {"Amplitude", "M_{#phi} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Phi_fit.pdf");

    // ============================================================
    // J/psi resonance: Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_jpsi = new TF1(
        "fit_jpsi",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        2.8, 3.4);

    fit_jpsi->SetParameters(h_jpsi->GetMaximum(), 3.0969, 0.03, 0.0, 0.0, 0.0);
    fit_jpsi->SetParLimits(1, 3.00, 3.20);
    fit_jpsi->SetParLimits(2, 0.001, 0.15);
    fit_jpsi->SetLineColor(kRed);
    fit_jpsi->SetLineWidth(2);

    h_jpsi->Fit(fit_jpsi, "R");

    double jpsi_mass = fit_jpsi->GetParameter(1);
    double jpsi_sigma = fit_jpsi->GetParameter(2);

    h_jpsi->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_jpsi->GetYaxis()->SetTitle("Candidates");
    h_jpsi->GetXaxis()->SetTitleSize(0.04);
    h_jpsi->GetYaxis()->SetTitleSize(0.04);
    h_jpsi->Draw("E");
    fit_jpsi->Draw("SAME");

    DrawFitSummary(fit_jpsi, {"Amplitude", "M_{J/#psi} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Jpsi_fit.pdf");

    // ============================================================
    // Psi(2S): Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_psi2s = new TF1(
        "fit_psi2s",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        3.55, 3.85);

    fit_psi2s->SetParameters(h_psi2s->GetMaximum(), 3.6861, 0.03, 0.0, 0.0, 0.0);
    fit_psi2s->SetParLimits(1, 3.65, 3.72);
    fit_psi2s->SetParLimits(2, 0.001, 0.10);
    fit_psi2s->SetLineColor(kRed);
    fit_psi2s->SetLineWidth(2);

    h_psi2s->Fit(fit_psi2s, "R");

    double psi2s_mass = fit_psi2s->GetParameter(1);
    double psi2s_sigma = fit_psi2s->GetParameter(2);

    h_psi2s->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_psi2s->GetYaxis()->SetTitle("Candidates");
    h_psi2s->GetXaxis()->SetTitleSize(0.04);
    h_psi2s->GetYaxis()->SetTitleSize(0.04);
    h_psi2s->Draw("E");
    fit_psi2s->Draw("SAME");

    DrawFitSummary(fit_psi2s, {"Amplitude", "M_{#psi(2S)} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Psi2S_fit.pdf");

    // ============================================================
    // Upsilon(1S): Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_upsilon1s = new TF1(
        "fit_upsilon1s",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        9.15, 9.70);

    fit_upsilon1s->SetParameters(h_upsilon1s->GetMaximum(), 9.4603, 0.04, 0.0, 0.0, 0.0);
    fit_upsilon1s->SetParLimits(1, 9.40, 9.52);
    fit_upsilon1s->SetParLimits(2, 0.005, 0.15);
    fit_upsilon1s->SetLineColor(kRed);
    fit_upsilon1s->SetLineWidth(2);

    h_upsilon1s->Fit(fit_upsilon1s, "R");

    double upsilon1s_mass = fit_upsilon1s->GetParameter(1);
    double upsilon1s_sigma = fit_upsilon1s->GetParameter(2);

    h_upsilon1s->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon1s->GetYaxis()->SetTitle("Candidates");
    h_upsilon1s->GetXaxis()->SetTitleSize(0.04);
    h_upsilon1s->GetYaxis()->SetTitleSize(0.04);
    h_upsilon1s->Draw("E");
    fit_upsilon1s->Draw("SAME");

    DrawFitSummary(fit_upsilon1s, {"Amplitude", "M_{Y(1S)} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Upsilon1S_fit.pdf");

    // ============================================================
    // Upsilon(2S): Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_upsilon2s = new TF1(
        "fit_upsilon2s",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        9.80, 10.25);

    fit_upsilon2s->SetParameters(
        h_upsilon2s->GetMaximum(), 10.0233, 0.04, 0.0, 0.0, 0.0);
    fit_upsilon2s->SetParLimits(1, 9.97, 10.08);
    fit_upsilon2s->SetParLimits(2, 0.005, 0.15);
    fit_upsilon2s->SetLineColor(kRed);
    fit_upsilon2s->SetLineWidth(2);

    h_upsilon2s->Fit(fit_upsilon2s, "R");

    double upsilon2s_mass = fit_upsilon2s->GetParameter(1);
    double upsilon2s_sigma = fit_upsilon2s->GetParameter(2);

    h_upsilon2s->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon2s->GetYaxis()->SetTitle("Candidates");
    h_upsilon2s->GetXaxis()->SetTitleSize(0.04);
    h_upsilon2s->GetYaxis()->SetTitleSize(0.04);
    h_upsilon2s->Draw("E");
    fit_upsilon2s->Draw("SAME");

    DrawFitSummary(fit_upsilon2s, {"Amplitude", "M_{Y(2S)} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Upsilon2S_fit.pdf");

    // ============================================================
    // Upsilon(3S): Gaussian fit
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_upsilon3s = new TF1(
        "fit_upsilon3s",
        "[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x",
        10.20, 10.55);

    fit_upsilon3s->SetParameters(
        h_upsilon3s->GetMaximum(), 10.3552, 0.04, 0.0, 0.0, 0.0);
    fit_upsilon3s->SetParLimits(1, 10.30, 10.41);
    fit_upsilon3s->SetParLimits(2, 0.005, 0.15);
    fit_upsilon3s->SetLineColor(kRed);
    fit_upsilon3s->SetLineWidth(2);

    h_upsilon3s->Fit(fit_upsilon3s, "R");

    double upsilon3s_mass = fit_upsilon3s->GetParameter(1);
    double upsilon3s_sigma = fit_upsilon3s->GetParameter(2);

    h_upsilon3s->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_upsilon3s->GetYaxis()->SetTitle("Candidates");
    h_upsilon3s->GetXaxis()->SetTitleSize(0.04);
    h_upsilon3s->GetYaxis()->SetTitleSize(0.04);
    h_upsilon3s->Draw("E");
    fit_upsilon3s->Draw("SAME");

    DrawFitSummary(fit_upsilon3s, {"Amplitude", "M_{Y(3S)} (GeV)", "#sigma_{det} (GeV)"});
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.94, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.94, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Upsilon3S_fit.pdf");

    // ============================================================
    // Z resonance: Gaussian vs relativistic BW convolved with Gaussian
    // ============================================================

    c->Clear();
    c->SetLogx(0);
    c->SetLogy(0);

    TF1 *fit_z_gauss = new TF1("fit_z_gauss","[0]*exp(-pow(x-[1],2)/(2*pow([2],2))) + [3] + [4]*x + [5]*x*x", 80.0, 100.0);
    fit_z_gauss->SetParameters(h_z->GetMaximum(), 91.2, 2.0, 0.0, 0.0, 0.0);
    fit_z_gauss->SetLineColor(kBlue);
    fit_z_gauss->SetLineWidth(2);
    fit_z_gauss->SetLineStyle(2);

    h_z->Fit(fit_z_gauss, "R");

    TF1 *fit_z_bwconv = new TF1(
        "fit_z_bwconv",
        [](double *x, double *p)
        {
            double convolution = relBWGaussianConvolution(
                x[0], p[1], 60.0, 120.0, p[2], p[3]);

            return p[0] * convolution
                 + p[4] + p[5] * x[0] + p[6] * x[0] * x[0];
        },
        80.0, 100.0, 7);

    fit_z_bwconv->SetParameters(
        1000.0, 91.2, 2.495, 1.5, 0.0, 0.0, 0.0);
    fit_z_bwconv->SetParLimits(1, 85.0, 97.0);
    fit_z_bwconv->SetParLimits(2, 0.1, 10.0);
    fit_z_bwconv->SetParLimits(3, 0.1, 5.0);
    fit_z_bwconv->SetLineColor(kRed);
    fit_z_bwconv->SetLineWidth(2);

    h_z->Fit(fit_z_bwconv, "R");

    double z_gauss_mean = fit_z_gauss->GetParameter(1);
    double z_gauss_sigma = fit_z_gauss->GetParameter(2);
    double z_bw_mass = fit_z_bwconv->GetParameter(1);
    double z_bw_width = fit_z_bwconv->GetParameter(2);
    double z_resolution = fit_z_bwconv->GetParameter(3);
    double z_resolution_error = fit_z_bwconv->GetParError(3);

    h_z->GetXaxis()->SetTitle("m_{#mu#mu} (GeV)");
    h_z->GetYaxis()->SetTitle("Candidates");
    h_z->GetXaxis()->SetTitleSize(0.04);
    h_z->GetYaxis()->SetTitleSize(0.04);
    h_z->Draw("E");
    fit_z_gauss->Draw("SAME");
    fit_z_bwconv->Draw("SAME");

    TLegend *leg = new TLegend(0.68, 0.15, 0.90, 0.31);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(h_z.GetPtr(), "CMS Data", "lep");
    leg->AddEntry(fit_z_gauss, "Gaussian", "l");
    leg->AddEntry(fit_z_bwconv, "BW #otimes Gaussian", "l");
    leg->Draw();

    // columns keep the Gaussian and convolution summaries distinct.
    DrawFitSummary(fit_z_gauss,
        {"Amplitude", "Gaussian #mu (GeV)", "Gaussian #sigma_{det} (GeV)"},
        -1, 0.15, 0.84);
    DrawFitSummary(fit_z_bwconv,
        {"Amplitude", "BW M (GeV)", "BW #Gamma (GeV)", "#sigma_{det} (GeV)"},
        2, 0.53, 0.84);
    label.SetNDC(true);
    label.SetTextAlign(11);
    label.SetTextSize(0.035);
    label.DrawLatex(0.10, 0.96, "#bf{CMS 2012 DoubleMuParked}");
    label.SetTextAlign(31);
    label.DrawLatex(0.90, 0.96, "#sqrt{s} = 8 TeV, L_{int} = 11.6 fb^{-1}");

    c->SaveAs("Spectra Fits/Z_fit_comparison.pdf");
}

int main()
{
    dimuonmass_spectra();
}
